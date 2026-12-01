# Updates CBD

# Only updates disturbed areas
# Uses canopy guide, updated CC and CH,
#      EVT (FVT), DIST

# NOTE: This script when run CONUS produces a huge number of tmp files that must be
#  removed afterwards with:
# terra::tmpFiles(current = FALSE, orphan = TRUE, old = TRUE, remove = TRUE)
# Need to step through and see which step is creating them
# (run tmpFiles with remove = FALSE to get list)
# NOTE: But does NOT happen in AOI-version.... need to test slow CONUS....

### Packages & Function --------------------------------------------------------

if (!require("pacman")) {
  install.packages("pacman")
}
pacman::p_load(
  tidyverse,
  terra
)

source(file.path("scripts_aoi", "common_variables.R"))
source(file.path("scripts_aoi", "common_functions.R"))
source(file.path("scripts_aoi", "fuelupdate_functions.R"))

### User settings --------------------------------------------------------------

source(file.path("scripts_aoi", "0_parameters", "dev_trpa_aoi.R"))

#save a copy of only-updated disturbed pixels (does not affect final output)
save_updatedonly <- TRUE

### Data in --------------------------------------------------------------------

## Raster data for calculations
# Canopy guide
file_cg <- file.path(
  folder_out_base,
  version_proj,
  "processing",
  paste0("canopy_guide_", version_proj, ".tif")
)
cg <- terra::rast(file_cg)

# Disturbance
# Set in the project parameters
dist_orig <- terra::rast(dist_file)
dist <- clip_by_aoi(dist_orig, aoi = aoi, mask = TRUE)
#binary version for masking needs
dist_bin <- terra::ifel(dist > 0, 1, NA)

# UNcoded EVT for CBD-specific regression
# EVT (FVT)
evt_lf_orig <- get_LF_raster(
  lf_var = "FVT",
  folder_lfdata_base = folder_lfdata_base,
  version_target = version_target
)
# clip raster to AOI
evt_lf_aoi <- clip_by_aoi(evt_lf_orig, aoi = aoi, mask = TRUE)
# Handle -9999 in original LF raster
evt_lf <- terra::mask(evt_lf_aoi, evt_lf_aoi, maskvalues = -9999)

# preprocessed project folder (created in 0_preprocess_aoi.R)
folder_lfproc_aoi <- file.path(
  folder_out_base,
  version_proj,
  "lf_processed_aoi"
)

# Existing canopy
cbd_orig <- get_preproc_raster(
  lf_proc_var = "cbd",
  folder_lfproc_aoi,
  version_target
)

# Newly updated CC and CH.
# We are using the newly generated CC and CH as the midpoint images
#   instead of FVH/C_Midpoint images
# CC and CH are already binned to midpoint values during their calculation
#  only need to divide CH by 10 to get unscaled midpoint
# Also used in adjusting raw regression results

cc_new <- get_updated_raster(
  fuel_var = "cc",
  folder_proj = file.path(folder_out_base, version_proj)
)
ch_new <- get_updated_raster(
  fuel_var = "ch",
  folder_proj = file.path(folder_out_base, version_proj)
)
ch_mid_new <- ch_new / 10

### CBD update -----------------------------------------------------------------

# Does NOT use other canopy regression
#  Uses very particular own regression
# All post-regression adjustments are included in the calc_reg_cbd() function
calc_reg_cbd <- function(
  evt_lf = evt_lf,
  ch_mid_new = ch_mid_new,
  cc_new = cc_new,
  dist_bin = dist_bin,
  cg = cg
) {
  #pinion/juniper (FVT) binary
  pj_values <- c(2017, 2019, 2025, 2115, 2116, 2119)
  pj <- terra::ifel(evt_lf %in% pj_values, 1, 0)

  # python was:
  #  sh1: "(b('height') < 15) ? 0 : (b('height') < 30) ? 1 : 0"
  # Under 15 feet, return 0. Under 30 ft but not under 15 feet, return 1,
  #   otherwise, return 0.
  sh1_rcl <- tibble::tribble(
    ~from , ~to , ~becomes ,
    -Inf  ,  15 ,        0 ,
       15 ,  30 ,        1 ,
       30 , Inf ,        0
  ) %>%
    as.matrix()
  sh1 <- terra::classify(ch_mid_new, rcl = sh1_rcl, right = FALSE)

  #  sh2: "(b('height') < 15) ? 0 : (b('height')) < 30 ? 0 : 1"
  # Revising to be more succinct >=30 ft, then 1
  sh2_rcl <- tibble::tribble(
    ~from , ~to , ~becomes ,
    -Inf  ,  30 ,        0 ,
       30 , Inf ,        1
  ) %>%
    as.matrix()
  sh2 <- terra::classify(ch_mid_new, rcl = sh2_rcl, right = FALSE)

  # e = exp(1)
  rast_e <- terra::init(evt_lf, exp(1))

  ## Apply CBD equation
  # python GEE:
  # cbd = (
  #   ee.Image()
  #   .expression(
  #     " e ** (-2.4887057 + (0.0335917 * cov) + "
  #     "(-0.356861 * sh1) + -(0.6006381 * sh2) + "
  #     "(-1.10691 * pj) + (-0.0010804 * (cov * sh1)) "
  #     "+ (-0.0018324 * (cov * sh2)))",
  #     {
  #       "e": ee.Image.constant(math.e),
  #       "cov": post_cover_mid_img,
  #       "pj": pj,
  #       "sh1": sh1,
  #       "sh2": sh2,
  #     },
  #   )
  cbd_raw <- rast_e^(-2.4887057 +
    (0.0335917 * cc_new) +
    (-0.356861 * sh1) +
    -(0.6006381 * sh2) +
    (-1.10691 * pj) +
    (-0.0010804 * (cc_new * sh1)) +
    (-0.0018324 * (cc_new * sh2)))

  # This will create values CONUS-wide, far more than just disturbed areas.
  # Masking to disturbed here, but will also need to later after overrides.
  cbd_raw_dist <- terra::mask(cbd_raw, dist_bin, maskvalues = 1, inverse = TRUE)

  ## Adjust scale and range
  # LF CBD is in Kg / m^3 * 100 (integer)
  # Clamped to LF range of 0 to 45 (45 means >= 45)
  cbd_clamp <- terra::clamp(
    round(cbd_raw_dist * 100, digits = 0),
    lower = 0,
    upper = 45,
    values = TRUE
  )

  ## Overrides
  #  (Note that these will add extra values outside of disturbed-regressed,
  #   so will need to mask to disturbed-only later.
  #   Mask is much faster than ifel.)

  # Zero out where canopy guide is 0
  cbd_cg0 <- terra::mask(cbd_clamp, cg, maskvalues = 0, updatevalue = 0)

  # Where canopy guide is 2, manually set value to 1 (0.012kg/m^3)
  #  per LF TFCT canopy guide description/rules
  cbd_cg2 <- terra::mask(cbd_cg0, cg, maskvalues = 2, updatevalue = 1)

  # Where canopy guide is 3, manually set value to 3 (0.03 kg/m^3)
  #  per LF TFCT canopy guide description/rules
  # NOTE: This is a change from GEE python where it had been set to 1
  #       as like CG=2, but LFTFCT states 0.03 km/m^3 in this case
  cbd_cg3 <- terra::mask(cbd_cg2, cg, maskvalues = 3, updatevalue = 3)

  # Zero out where NEW CC is 0
  cbd_cc0 <- terra::mask(cbd_cg3, cc_new, maskvalues = 0, updatevalue = 0)

  ## Disturbed & update/fill in non-disturbed

  # Limit to ONLY disturbed pixels
  cbd_updtdist <- terra::mask(cbd_cc0, dist_bin, maskvalues = 1, inverse = TRUE)

  # Rename
  names(cbd_updtdist) <- "cbd"
  varnames(cbd_updtdist) <- "cbd"

  cbd_updtdist
}

# Run CBD regression with all adjustments
# returns disturbed & updated pixels only
cbd_updtdist <- calc_reg_cbd(
  evt_lf = evt_lf,
  ch_mid_new = ch_mid_new,
  cc_new = cc_new,
  dist_bin = dist_bin,
  cg = cg
)

if (save_updatedonly) {
  folder_ud <- file.path(folder_out_base, version_proj, "distonly_update")
  dir.create(folder_ud, showWarnings = FALSE, recursive = TRUE)

  terra::writeRaster(
    cbd_updtdist,
    file.path(
      folder_ud,
      paste0("cbd_updtonly_", version_proj, ".tif")
    ),
    gdal = c("COMPRESS=DEFLATE")
  )
}

# Fill in with baseline values anywhere where there is
#  no updated values (ie. not-disturbed-&-regression-calc'd)
cbd_updt <- terra::cover(cbd_updtdist, cbd_orig, values = NA)

#Save
terra::writeRaster(
  cbd_updt,
  file.path(
    folder_out_base,
    version_proj,
    paste0("cbd_", version_proj, ".tif")
  ),
  gdal = c("COMPRESS=DEFLATE")
)
