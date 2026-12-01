# Updates CBH

# Only updates disturbed areas
# Uses canopy guide, updated CC and CH,
#      EVT (FVT), DIST, and
#      Pre-generated disturbance regression table (CBH)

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

# from 1_dist_criteria_encoding_aoi.R
enc_rast_dist <- terra::rast(file.path(
  folder_out_base,
  version_proj,
  "processing",
  "encoded_regression_distonly.tif"
))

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

# preprocessed project folder (created in 0_preprocess_aoi.R)
folder_lfproc_aoi <- file.path(
  folder_out_base,
  version_proj,
  "lf_processed_aoi"
)

# Existing canopy
cbh_orig <- get_preproc_raster(
  lf_proc_var = "cbh",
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

### CBH regress & update -------------------------------------------------------

# Apply the base regression equation for the variable
cbh_reg_base <- calc_reg_base(
  var_layer = "cbh",
  enc_rast_dist = enc_rast_dist,
  folder_lfproc_aoi = folder_lfproc_aoi,
  version_target = version_target,
  folder_lfrules_base = folder_lfrules_base
)

## Adjust scale and range
# CBH has precision of one decimal place,
#  multiplied by 10 -- to be integer value (no decimal)
cbh_10int <- round(cbh_reg_base * 10, digits = 0)
# Clamp values between 0 to 100.
#  (Top value of 100 means CBH >= 10 meters)
cbh_clamp <- terra::clamp(cbh_10int, lower = 0, upper = 100, values = TRUE)

## Override values
#  Note that these will add extra values outside of disturbed-regressed,
#   so will need to mask to disturbed only later.

# Zero out where canopy guide is 0
cbh_cg0 <- terra::mask(cbh_clamp, cg, maskvalues = 0, updatevalue = 0)

# Where canopy guide is 2, manually set value to 100 (10m)
#  per LF TFCT canopy guide description/rules
cbh_cg2 <- terra::mask(cbh_cg0, cg, maskvalues = 2, updatevalue = 100)

# Zero out where NEW CC is 0
cbh_cc0 <- terra::mask(cbh_cg2, cc_new, maskvalues = 0, updatevalue = 0)

# "CBH can't be larger than CH; where it is, reduce CBH to 2/3 of CH"
# Terra 1.9.7 or above: see https://github.com/rspatial/terra/issues/2058
cbh_ch <- terra::ifel(
  cbh_cc0 > ch_new,
  round(ch_new * 0.667, digits = 0),
  cbh_cc0
)

# Limit to ONLY disturbed pixels
cbh_updtdist <- terra::mask(cbh_ch, dist_bin, maskvalues = 1, inverse = TRUE)

# Rename
names(cbh_updtdist) <- "cbh"
varnames(cbh_updtdist) <- "cbh"

if (save_updatedonly) {
  folder_ud <- file.path(folder_out_base, version_proj, "distonly_update")
  dir.create(folder_ud, showWarnings = FALSE, recursive = TRUE)

  terra::writeRaster(
    cbh_updtdist,
    file.path(
      folder_ud,
      paste0("cbh_updtonly_", version_proj, ".tif")
    ),
    gdal = c("COMPRESS=DEFLATE")
  )
}

# Fill in with baseline values anywhere where there is
#  no updated values (ie. not-disturbed-&-regression-calc'd)
cbh_updt <- terra::cover(cbh_updtdist, cbh_orig, values = NA)

#Save
terra::writeRaster(
  cbh_updt,
  file.path(
    folder_out_base,
    version_proj,
    paste0("cbh_", version_proj, ".tif")
  ),
  gdal = c("COMPRESS=DEFLATE")
)
