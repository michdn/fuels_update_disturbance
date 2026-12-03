# FM40 update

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

#save out encoded pixels that do not match rules, per zone
# QA setting
save_qa <- TRUE

### Settings -------------------------------------------------------------------

#preventing scientific notation
options(scipen = 999)

#To avoid issues with large numbers, tell terra to use
#  64 bit numbers, otherwise will see rounding on the
#  very large encoded numbers.
# ABSOLUTELY CRITICAL SETTING, DO NOT CHANGE
terra::terraOptions(datatype = "FLT8S") #FLT8S

# AOI-limited area
#  Use 90km as 'default' for the largest landscape before clip
folder_zones <- file.path(folder_mapzones, "per_zone_rasters_90km")

# out folder
folder_out_zone <- file.path(
  folder_out_base,
  version_proj,
  "processing",
  "FBFM40_update_zone"
)
dir.create(folder_out_zone, showWarnings = FALSE, recursive = TRUE)

### Data in --------------------------------------------------------------------

# LFTFC rules by zone (with neighbors)
#location of LFTFCT ruleset, encoded, with neighboring zones
folder_cmb <- file.path(
  folder_lfrules_base,
  paste0("rules_wneighbors_LF", version_target)
)

# Disturbance
# Set in the project parameters
# Here, only needed for QA though
if (save_qa) {
  dist_orig <- terra::rast(dist_file)
  dist <- clip_by_aoi(dist_orig, aoi = aoi, mask = TRUE)
}

# Encoded DIST & criteria raster
coded_dist <- terra::rast(file.path(
  folder_out_base,
  version_proj,
  "processing",
  "encoded_rule_criteria_distonly.tif"
))

# preprocessed project folder (created in 0_preprocess_aoi.R)
folder_lfproc_aoi <- file.path(
  folder_out_base,
  version_proj,
  "lf_processed_aoi"
)

# Existing FBFM40
fbfm40 <- get_preproc_raster(
  lf_proc_var = "fbfm40",
  folder_lfproc_aoi = folder_lfproc_aoi,
  version_target = version_target
)

### Identify zones -------------------------------------------------------------

zones_lim <- identify_zones(aoi = aoi, zones90km_sf = zones90km_sf)

### FBFM40 by zone -------------------------------------------------------------

# lapply side effect is printing info about the rasters to the console
# if wanted, wrap inside invisible() to prevent this. Maybe a 'silent' mode?

lapply(
  X = zones_lim,
  FUN = update_fbfm40_by_zone,
  aoi = aoi,
  version_target = version_target,
  coded_dist = coded_dist,
  dist = dist, # with save_qa = TRUE, otherwise can be NULL
  folder_cmb = folder_cmb,
  folder_zones = folder_zones,
  folder_out = folder_out_zone,
  save_updatedonly = save_updatedonly,
  save_qa = save_qa,
  folder_qa = file.path(folder_out_base, version_proj, "qa")
)

### Merge ----------------------------------------------------------------------

# FIXME adapt cg to fbfm below

# Read in all created above
files_fbfm <- list.files(
  path = folder_out_zone,
  pattern = "^fbfm40_z.*\\.tif$",
  full.names = TRUE
)

if (!length(files_fbfm) == length(zones_lim)) {
  stop(paste0(
    "Incorrect number of fbfm40 per zone rasters. Found ",
    length(files_fbfm),
    ", but",
    length(zones_lim),
    "were expected."
  ))
}
#put all into a raster collection (this does not mind different extents)
sprc_fbfm <- do.call(terra::sprc, list(files_fbfm))

#Do not use algo 1 as it resamples. Use algo 3 if a vrt is needed.
# As the zones were rasterized, and that raster was used to
#  mask the per zone steps, we know there is no issues with
#  e.g. sf crop and ending up with missing or overlapping pixels.
# Can use the simpler and faster merge (but NOT algo 1 which resamples).
# Will have to fix outer extents (it will shave off edges if no data).
fbfm_merged <- terra::merge(sprc_fbfm, algo = 2)

# Fixing extents (can trim off edges in CONUS test cases, so keeping here just in case)
# using aoi clipped dist
fbfm_aoi <- terra::extend(fbfm_merged, dist)
varnames(fbfm_aoi) <- "fbfm40"

#Save
terra::writeRaster(
  fbfm_aoi,
  file.path(
    folder_out_base,
    version_proj,
    paste0("fbfm40_", version_proj, ".tif")
  ),
  gdal = c("COMPRESS=DEFLATE"),
  datatype = "INT2S"
)
