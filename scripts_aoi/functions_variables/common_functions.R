# Common functions across multiple scripts

### File helpers ---------------------------------------------------------------

# Read in a LANDFIRE raster
# Taking advantage of standard Landfire folder and naming schemes
get_LF_raster <- function(lf_var, folder_lfdata_base, version_target) {
  # fbfm40 : handle common short/variant names
  fm_vars <- c("fbfm40", "FBFM40", "fm40", "FM40", "fbfm", "FBFM")
  lf_var <- dplyr::if_else(lf_var %in% fm_vars, "FBFM40", lf_var)
  # handle both lower or upper case input
  lf_var_upper <- toupper(lf_var)

  # BPS 2020 has a different naming scheme than other LF layers
  #
  if (lf_var_upper == "BPS") {
    folder_bps <- list.files(
      path = folder_lfdata_base,
      #version_bps
      pattern = paste0("^LF", version_target, "_BPS_", "[0-9]*", "_CONUS$"),
      include.dirs = TRUE,
      full.names = TRUE
    )
    file_bps <- list.files(
      path = file.path(folder_bps, "Tif"),
      pattern = paste0("\\.tif$"),
      full.names = TRUE
    )
    # Note: we are using the Raster values (in rules too)
    # R will default and perhaps show BPS_MODEL instead but math is on raster value
    this_rast <- terra::rast(file_bps)
  } else {
    # match file name
    this_file <- list.files(
      path = folder_lfdata_base,
      pattern = paste0(
        "^LF",
        version_target,
        "_",
        lf_var_upper,
        "_CONUS\\.tif$"
      ),
      recursive = TRUE,
      full.names = TRUE
    )
    this_rast <- terra::rast(this_file)
  }
  this_rast
}

# Function to get preprocessed raster in project folder. like get_LF_raster() but
#  for preprocessed data. More variety of vars: coded and midpoint rasters
get_preproc_raster <- function(
  lf_proc_var = c(
    "bps_coded",
    "cbd",
    "cbh",
    "cc",
    "ch",
    "fbfm40",
    "fvc_coded",
    "fvc_midpoints",
    "fvh_coded",
    "fvh_midpoints",
    "fvt_coded"
  ),
  folder_lfproc_aoi = file.path(
    folder_out_base,
    version_proj,
    "lf_processed_aoi"
  ),
  version_target
) {
  # fbfm40 : handle common short/variant names
  fm_vars <- c("fbfm40", "FBFM40", "fm40", "FM40", "fbfm", "FBFM")
  lf_proc_var <- dplyr::if_else(lf_proc_var %in% fm_vars, "fbfm40", lf_proc_var)
  # handle both lower or upper case input
  lf_proc_var_lower <- tolower(lf_proc_var)

  # Find target in pre-processed LANDFIRE data at project-level
  this_file <- list.files(
    path = folder_lfproc_aoi,
    pattern = paste0("^LF", version_target, "_", lf_proc_var_lower, "\\.tif$"),
    full.names = TRUE
  )
  # error check if this_file is empty
  # identical(this_file, character(0)) or length(this_file)==0 ?
  if (length(this_file) == 0) {
    stop(paste0(
      "Could not find processed variable ",
      lf_proc_var,
      " as ",
      paste0("LF", version_target, "_", lf_proc_var_lower, ".tif"),
      " in ",
      folder_lfproc_aoi
    ))
  }
  this_rast <- terra::rast(this_file)
}

# Get new updated fuel layer raster
get_updated_raster <- function(
  fuel_var = c("cbd", "cbh", "cc", "ch", "fbfm40"),
  folder_proj = file.path(folder_out_base, version_proj)
) {
  # handle both lower or upper case input
  fuel_var <- tolower(fuel_var)
  # fbfm40 : handle common short/variant names
  fm_vars <- c("fbfm40", "fm40", "fbfm", "fm")
  fuel_var <- dplyr::if_else(fuel_var %in% fm_vars, "fbfm40", fuel_var)

  # Find target in final fuel raster at project-level
  this_file <- list.files(
    path = folder_proj,
    pattern = paste0("^", fuel_var, "_", version_proj, "\\.tif$"),
    full.names = TRUE
  )
  this_rast <- terra::rast(this_file)
}

### Spatial --------------------------------------------------------------------

clip_by_aoi <- function(my_rast, aoi, mask = TRUE) {
  # expecting my_rast as a spatRaster, my_aoi as a spatVector
  ## first check if AOI is covered by raster
  ##  if not, extend() first (so has NAs rather than failing)
  # switch to sf to use st_covered_by()
  aoi_ext_sf <- terra::ext(aoi) %>% terra::vect() %>% sf::st_as_sf()
  rast_ext_sf <- terra::ext(my_rast) %>% terra::vect() %>% sf::st_as_sf()
  # covered_by returns sparse geometry binary predicate, extracting TRUE/FALSE
  if (as.matrix(sf::st_covered_by(aoi_ext_sf, rast_ext_sf))[1, 1]) {
    # if true, then aoi in within/boundary of raster, and do not need to extend
    rast_to_clip <- my_rast
  } else {
    # if false, then extend the raster to aoi before clipping
    # this adds NAs rather than failing with an error
    rast_to_clip <- terra::extend(my_rast, aoi)
    # Return warning message
    # TODO Consider also passing in some kind of name to get more descriptive
    warning("The AOI had larger extents than the raster.")
  }
  # default is to clip & mask raster just to AOI boundaries
  # but can also just do EXTENT if needed
  # DEVELOPER NOTE: Using safe "two-step" method because
  #  older versions of terra had issues with masking from large rasters with
  #  small AOIs. (Would get mask back instead of values.)
  #  And more recent versions didn't limit extent with only mask=TRUE step
  # DEVELOPER NOTE 2 : crop() default is touches = TRUE
  #  (any pixel even touched by boundary).
  rast_clip <- terra::crop(rast_to_clip, aoi, mask = FALSE)
  if (mask) {
    # this will be safe two-step crop, by using the previous result
    rast_clip <- terra::crop(rast_clip, aoi, mask = mask)
  }
  rast_clip
}

# Zones that overlap the AOI
#  from all zones (90 km buffer)
identify_zones <- function(aoi, zones90km_sf) {
  # AOI vect to sf
  aoi_sf <- aoi %>% sf::st_as_sf()
  # which intersects?
  # st_intersection() gives warning about assuming spatial constant attribute variables
  # suppress that one warning while letting any others through
  handle_const_attr <- function(w) {
    condition <- conditionMessage(w)
    if (
      grepl(
        "attribute variables are assumed to be spatially constant",
        condition
      )
    ) {
      invokeRestart("muffleWarning")
    }
  }
  withCallingHandlers(
    aoi_zones_sf <- sf::st_intersection(zones90km_sf, aoi_sf),
    warning = handle_const_attr
  )

  # list of zone numbers that overlap with AOI
  zones_lim <- aoi_zones_sf %>% dplyr::pull(ZONE_NUM)
}
