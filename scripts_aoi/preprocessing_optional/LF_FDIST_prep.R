# To prep Landfire FDIST for use
#  just adjusting categorical raster to play nice

### Packages & Function --------------------------------------------------------

if (!require("pacman")) {
  install.packages("pacman")
}
pacman::p_load(
  tidyverse,
  terra
)

source(file.path("scripts_aoi", "functions_variables", "common_variables.R"))

### User settings --------------------------------------------------------------

### Data in --------------------------------------------------------------------

fdist <- terra::rast(file.path(
  folder_lfdata_base,
  "LF2025_FDist_CONUS",
  "Tif",
  "LF2025_FDist_CONUS.tif"
))

#fdist
#levels(fdist)
activeCat(fdist) <- 0

# terra sees RBG categories and assumes something weird about INT1U datatype
#   instead of INT2S during a subst() call
# Strip down just to DIST code
fdist_int <- as.int(fdist)

# Note: FIDST has background value of 0
# Code can handle that (as GEE-derived disturbances may also have
#   background values of 0),
# HOWEVER, since we are already modifying it, we will also remove background 0s
#  as well as substitute NA values in for LF NA-meaning values
fdist_clean <- terra::subst(
  fdist_int,
  from = c(-9999, -1111, 0),
  to = c(NA, NA, NA),
  others = NULL #keep other values as they are
)

# Save in LF folder, but new name
terra::writeRaster(
  fdist_clean,
  file.path(file.path(
    folder_lfdata_base,
    "LF2025_FDist_CONUS",
    "Tif",
    "LF2025_FDist_valuesonly.tif"
  )),
  gdal = c("COMPRESS=DEFLATE"),
  datatype = "INT2S"
)
