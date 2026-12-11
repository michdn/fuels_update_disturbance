# Main coordination script
# 1. Sources all needed packages and custom functions
# 2. Reads in user parameters (single read in now)
# 3. Runs each fuel layer update script

### Packages & Functions -------------------------------------------------------

if (!require("pacman")) {
  install.packages("pacman")
}
pacman::p_load(
  tidyverse, # TODO probably need list of actually used w/in tidyverse?
  tidyselect,
  terra,
  sf
)

source(file.path("scripts_aoi", "functions_variables", "common_variables.R"))
source(file.path("scripts_aoi", "functions_variables", "common_functions.R"))
source(file.path(
  "scripts_aoi",
  "functions_variables",
  "preprocessing_functions.R"
))
source(file.path(
  "scripts_aoi",
  "functions_variables",
  "fuelupdate_functions.R"
))

### User Parameters ------------------------------------------------------------

source(file.path("scripts_aoi", "0_parameters", "dev_pstx.R"))

#save a copy of only-updated disturbed pixels (does not affect final output)
save_updatedonly <- TRUE

### QA settings ----------------------------------------------------------------

#save out encoded pixels that do not match rules, per zone
# QA setting
save_unmatched <- TRUE

# Save out encoded pixel values that do not match rules per zone
# In canopy guide and fbfm scripts
# QA setting
save_qa <- TRUE

### Coordination scripts -------------------------------------------------------

(start_time0 <- Sys.time())
source(file.path(
  "scripts_aoi",
  "2_fuel_updates",
  "0_preprocess_aoi.R"
))
(end_time0 <- Sys.time())
(end_time0 - start_time0)

(start_time1 <- Sys.time())
source(file.path(
  "scripts_aoi",
  "2_fuel_updates",
  "1_dist_criteria_encoding_aoi.R"
))
(end_time1 <- Sys.time())
(end_time1 - start_time1)

(start_time2 <- Sys.time())
source(file.path("scripts_aoi", "2_fuel_updates", "2_fbfm40_aoi.R"))
(end_time2 <- Sys.time())
(end_time2 - start_time2)

(start_time3 <- Sys.time())
source(file.path("scripts_aoi", "2_fuel_updates", "3_canopy_guide_aoi.R"))
(end_time3 <- Sys.time())
(end_time3 - start_time3)
(start_time3 <- Sys.time())

source(file.path("scripts_aoi", "2_fuel_updates", "4_CC_aoi.R"))
(end_time4 <- Sys.time())
(end_time4 - start_time4)

(start_time5 <- Sys.time())
source(file.path("scripts_aoi", "2_fuel_updates", "5_CH_aoi.R"))
(end_time5 <- Sys.time())
(end_time5 - start_time5)

(start_time6 <- Sys.time())
source(file.path("scripts_aoi", "2_fuel_updates", "6_CBH_aoi.R"))
(end_time6 <- Sys.time())
(end_time6 - start_time6)

(start_time7 <- Sys.time())
source(file.path("scripts_aoi", "2_fuel_updates", "7_CBD_aoi.R"))
(end_time7 <- Sys.time())
(end_time7 - start_time7)
