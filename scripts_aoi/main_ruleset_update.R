# Main coordination script to update ruleset for new LF version

### Packages & Function --------------------------------------------------------

if (!require("pacman")) {
  install.packages("pacman")
}
pacman::p_load(
  tidyverse, # note: purr is part of core tidyverse
  terra,
  stringr,
  sf,
  nngeo
)

source(file.path("scripts_aoi", "functions_variables", "common_variables.R"))

### User settings --------------------------------------------------------------

# Either read in a params file, or set the following LF version parameter:
#  This is the LANDFIRE version, so e.g. LF 2024 is "2024"
version_target <- "2024"

### Ruleset process ------------------------------------------------------------

# Must have FVT, FVH, FVC of LF version target downloaded and in LF directory
source(file.path("scripts_aoi", "1_ruleset", "0_encoding_preprocess.R"))

# Prior to the following scripts, the Master_CMB table from the
#  appropriate MS Access LFTFCT ruleset database must have been extracted:
# 1. Open .mdb in MS Access
# 2. Right-click each table name (e.g. Master_CMB) and Export
# 3. Pick text file (change to .csv).
# 4. Pick delimited, comma, and INCLUDE headers on first row
source(file.path("scripts_aoi", "1_ruleset", "1_parse_zone.R"))
source(file.path("scripts_aoi", "1_ruleset", "2_neighboring_rules.R"))
