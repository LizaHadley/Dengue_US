# code/config.R
# Paths and data settings for the dengue model.
# Adapted from code/AgriResp_config.R.
#
# Epidemiological parameters (transmission, incubation, mosquito rates etc.)
# are deliberately not set here yet.

# ==============================================================================
# File paths (relative to the repo root)
# ==============================================================================

paths <- list(
  # Household data
  naws_data    = "data/naws_all.sas7bdat",  # not in the repo
  state_region = "data/stateregion.csv",    # 48 contiguous states only

  # Crop shipment volumes
  movements_apples       = "data/movements_apples.csv",
  movements_avocados     = "data/movements_avocados.csv",
  movements_cherries     = "data/movements_cherries.csv",
  movements_grapefruit   = "data/movements_grapefruit.csv",
  movements_grapes       = "data/movements_grapes.csv",
  movements_lemons       = "data/movements_lemons.csv",
  movements_lettuce      = "data/movements_lettuce.csv",
  movements_limes        = "data/movements_limes.csv",
  movements_mangoes      = "data/movements_mangoes.csv",
  movements_oranges      = "data/movements_oranges.csv",
  movements_strawberries = "data/movements_strawberries.csv",

  # Output directories
  output_dir  = "output",
  figures_dir = "figures"
)

# ==============================================================================
# Data settings
# ==============================================================================

data_settings <- list(
  acs_year        = 2022,  # ACS 5-year estimates ending this year
  naws_start_year = 2018,  # NAWS survey years to pool
  naws_end_year   = 2022
)

# ==============================================================================
# Household structure (values carried over from AgriResp)
# ==============================================================================

household_settings <- list(
  max_hh_size = 7,         # Households of 7+ are grouped as size 7

  # How much more likely a household of max_hh_size is to be crowded than a
  # household of size 2 (size-1 households are never crowded)
  crowding_fold_diff = 2,

  # How regional farmworker (NAWS) household data are adjusted to a county:
  #   "none"           - use the regional NAWS data as they are
  #   "multiplicative" - multiply by (county ACS / regional ACS mean)
  #   "additive"       - add (county ACS - regional ACS mean)
  adjust_hhvars = "additive"
)

# ==============================================================================
# NAWS regions
# ==============================================================================

region_map <- tibble::tibble(
  REGION6 = 1:6,
  REGION_NAME = c("East", "Southeast", "Midwest", "Southwest", "Northwest", "California"),
  REGION_ABBREV = c("EA", "SE", "MW", "SW", "NW", "CA")
)
