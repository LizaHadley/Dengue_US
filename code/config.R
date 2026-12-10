# code/config.R
# Paths, data settings and parameter values for the dengue model.
# Adapted from code/AgriResp_config.R.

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
# Epidemiological parameters (times in days, rates per day)
# ==============================================================================
# Provisional values. Sources, caveats and how each was checked are in
# notes/parameter_values.md. Comments give the range to test.
# All rates are constant: there is no seasonality or temperature dependence yet.

epi_pars <- list(
  # Humans
  alpha_h = 1 / 5,    # E to I; latent period 4 to 7 days
  gamma   = 1 / 6,    # recovery; infectious period 4 to 12 days

  # Mosquitoes
  alpha_v = 1 / 10,   # extrinsic incubation 6.5 to 15 days (temperature dependent)
  mu_v    = 1 / 14,   # death; lifespan 3.5 to 42 days (field data suggest short)
  b_v     = 1 / 14,   # birth; set equal to mu_v so mosquito numbers are constant

  # Transmission
  beta_vh   = 0.33,   # per bite, mosquito to human; 0.10 to 0.75
  beta_hv   = 0.33,   # per bite, human to mosquito; 0.10 to 0.75
  bite_rate = 0.63,   # human blood meals per mosquito per day; 0.5 to 0.76

  # Differences between groups (no direct evidence: treat as scenarios)
  sigma_c        = 1, # community biting exposure (reference group)
  sigma_a        = 1, # farmworker biting exposure; 1 to 2
  crowding_boost = 0  # extra biting in crowded households; 0 to 0.3
)

# Starting mosquito population
mosquito_settings <- list(
  per_person = 1,     # assumed, not measured; 0.5 to 10. Sv0 + Iv0 = per_person * people
  Ev0        = 0,
  Iv0        = 10     # infectious mosquitoes that start the outbreak
)

# ==============================================================================
# California crop values, USD, 2024
# ==============================================================================
# USDA NASS figures as used in Bardsley et al., 2026 (Table S6). The lettuce
# figure is for all head lettuce, of which iceberg is one type.
# Names match the commodity column of the movements_*.csv files.

crop_values_usd <- c(
  "Strawberries"     = 3456522000,
  "Lettuce, Iceberg" = 1245105000,
  "Oranges"          =  852507000
)

# ==============================================================================
# Household structure (as in Bardsley et al., 2026)
# ==============================================================================

household_settings <- list(
  max_hh_size = 7,         # Households of 7+ are grouped as size 7

  # How much more likely a household of max_hh_size is to be crowded than a
  # household of size 2 (size-1 households are never crowded); 1 to 3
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
