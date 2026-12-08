# code/import_acs.R
# County-level American Community Survey (ACS) data: household sizes, crowding,
# share of workers in agriculture, and population.
# Adapted from code/AgriResp_import_acs.R.
#
# Requires: a Census API key, set as CENSUS_API_KEY in ~/.Renviron
#   (free from https://api.census.gov/data/key_signup.html)
#
# Outputs:
#   acs_data          - one row per county and household size
#   acs_data_regional - one row per NAWS region and household size

library(tidyverse)
library(tidycensus)
library(tigris)
library(sf)

if (!exists("data_settings")) source("code/config.R")
options(tigris_use_cache = TRUE)

if (file.exists("~/.Renviron")) readRenviron("~/.Renviron")
if (!nzchar(Sys.getenv("CENSUS_API_KEY"))) {
  stop("CENSUS_API_KEY is not set. Add it to ~/.Renviron (see top of this file).")
}

acs_year <- data_settings$acs_year

# ==============================================================================
# County -> NAWS region lookup
# ==============================================================================

stateregion <- read_csv(paths$state_region, show_col_types = FALSE)

county_lookup <- counties(cb = TRUE, year = acs_year) %>%
  st_drop_geometry() %>%
  select(GEOID, STUSPS, STATE_NAME) %>%
  inner_join(stateregion, by = "STATE_NAME")

# ==============================================================================
# Household sizes (table B11016)
# ==============================================================================

# Size-1 households only appear under "non-family", hence the numbering
hhsize_vars <- c(
  total = "B11016_001",
  hh2fm = "B11016_003", hh3fm = "B11016_004", hh4fm = "B11016_005",
  hh5fm = "B11016_006", hh6fm = "B11016_007", hh7fm = "B11016_008",
  hh1nf = "B11016_010", hh2nf = "B11016_011", hh3nf = "B11016_012",
  hh4nf = "B11016_013", hh5nf = "B11016_014", hh6nf = "B11016_015",
  hh7nf = "B11016_016"
)

acs_hhsize <- get_acs(
  geography = "county", variables = hhsize_vars,
  year = acs_year, survey = "acs5", output = "wide"
) %>%
  mutate(
    prop_1 = hh1nfE / totalE,
    prop_2 = (hh2fmE + hh2nfE) / totalE,
    prop_3 = (hh3fmE + hh3nfE) / totalE,
    prop_4 = (hh4fmE + hh4nfE) / totalE,
    prop_5 = (hh5fmE + hh5nfE) / totalE,
    prop_6 = (hh6fmE + hh6nfE) / totalE,
    prop_7 = (hh7fmE + hh7nfE) / totalE
  ) %>%
  select(GEOID, NAME, starts_with("prop_")) %>%
  pivot_longer(starts_with("prop_"), names_to = "hhSize",
               names_prefix = "prop_", values_to = "prop") %>%
  mutate(hhSize = as.numeric(hhSize))

# ==============================================================================
# Crowding: more than 1 person per room (table B25014)
# ==============================================================================

crowding_vars <- c(
  total = "B25014_001",
  owner_1 = "B25014_005", owner_2 = "B25014_006", owner_3 = "B25014_007",
  renter_1 = "B25014_011", renter_2 = "B25014_012", renter_3 = "B25014_013"
)

acs_crowding <- get_acs(
  geography = "county", variables = crowding_vars,
  year = acs_year, survey = "acs5", output = "wide"
) %>%
  mutate(prop_crowded = (owner_1E + owner_2E + owner_3E +
                           renter_1E + renter_2E + renter_3E) / totalE) %>%
  select(GEOID, NAME, prop_crowded)

# ==============================================================================
# Share of employed people working in agriculture (table C24030)
# ==============================================================================

# The Census category also includes forestry, fishing and hunting
ag_vars <- c(
  total_employed = "C24030_001",
  ag_male = "C24030_004",
  ag_female = "C24030_031"
)

acs_ag <- get_acs(
  geography = "county", variables = ag_vars,
  year = acs_year, survey = "acs5", output = "wide"
) %>%
  mutate(prop_ag_workers = (ag_maleE + ag_femaleE) / total_employedE) %>%
  select(GEOID, NAME, prop_ag_workers)

# ==============================================================================
# Population (table B01003)
# ==============================================================================

acs_pop <- get_acs(
  geography = "county", variables = "B01003_001",
  year = acs_year, survey = "acs5"
) %>%
  select(GEOID, NAME, population = estimate)

# ==============================================================================
# Combine
# ==============================================================================

acs_data <- acs_hhsize %>%
  left_join(acs_crowding, by = c("GEOID", "NAME")) %>%
  left_join(acs_ag, by = c("GEOID", "NAME")) %>%
  left_join(acs_pop, by = c("GEOID", "NAME")) %>%
  inner_join(county_lookup, by = "GEOID")

# ==============================================================================
# Regional summaries (population-weighted)
# ==============================================================================

acs_data_regional <- acs_data %>%
  group_by(REGION6, hhSize) %>%
  summarise(
    prop = weighted.mean(prop, population),
    prop_crowded = weighted.mean(prop_crowded, population),
    prop_ag_workers = weighted.mean(prop_ag_workers, population),
    population = sum(population),
    .groups = "drop"
  )

# ==============================================================================
# Each county's deviation from its regional mean
# (used to adjust the regional NAWS data to a county)
# ==============================================================================

acs_data <- acs_data %>%
  left_join(
    select(acs_data_regional, REGION6, hhSize,
           prop_mean = prop, prop_crowded_mean = prop_crowded),
    by = c("REGION6", "hhSize")
  ) %>%
  mutate(
    hhSize_factor = prop / prop_mean,
    crowded_factor = prop_crowded / prop_crowded_mean,
    hhSize_diff = prop - prop_mean,
    crowded_diff = prop_crowded - prop_crowded_mean
  ) %>%
  select(-prop_mean, -prop_crowded_mean)
