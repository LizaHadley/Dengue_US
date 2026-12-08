# code/import_naws.R
# National Agricultural Workers Survey (NAWS) data: farmworker household sizes
# and crowding, by NAWS region.
# Adapted from code/AgriResp_import_naws.R.
#
# Requires: data/naws_all.sas7bdat (not in the repo)
#
# Output:
#   naws_data - one row per NAWS region and household size
#
# Difference from the AgriResp version: records with a missing household size or
# crowding value are dropped. There, a missing size was counted as 7+ and a
# missing crowding value as not crowded.

library(tidyverse)
library(haven)

if (!exists("data_settings")) source("code/config.R")

# Key variables:
#   FY       - survey financial year
#   D52      - number of people sleeping in the housing unit
#   CROWDED1 - 1 if the household is crowded
#   REGION6  - NAWS region
#   PWTYCRD  - survey weight
naws <- read_sas(paths$naws_data)

naws_years <- naws %>%
  filter(FY >= data_settings$naws_start_year,
         FY <= data_settings$naws_end_year)

# ==============================================================================
# Household sizes
# ==============================================================================

naws_hh <- naws_years %>%
  filter(!is.na(D52), D52 >= 1) %>%
  mutate(hhSize = pmin(as.numeric(D52), household_settings$max_hh_size)) %>%
  group_by(REGION6, hhSize) %>%
  summarise(weight = sum(PWTYCRD), .groups = "drop_last") %>%
  mutate(prop = weight / sum(weight)) %>%
  ungroup() %>%
  select(REGION6, hhSize, prop) %>%
  # Keep every size in every region, so county adjustments line up
  complete(REGION6, hhSize = seq_len(household_settings$max_hh_size),
           fill = list(prop = 0))

# ==============================================================================
# Crowding
# ==============================================================================

naws_crowding <- naws_years %>%
  filter(!is.na(CROWDED1)) %>%
  group_by(REGION6) %>%
  summarise(prop_crowded = weighted.mean(CROWDED1 == 1, PWTYCRD))

# ==============================================================================
# Combine
# ==============================================================================

naws_data <- naws_hh %>%
  left_join(naws_crowding, by = "REGION6") %>%
  left_join(region_map, by = "REGION6") %>%
  select(REGION6, REGION_NAME, REGION_ABBREV, hhSize, prop, prop_crowded)
