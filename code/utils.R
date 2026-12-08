# code/utils.R
# Dengue-specific helper functions: household state-table generation, initial
# conditions, and odin output formatting for the household-structured SEIR
# (human) / SEI (mosquito) model in code/epimodels.R.
#
# Generalizes the analogous household-bookkeeping helpers in
# code/AgriResp_utils.R (generate_household_state_table(), format_output_hh(),
# format_output_indiv()) from a 3-way (x=S, y=I, z=R) SIR composition with 2
# transition types, to a 4-way (x=S, e=E, y=I, z=R) SEIR composition with 3
# transition types. AgriResp_utils.R is deliberately left untouched — this is
# new, dengue-specific code, kept in its own namespace/file.

library(tidyverse)

# ==============================================================================
# Household state generation
# ==============================================================================

#' Generate Household State Table for the Dengue SEIR Model
#'
#' Enumerates every household composition (x, e, y, z) = (susceptible, exposed,
#' infectious, recovered) member counts, with x + e + y + z = hh_size in
#' [n_min, n_max], and computes the three neighbor-transition indices used by
#' the household-indexed odin model in code/epimodels.R:
#' - inf_index:  x -> e (vector-mediated infection)
#' - prog_index: e -> y (incubation progression; new vs AgriResp's SIR model,
#'   which only ever needed 2 transition types since it had no E compartment)
#' - rec_index:  y -> z (recovery)
#'
#' Each index gives the state that the current state receives inflow FROM via
#' that transition (i.e. the neighboring state with one more member in the
#' "earlier" compartment and one fewer in the "later" compartment of that
#' transition) — the same convention as rec_index/inf_index in
#' generate_household_state_table() (code/AgriResp_utils.R), generalized from
#' 2 transition types to 3. A value of 0 means no such neighboring state
#' exists (sentinel, matched by `if (index > 0) ... else 0` in the odin model).
#'
#' Household composition columns (x, e, y, z) are NOT population-tagged: they
#' describe a shared, generic state space used identically for both the
#' community (c) and agricultural-worker (a) subpopulations in epimodels.R,
#' exactly as AgriResp's x/y/z columns were shared across its two
#' subpopulations. Population identity only enters via the state-distribution
#' arrays (Hc[]/Ha[]) that index into this table.
#'
#' @param n_min,n_max Integer. Household size bounds. Default 1, 7.
#' @param crowding Logical. If TRUE, duplicate every state into a crowded/
#'   non-crowded pair (same convention as generate_household_state_table()):
#'   state indices for the crowded copy are offset by +n_states, and any
#'   nonzero transition index in the crowded copy is offset likewise, so the
#'   two crowding blocks are self-contained index spaces.
#' @return Tibble with columns x, e, y, z, hh_size, state_index, inf_index,
#'   prog_index, rec_index, and (if crowding = TRUE) crowded.
generate_household_state_table_dengue <- function(n_min = 1, n_max = 7, crowding = FALSE) {

  # Create all possible (x, e, y, z) combinations
  states <- expand.grid(
    x = 0:n_max,
    e = 0:n_max,
    y = 0:n_max,
    z = 0:n_max
  ) %>%
    mutate(hh_size = x + e + y + z) %>%
    filter(hh_size <= n_max) %>%
    filter(hh_size >= n_min) %>%
    arrange(hh_size, x, e, y, z) %>%
    mutate(state_index = row_number())

  # Helper to find state index for a given (x, e, y, z)
  find_index <- function(x_, e_, y_, z_) {
    idx <- states %>%
      filter(x == x_, e == e_, y == y_, z == z_) %>%
      pull(state_index)
    if (length(idx) == 0) return(0) else return(idx)
  }

  # Compute transition indices
  states <- states %>%
    rowwise() %>%
    mutate(
      # x -> e (vector-mediated infection): source has one more x, one fewer e
      inf_index  = if (e > 0 && x < n_max) find_index(x + 1, e - 1, y, z) else 0,
      # e -> y (incubation progression): source has one more e, one fewer y
      prog_index = if (y > 0 && e < n_max) find_index(x, e + 1, y - 1, z) else 0,
      # y -> z (recovery): source has one more y, one fewer z
      rec_index  = if (z > 0 && y < n_max) find_index(x, e, y + 1, z - 1) else 0
    ) %>%
    ungroup()

  # If crowding is enabled, duplicate states with crowding indicator
  if (crowding) {
    n_states <- nrow(states)

    states_crowded <- states %>%
      mutate(state_index = state_index + n_states) %>%
      mutate(across(c(inf_index, prog_index, rec_index),
                     ~ case_when(. > 0 ~ . + n_states, TRUE ~ 0)))

    states <- bind_rows(
      mutate(states, crowded = 0),
      mutate(states_crowded, crowded = 1)
    )
  }

  return(states)
}

# ==============================================================================
# Initial conditions
# ==============================================================================

#' Spread Crowding Across Household Sizes
#'
#' Splits an overall proportion of crowded households into size-specific
#' proportions that rise linearly with household size. Size-1 households are
#' never crowded. Adapted from adjust_crowding() (code/AgriResp_utils.R).
#'
#' @param hh_dist Data frame for ONE place: hhSize, prop, prop_crowded.
#' @param fold_diff How much more likely a household of size n_max is to be
#'   crowded than a household of size 2.
#' @param n_max Maximum household size.
#' @return hh_dist with an extra column, prop_crowded_adj.
adjust_crowding <- function(hh_dist, fold_diff = 1, n_max = 7) {

  multiplier <- ifelse(hh_dist$hhSize == 1, 0,
                       1 + (fold_diff - 1) * (hh_dist$hhSize - 2) / (n_max - 2))
  prop <- hh_dist$prop / sum(hh_dist$prop)
  prop_crowded_adj <- hh_dist$prop_crowded * multiplier / sum(prop * multiplier)

  if (!all(is.finite(prop_crowded_adj)) || any(prop_crowded_adj > 1)) {
    stop("Overall crowding is too high to spread across these household sizes.")
  }

  mutate(hh_dist, prop_crowded_adj = prop_crowded_adj)
}

#' Initial Household States for One Subpopulation
#'
#' Builds the init_c or init_a vector for dengue_model_twopop. Every household
#' starts fully susceptible, so seed an outbreak through Iv0.
#'
#' @param hh_dist Data frame for ONE place and subpopulation, one row per
#'   household size: hhSize, prop, prop_crowded.
#' @param states Output of generate_household_state_table_dengue(crowding = TRUE).
#' @param n_people Number of people in the subpopulation.
#' @param fold_diff,n_max Passed to adjust_crowding().
#' @return Numeric vector of household COUNTS (not proportions), ordered by
#'   state_index, with sum(counts * states$hh_size) equal to n_people.
make_initial_households_dengue <- function(hh_dist, states, n_people,
                                           fold_diff = 1, n_max = 7) {

  stopifnot(
    "hh_dist must have one row per household size (filter to one place)" =
      !anyDuplicated(hh_dist$hhSize),
    "states must be generated with crowding = TRUE" =
      "crowded" %in% names(states),
    "household sizes in hh_dist are missing from states" =
      all(hh_dist$hhSize %in% states$hh_size)
  )

  hh_dist <- adjust_crowding(hh_dist, fold_diff = fold_diff, n_max = n_max)

  # Share of households in each (size, crowded) combination, all susceptible
  susceptible <- bind_rows(
    transmute(hh_dist, x = hhSize, crowded = 0,
              frac = prop * (1 - prop_crowded_adj)),
    transmute(hh_dist, x = hhSize, crowded = 1,
              frac = prop * prop_crowded_adj)
  ) %>%
    mutate(e = 0, y = 0, z = 0)

  frac <- states %>%
    left_join(susceptible, by = c("x", "e", "y", "z", "crowded")) %>%
    arrange(state_index) %>%
    mutate(frac = replace_na(frac, 0)) %>%
    pull(frac)

  hh_size <- states$hh_size[order(states$state_index)]

  n_people * frac / sum(frac * hh_size)
}

#' Household Data and Population Sizes for One County
#'
#' Prepares the community (ACS) and agricultural-worker (NAWS) household
#' distributions for a county, and splits its population between the two.
#' Carried over from run_county_sim() in AgriResp's simulate.R.
#'
#' @param geoid County FIPS code (character).
#' @param acs_data From code/import_acs.R.
#' @param naws_data From code/import_naws.R.
#' @param adjust_hhvars "none", "multiplicative" or "additive" (see config.R).
#' @return List: hh_c, hh_a (inputs to make_initial_households_dengue()), and
#'   n_c, n_a (number of people).
get_county_households <- function(geoid, acs_data, naws_data,
                                  adjust_hhvars = c("additive", "multiplicative", "none")) {

  adjust_hhvars <- match.arg(adjust_hhvars)

  county <- acs_data %>% filter(GEOID == geoid) %>% arrange(hhSize)
  if (nrow(county) == 0) stop("County not found in acs_data: ", geoid)

  regional <- naws_data %>%
    filter(REGION6 == county$REGION6[1]) %>%
    arrange(hhSize) %>%
    inner_join(
      select(county, hhSize, hhSize_factor, hhSize_diff,
             crowded_factor, crowded_diff),
      by = "hhSize"
    )

  if (adjust_hhvars == "multiplicative") {
    regional <- mutate(regional,
                       prop = prop * hhSize_factor,
                       prop_crowded = prop_crowded * crowded_factor)
  } else if (adjust_hhvars == "additive") {
    regional <- mutate(regional,
                       prop = pmax(prop + hhSize_diff, 0),
                       prop_crowded = prop_crowded + crowded_diff)
  }

  hh_a <- regional %>%
    mutate(prop = prop / sum(prop),
           prop_crowded = pmin(pmax(prop_crowded, 0), 1)) %>%
    select(hhSize, prop, prop_crowded)

  list(
    hh_c = select(county, hhSize, prop, prop_crowded),
    hh_a = hh_a,
    n_c = county$population[1] * (1 - county$prop_ag_workers[1]),
    n_a = county$population[1] * county$prop_ag_workers[1]
  )
}

# ==============================================================================
# Output formatting
# ==============================================================================

#' Format Household-Level odin Output (Dengue Model)
#'
#' Parses odin model output columns named "Hc[<state_index>]" / "Ha[<state_index>]"
#' (produced by mod$run() for the household-indexed Hc[]/Ha[] state arrays in
#' code/epimodels.R) into a tidy long-format data frame, joined against the
#' household state table for composition detail.
#'
#' Mirrors format_output_hh() (code/AgriResp_utils.R), generalized to join on
#' the dengue state table's (x, e, y, z) columns instead of AgriResp's (x, y, z).
#' The column-name parsing itself (subpop tag + state index) is unaffected by
#' the 3-way -> 4-way composition change, since it depends only on the
#' "H<tag>[<index>]" naming pattern, not on how many compartments exist.
#'
#' @param model_output Data frame from `as_tibble(data.frame(mod$run(times)))`,
#'   with a `t` column plus "Hc[i]"/"Ha[i]" columns.
#' @param household_states Output of generate_household_state_table_dengue().
#' @return Tibble: t, state_index, prop_hh, subpop, x, e, y, z, hh_size, crowded.
format_output_hh_dengue <- function(model_output, household_states) {

  out <- model_output %>%
    pivot_longer(-t, names_to = "state_index", values_to = "prop_hh") %>%
    filter(substr(state_index, 1, 1) == "H") %>%
    mutate(subpop = substr(state_index, 2, 2)) %>%
    mutate(state_index = substr(state_index, 4, nchar(state_index) - 1)) %>%
    mutate(state_index = as.numeric(state_index)) %>%
    left_join(
      select(household_states, x, e, y, z, hh_size, state_index, crowded),
      by = "state_index"
    )

  return(out)
}

#' Format Individual-Level odin Output (Dengue Model)
#'
#' Aggregates household-level output (format_output_hh_dengue()) to
#' individual-level compartment proportions per (t, subpop), weighting each
#' household state's (x, e, y, z) member counts by its household-count
#' proportion. Mirrors format_output_indiv() (code/AgriResp_utils.R), extended
#' from S/I/R to S/E/I/R.
#'
#' @param model_output Data frame from `as_tibble(data.frame(mod$run(times)))`.
#' @param household_states Output of generate_household_state_table_dengue().
#' @return Tibble: t, subpop, S_indiv, E_indiv, I_indiv, R_indiv.
format_output_indiv_dengue <- function(model_output, household_states) {

  out_hh <- format_output_hh_dengue(model_output, household_states)

  out <- out_hh %>%
    mutate(
      S_num = prop_hh * x,
      E_num = prop_hh * e,
      I_num = prop_hh * y,
      R_num = prop_hh * z,
      den = prop_hh * hh_size
    ) %>%
    group_by(t, subpop) %>%
    summarise(
      S_num = sum(S_num), E_num = sum(E_num), I_num = sum(I_num), R_num = sum(R_num),
      den = sum(den),
      .groups = "drop"
    ) %>%
    mutate(
      S_indiv = S_num / den, E_indiv = E_num / den,
      I_indiv = I_num / den, R_indiv = R_num / den
    ) %>%
    select(t, subpop, S_indiv, E_indiv, I_indiv, R_indiv)

  return(out)
}
