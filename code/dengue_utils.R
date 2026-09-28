# code/dengue_utils.R
# Dengue-specific helper functions: household state-table generation and
# odin output formatting for the household-structured SEIR (human) / SEI
# (mosquito) model in code/epimodels.R.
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
