# code/epimodels.R
# Household-structured dengue transmission model: human SEIR / mosquito SEI
#
# This file defines the dengue compartmental disease model using the odin
# package for ODE specification. It extends Zhang et al., 2020, eqn 2.1
# (https://doi.org/10.1016/j.idm.2019.12.004) — a human SEIR / mosquito SEI
# vector-borne model — to two human subpopulations (community and
# agricultural workers) sharing one mosquito population, with household-level
# exposure heterogeneity.
#
# Note: This file expects code/utils.R to be loaded for
# generate_household_state_table_dengue() / format_output_*_dengue().
#
# This is new, dengue-specific model code. It follows the coding conventions
# of epimodels.R in https://github.com/skissler/AgriResp (odin household-state-
# array bookkeeping, roxygen documentation style) but NOT its equations or parameters —
# AgriResp's model is directly-transmitted (respiratory) and household
# structure there represents actual within-household contact. Dengue is
# vector-borne; see "Household/Crowding Effect" below for how household
# structure is used instead.

library(tidyverse)
library(odin)
source('code/utils.R')

# ==============================================================================
# HOUSEHOLD-STRUCTURED TWO-POPULATION SEIR/SEI MODEL
# ==============================================================================
#
#' Household-Structured Dengue Model: Human SEIR / Mosquito SEI
#'
#' The dengue transmission model used in this project. Two human
#' subpopulations — community (c) and agricultural workers (a) — each with
#' household-indexed SEIR compartments, share a single mosquito SEI
#' population. Transmission is vector-mediated only: there is no
#' human-to-human (within- or between-household) transmission term, since
#' dengue does not spread that way.
#'
#' @section Model Structure:
#' Each human subpopulation's households are characterized by their
#' composition (x, e, y, z), where:
#' - x = number of susceptible members
#' - e = number of exposed (infected, not yet infectious) members
#' - y = number of infectious members
#' - z = number of recovered members
#' - household size hh_size = x + e + y + z
#'
#' These composition columns are shared/generic (not population-tagged) —
#' the same state space is used for both c and a households, exactly as in
#' AgriResp's household model. Population identity enters only via the
#' state-distribution arrays Hc[]/Ha[] (number of c/a households currently in
#' each composition state) and derived aggregates (Nc, Na, Ic, Ia, etc).
#'
#' The mosquito population (Sv, Ev, Iv) is NOT household-indexed — it is a
#' single shared pool feeding on both subpopulations.
#'
#' @section Mathematical Formulation:
#' Aggregate quantities are obtained by summing over household states:
#' \deqn{I_c = \sum y \cdot H_c(x,e,y,z), \quad N_c = \sum hh\_size \cdot H_c(x,e,y,z)}
#' (analogously for a). \eqn{N_v = S_v + E_v + I_v}.
#'
#' For each household composition state, the dynamics are:
#' \deqn{dH_c(x,e,y,z)/dt = Incubation + Recovery + Vector-mediated infection}
#' Where:
#' - Incubation (e -> y): alpha_h * [(e+1)*H_c(x,e+1,y-1,z) - e*H_c(x,e,y,z)]
#' - Recovery (y -> z): gamma * [(y+1)*H_c(x,e,y+1,z-1) - y*H_c(x,e,y,z)]
#' - Vector-mediated infection (x -> e):
#'   exposure_mult(x,e,y,z) * lambda_c * [(x+1)*H_c(x+1,e-1,y,z) - x*H_c(x,e,y,z)]
#'
#' Note there is no x*y product term (no within-household transmission) —
#' the key structural difference from AgriResp's directly-transmitted model.
#' Mosquito equations are not household-indexed:
#' \deqn{dS_v/dt = b_v N_v - \lambda_v S_v - \mu_v S_v}
#' \deqn{dE_v/dt = \lambda_v S_v - \alpha_v E_v - \mu_v E_v}
#' \deqn{dI_v/dt = \alpha_v E_v - \mu_v I_v}
#'
#' @section Vector Coupling:
#' Each mosquito bites at a fixed rate bite_rate (bites/mosquito/unit time) regardless
#' of its own infection status. Each human's share of bites is proportional to
#' sigma_j * exposure_mult (j = c, a), where sigma_c/sigma_a are relative
#' biting-exposure weights (e.g. sigma_a > sigma_c reflecting agricultural
#' workers' greater outdoor exposure) and exposure_mult is the household
#' crowding weight (see "Household/Crowding Effect" below). This
#' is the vector-borne analogue of AgriResp's eps assortative-mixing matrix,
#' but simpler: since there is only one shared mosquito pool (not two
#' interacting populations of the same type), no assortativity parameter is
#' needed — just a per-group exposure weight.
#'
#' Writing m = exposure_mult, n = hh_size and summing over household states:
#' \deqn{N_{eff} = \sum m n (\sigma_c H_c + \sigma_a H_a)}
#' \deqn{\lambda_c = \beta_{vh} bite_rate \sigma_c I_v / N_{eff}}
#' \deqn{\lambda_a = \beta_{vh} bite_rate \sigma_a I_v / N_{eff}}
#' \deqn{\lambda_v = \beta_{hv} bite_rate \sum m y (\sigma_c H_c + \sigma_a H_a) / N_{eff}}
#'
#' lambda_c and lambda_a are the forces of infection on a susceptible in an
#' uncrowded household; in a crowded household they are multiplied by m.
#'
#' Conservation identity: sum(m*n*(lambda_c*H_c + lambda_a*H_a)) =
#' beta_vh*bite_rate*Iv exactly, so infectious bites received by humans equal
#' infectious bites delivered by mosquitoes. With crowding_boost = 0 and
#' Na = 0, lambda_c reduces exactly to Zhang's original single-population term
#' beta_vh*bite_rate*Iv/Nc.
#'
#' @section Household/Crowding Effect:
#' An index-household cohort study (Masdin et al., 2026)
#' found that only ~29% of concurrently-infected household pairs in
#' their cohort were genomically consistent with a shared-mosquito
#' transmission event — most household clustering of dengue cases was NOT
#' explained by a private within-household transmission process, and
#' effective control required radii far larger than a household or even a
#' typical mosquito flight range. This rules out giving each household its
#' own mosquito sub-population. Instead, household size/crowding is modelled
#' as an EXPOSURE MULTIPLIER on how often that household's members are bitten
#' by the shared mosquito population:
#' \deqn{exposure\_mult(x,e,y,z) = 1 + crowding\_boost \cdot crowded(x,e,y,z)}
#' It applies to both susceptibles (infection of humans) and infectious members
#' (infection of mosquitoes). It redistributes bites towards crowded
#' households; it does not increase the total number of bites.
#' This mirrors AgriResp's tau_boost concept, but relocated onto the correct
#' (vector-mediated) transmission pathway — there is still no direct
#' household-to-household or within-household person-to-person term.
#' crowding_boost is not yet parameterized/calibrated; with
#' crowding_boost = 0, this model's aggregate dynamics reduce exactly to a
#' flat (non-household) two-population SEIR/SEI model.
#'
#' @section Deviations from Zhang et al., 2020, eqn 2.1:
#' - The Wolbachia-release compartment W and all Wolbachia-specific terms
#'   (s_h, p, s_f, D, u(t)) are dropped entirely — not relevant here. Vector
#'   recruitment simplifies from b(N_v)*(1-s_h*p)*(S_v+E_v+I_v) to
#'   b_v*(S_v+E_v+I_v) (see next point).
#' - b(N_v) is taken as a constant per-capita rate b_v (not density-dependent):
#'   the mosquito population grows/shrinks/stays flat depending on b_v vs mu_v.
#' - No human demography (no mu_h term): human compartments only exchange
#'   internally (S->E->I->R). Not important on the simulation timescale of
#'   interest, and household bookkeeping cannot naturally accommodate
#'   demographic turnover between household-size classes (matches AgriResp's
#'   own household model, which also has no demography). Mosquito demography
#'   (mu_v, b_v) IS retained, since mosquito lifespan (~1-2 weeks) is short
#'   relative to the outbreak timescale.
#' - An explicit human recovered compartment (R, via z) is tracked, even
#'   though Zhang's eqn 2.1 doesn't show a dR_h/dt equation.
#' - Extended to two human subpopulations (c, a) sharing one mosquito pool,
#'   per AgriResp's community/agricultural-worker structure.
#'
#' @section Naming:
#' Progression rates use `alpha_h`/`alpha_v` rather than kappa or epsilon.
#' AgriResp already uses `eps` for its assortativity/mixing parameter (a
#' distinct concept from an incubation/progression rate) — reusing
#' epsilon/kappa here for a different meaning risked confusion between the
#' two model files in this repo, so `alpha` was chosen instead. Household
#' composition columns (x, e, y, z) extend AgriResp's own x/y/z (S/I/R)
#' letters, avoiding `i` (odin's implicit vectorized-array index).
#'
#' @section Parameters:
#' \describe{
#'   \item{alpha_h}{Human incubation rate (E->I) = 1 / intrinsic incubation period}
#'   \item{gamma}{Human recovery rate = 1 / infectious period}
#'   \item{mu_v}{Mosquito death rate = 1 / mosquito lifespan}
#'   \item{alpha_v}{Mosquito incubation rate = 1 / extrinsic incubation period (EIP)}
#'   \item{b_v}{Mosquito per-capita recruitment rate}
#'   \item{beta_vh}{Transmission probability per infectious bite, mosquito -> human}
#'   \item{beta_hv}{Transmission probability per infectious bite, human -> mosquito}
#'   \item{bite_rate}{Mosquito biting rate (bites per mosquito per unit time)}
#'   \item{sigma_c, sigma_a}{Relative biting-exposure weights for community / agricultural workers}
#'   \item{n_states}{Number of household composition states}
#'   \item{x[], e[], y[], z[]}{Household composition vectors (shared across c, a)}
#'   \item{hh_size[]}{Household sizes}
#'   \item{crowded[]}{Crowding indicator (0 or 1) for each state}
#'   \item{inf_index[]}{Source state index for x->e (infection) inflow}
#'   \item{prog_index[]}{Source state index for e->y (progression) inflow}
#'   \item{rec_index[]}{Source state index for y->z (recovery) inflow}
#'   \item{init_c[], init_a[]}{Initial household-state distributions for c, a}
#'   \item{crowding_boost}{Additional exposure multiplier for crowded households (0 = no effect)}
#'   \item{Sv0, Ev0, Iv0}{Initial mosquito compartment sizes}
#' }
#'
#' @section Typical Usage:
#' ```r
#' # Generate household state table
#' states <- generate_household_state_table_dengue(n_max = 7, crowding = TRUE)
#'
#' # Household data and population sizes for one county (needs acs_data from
#' # code/import_acs.R and naws_data from code/import_naws.R)
#' county <- get_county_households("06019", acs_data, naws_data)
#'
#' # Household counts per state, all members susceptible
#' init_c <- make_initial_households_dengue(county$hh_c, states, county$n_c,
#'                                          fold_diff = 2)
#' init_a <- make_initial_households_dengue(county$hh_a, states, county$n_a,
#'                                          fold_diff = 2)
#'
#' mod <- dengue_model_twopop$new(
#'   n_states = nrow(states),
#'   x = states$x, e = states$e, y = states$y, z = states$z,
#'   hh_size = states$hh_size, crowded = states$crowded,
#'   inf_index = states$inf_index, prog_index = states$prog_index,
#'   rec_index = states$rec_index,
#'   init_c = init_c, init_a = init_a,
#'   alpha_h = 1/5.5, gamma = 1/5,
#'   mu_v = 1/14, alpha_v = 1/10, b_v = 1/14,
#'   beta_vh = 0.3, beta_hv = 0.3, bite_rate = 0.3,
#'   sigma_c = 1, sigma_a = 2,
#'   crowding_boost = 0,
#'   Sv0 = 100000, Ev0 = 0, Iv0 = 10
#' )
#'
#' times <- seq(0, 365, by = 1)
#' # NOTE: use as.data.frame() (not data.frame() directly on the matrix) to
#' # avoid check.names mangling "Hc[1]" -> "Hc.1." in the column names.
#' out <- as_tibble(as.data.frame(mod$run(times)))
#'
#' epidf_hh <- format_output_hh_dengue(out, states)
#' epidf_indiv <- format_output_indiv_dengue(out, states)
#' ```
#'
#' @references
#' Zhang et al., 2020. https://doi.org/10.1016/j.idm.2019.12.004
#'
#' Masdin et al., 2026.
#'
dengue_model_twopop <- odin::odin({

  # ============================================================================
  # Parameters
  # ============================================================================

  # Structural parameters (from household state table)
  n_states <- user()
  x[] <- user()
  e[] <- user()
  y[] <- user()
  z[] <- user()
  hh_size[] <- user()
  crowded[] <- user()
  inf_index[] <- user()
  prog_index[] <- user()
  rec_index[] <- user()
  init_c[] <- user()
  init_a[] <- user()

  # Human disease progression (no demography)
  alpha_h <- user()     # Incubation rate (E -> I)
  gamma <- user()       # Recovery rate (I -> R)

  # Mosquito demography and disease progression
  mu_v <- user()        # Death rate
  alpha_v <- user()     # Incubation rate (1 / EIP)
  b_v <- user()         # Per-capita recruitment rate

  # Transmission
  beta_vh <- user()     # Transmission probability per bite, mosquito -> human
  beta_hv <- user()     # Transmission probability per bite, human -> mosquito
  bite_rate <- user()           # Mosquito biting rate

  # Differential exposure / bite allocation
  sigma_c <- user()     # Relative biting exposure weight, community
  sigma_a <- user()     # Relative biting exposure weight, agricultural workers

  # Household crowding effect
  crowding_boost <- user()

  # Mosquito initial conditions
  Sv0 <- user()
  Ev0 <- user()
  Iv0 <- user()

  # ============================================================================
  # Dimension declarations
  # ============================================================================

  dim(x) <- n_states
  dim(e) <- n_states
  dim(y) <- n_states
  dim(z) <- n_states
  dim(hh_size) <- n_states
  dim(crowded) <- n_states
  dim(inf_index) <- n_states
  dim(prog_index) <- n_states
  dim(rec_index) <- n_states
  dim(init_c) <- n_states
  dim(init_a) <- n_states

  dim(Hc) <- n_states
  dim(Ha) <- n_states
  dim(exposure_mult) <- n_states

  # ============================================================================
  # Initial conditions
  # ============================================================================

  initial(Hc[]) <- init_c[i]
  initial(Ha[]) <- init_a[i]
  initial(Sv) <- Sv0
  initial(Ev) <- Ev0
  initial(Iv) <- Iv0

  # ============================================================================
  # Household exposure multiplier (crowding effect)
  # ============================================================================

  exposure_mult[] <- 1 + crowding_boost * crowded[i]

  # ============================================================================
  # Derived quantities: aggregate counts per subpopulation
  # ============================================================================

  dim(Ic_num) <- n_states
  dim(Nc_num) <- n_states
  dim(Ia_num) <- n_states
  dim(Na_num) <- n_states

  Ic_num[] <- Hc[i] * y[i]
  Nc_num[] <- Hc[i] * hh_size[i]
  Ia_num[] <- Ha[i] * y[i]
  Na_num[] <- Ha[i] * hh_size[i]

  Ic <- sum(Ic_num)
  Nc <- sum(Nc_num)
  Ia <- sum(Ia_num)
  Na <- sum(Na_num)

  Nv <- Sv + Ev + Iv

  # ============================================================================
  # Force of infection (shared mosquito pool, differential bite allocation)
  # ============================================================================

  # Crowding makes a person more (or less) likely to be bitten, so the same
  # exposure_mult weight must apply to both directions of transmission: the
  # bite denominator (N_eff) and the human -> mosquito numerator (lambda_v).
  dim(Ic_exp) <- n_states
  dim(Nc_exp) <- n_states
  dim(Ia_exp) <- n_states
  dim(Na_exp) <- n_states

  Ic_exp[] <- exposure_mult[i] * Ic_num[i]
  Nc_exp[] <- exposure_mult[i] * Nc_num[i]
  Ia_exp[] <- exposure_mult[i] * Ia_num[i]
  Na_exp[] <- exposure_mult[i] * Na_num[i]

  N_eff <- sigma_c * sum(Nc_exp) + sigma_a * sum(Na_exp)

  # lambda_c / lambda_a apply to an uncrowded household; exposure_mult scales
  # them up for crowded households in the equations below
  lambda_c <- beta_vh * bite_rate * sigma_c * Iv / N_eff
  lambda_a <- beta_vh * bite_rate * sigma_a * Iv / N_eff
  lambda_v <- beta_hv * bite_rate *
    (sigma_c * sum(Ic_exp) + sigma_a * sum(Ia_exp)) / N_eff

  # ============================================================================
  # Differential equations: Community households
  # ============================================================================
  # Three transition types:
  #   1. Incubation: exposed -> infectious (rate alpha_h per exposed)
  #   2. Recovery: infectious -> recovered (rate gamma per infectious)
  #   3. Vector-mediated infection: susceptible -> exposed, driven by the
  #      shared force of infection lambda_c, boosted by household crowding.
  #      There is no within-household (x*y) transmission term.

  deriv(Hc[]) <-
    alpha_h * (
      -e[i] * Hc[i] +
      if (prog_index[i] > 0) (e[i] + 1) * Hc[prog_index[i]] else 0
    ) +
    gamma * (
      -y[i] * Hc[i] +
      if (rec_index[i] > 0) (y[i] + 1) * Hc[rec_index[i]] else 0
    ) +
    exposure_mult[i] * lambda_c * (
      -x[i] * Hc[i] +
      if (inf_index[i] > 0) (x[i] + 1) * Hc[inf_index[i]] else 0
    )

  # ============================================================================
  # Differential equations: Agricultural worker households
  # ============================================================================

  deriv(Ha[]) <-
    alpha_h * (
      -e[i] * Ha[i] +
      if (prog_index[i] > 0) (e[i] + 1) * Ha[prog_index[i]] else 0
    ) +
    gamma * (
      -y[i] * Ha[i] +
      if (rec_index[i] > 0) (y[i] + 1) * Ha[rec_index[i]] else 0
    ) +
    exposure_mult[i] * lambda_a * (
      -x[i] * Ha[i] +
      if (inf_index[i] > 0) (x[i] + 1) * Ha[inf_index[i]] else 0
    )

  # ============================================================================
  # Differential equations: Mosquitoes (shared pool, not household-indexed)
  # ============================================================================

  deriv(Sv) <- b_v * Nv - lambda_v * Sv - mu_v * Sv
  deriv(Ev) <- lambda_v * Sv - alpha_v * Ev - mu_v * Ev
  deriv(Iv) <- alpha_v * Ev - mu_v * Iv

  # ============================================================================
  # Diagnostic outputs
  # ============================================================================

  output(Nc) <- Nc
  output(Na) <- Na
  output(Nv) <- Nv
  output(Ic) <- Ic
  output(Ia) <- Ia
  output(prev_c) <- Ic / Nc
  output(prev_a) <- Ia / Na
  output(prev_v) <- Iv / Nv

})
