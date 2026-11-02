---

editor_options: 
  markdown: 
    wrap: 72
---

# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

This is an epidemiological modeling project in R that assesses the impact of an influenza pandemic on agricultural workers and food production in the United States. It combines household-structured compartmental disease models with spatial and demographic data to simulate disease spread and agricultural impact.

## Running the Analysis

**Prerequisites:** - R 4.5.0 with renv for dependency management - Census API key set in `~/.Renviron` as `CENSUS_API_KEY`

**First-time setup:**

``` r
renv::restore()                  # Install dependencies
source('code/AgriResp_setup_check.R')     # Validate environment
check_setup()                    # Will report any missing components
```

**Run full analysis from R (working directory must be project root):**

``` r
source('code/AgriResp_run_analysis.R')
```

This orchestrates: `AgriResp_setup.R` → `AgriResp_summarystats.R` → `AgriResp_calibrate_model.R` → `AgriResp_parameters.R` → `AgriResp_simulate_regional.R` (×12 parameter sets) → `AgriResp_sensitivity_analysis.R` → `AgriResp_crop_calendars.R`

**Run individual components:**

``` r
source('code/AgriResp_setup.R')           # Load all dependencies and config (do this first)
source('code/AgriResp_calibrate_model.R') # National-level calibration only
source('code/AgriResp_simulate.R')        # County-level simulation (default params)
source('code/AgriResp_simulate_regional.R') # Regional simulation (requires pars object)
source('code/AgriResp_sensitivity_analysis.R') # Compare results across sensitivity dimensions
```

## Architecture

### Configuration (`code/AgriResp_config.R`)

Central configuration file containing all paths, parameters, and settings: - `paths` - File paths for input data and output directories - `data_settings` - ACS/Census year settings, NAWS date range - `default_pars` - Baseline epidemiological parameters (gamma, sar_uncrowded, sar_crowded, r0, eps) - `sim_settings` - Simulation options (time steps, parallelization) - `region_map` - NAWS region name/abbreviation mapping

### Setup Files

- **`AgriResp_setup.R`** - Consolidated dependency loader; source this once at session start
- **`AgriResp_setup_check.R`** - Environment validation; run `check_setup()` to verify prerequisites
- **`AgriResp_utils.R`** - Helper functions with roxygen documentation

### Disease Models (`code/AgriResp_epimodels.R`)

Uses the `odin` package to define four progressively complex compartmental models: - `basic_model` - Simple SIR - `household_model` - Household-stratified SIR - `household_model_twopop` - Two populations (community + agricultural workers) - `household_model_twopop_crowding` - Adds household crowding effects (primary model used)

The models implement House & Keeling (2009) household-structured transmission with states compartmentalized by (susceptible, infected, recovered, household size, crowding status).

### Data Pipeline

- **`AgriResp_import_acs.R`** - Downloads county-level ACS data via tidycensus API (household size, crowding)
- **`AgriResp_import_naws.R`** - Processes National Agricultural Workers Survey (SAS file at `data/naws_all.sas7bdat`)
- **`AgriResp_calibrate_model.R`** - Calibrates beta directly for each target R0; outputs `calibrated_betas` named vector
- **`AgriResp_simulate.R`** / **`AgriResp_simulate_regional.R`** - Runs epidemic simulations across counties/regions

### Parameter Sets (`code/AgriResp_parameters.R`)

Defines 14 parameter configurations for one-at-a-time sensitivity analysis across four dimensions:

**Sensitivity Dimensions (baseline values in bold):** 1. **R0 values:** 1.5, 2.0 **(baseline)**, 3.0 2. **Assortativity (η):** 0, 1/4, 1/3, 1/2, 2/3 **(baseline)**, 3/4 3. **SAR in crowded households:** 20%, 30%, 40% **(baseline)**, 50%, 60% 4. **Crowding fold difference:** 1, 2 **(baseline)**, 3 5. **Gamma (recovery rate):** 1/3 (\~3-day infectious period), 1/5 **(baseline, \~5-day)**, 1/10 (\~10-day) 6. **Seed target:** C only, both **(baseline)**, A only — which subpopulation(s) receive initial infections

**Key Parameters:**

*Primary SAR parameters (defined in AgriResp_config.R):* - `sar_uncrowded` - Baseline secondary attack rate for uncrowded households (20%) - `sar_crowded` - Secondary attack rate for crowded households (40%)

*Derived transmission parameters (computed in AgriResp_parameters.R using helpers from AgriResp_utils.R):* - `tau` - Within-household transmission rate, derived from `sar_uncrowded` using: `tau = SAR * gamma / (1 - SAR)` - `tau_boost` - Additional transmission rate for crowded households, computed as the difference between tau_crowded and tau - `beta` - Between-household transmission rate, calibrated directly by `AgriResp_calibrate_model.R` and passed to `AgriResp_parameters.R` via `calibrated_betas` (a named vector mapping R0 → beta)

*Other epidemiological parameters:* - `gamma` - Recovery rate (1/5 = 5-day infectious period) - `eps` - Assortativity between populations - `crowding_fold_diff` - How much more likely large households are to be crowded

**Parameter Set Naming Convention:** - `r0_1.2`, `r0_1.5`, etc. - R0 sensitivity runs - `eps_0`, `eps_0.5`, etc. - Assortativity sensitivity runs - `sar_0.3`, `sar_0.5`, etc. - Crowded household SAR sensitivity runs - `fold_1`, `fold_3` - Crowding fold difference sensitivity runs - `gamma_0.3333`, `gamma_0.1` - Infectious period sensitivity runs - `seed_1`, `seed_3` - Seed target sensitivity runs (1=C only, 3=A only; baseline=2=both)

### Sensitivity Analysis (`code/AgriResp_sensitivity_analysis.R`)

Loads all regional simulation outputs and generates comparative summaries: - Calculates summary statistics (peak prevalence, attack rates, timing) - Computes differential metrics (agricultural workers vs community) - Creates comparison figures across sensitivity dimensions

### Output Files

- `output/county_sim.csv` - County-level daily trajectories (\~46 MB)
- `output/regional_sim_{parset_name}.csv` - Regional sensitivity runs (e.g., `regional_sim_r0_1.2.csv`)
- `output/sensitivity_summary.csv` - Summary statistics for all parameter sets
- `output/sensitivity_differential.csv` - Differential metrics (A vs C) for all parameter sets
- `figures/sensitivity_*.pdf` - Comparison visualizations

## Key Conventions

- All scripts assume working directory is project root
- Source `AgriResp_setup.R` at session start to load all dependencies and configuration
- All configurable values (paths, parameters, years) are in `AgriResp_config.R`
- Simulations use `future.apply::future_lapply()` for parallelization
- Regional mapping defined in `AgriResp_config.R` (`region_map` tibble)
- Maximum household size capped at 7; baseline crowding fold-difference = 2
- Output files include parameter metadata (`parset`, `parset_name`, `sens_type`, `sens_value`)
- Archived/deprecated code is in `code/_archived/` (not used in current analysis)
