# ==============================================================================
# run_analysis.R - Main entry point for full analysis
# ==============================================================================
# Usage: source('code/AgriResp_run_analysis.R')
#
# This script runs the complete analysis pipeline for the influenza-agriculture
# impact paper. It orchestrates all steps from data import through simulation.
#
# Pipeline:
#   1. Setup and data import
#   2. Summary statistics
#   3. Model calibration
#   4. Define sensitivity parameter sets
#   5. Run regional simulations for all parameter sets
#   6. Sensitivity analysis and comparison figures
#   7. County-level simulations (with and without HH adjustment)
#   8. Crop calendar productivity analysis
# ==============================================================================

cat("\n", rep("=", 60), "\n", sep = "")
cat("Influenza-Agriculture Impact Analysis Pipeline\n")
cat(rep("=", 60), "\n\n", sep = "")

# ==============================================================================
# 1. Setup
# ==============================================================================

cat("Step 1: Loading dependencies and configuration...\n")
source('code/AgriResp_setup.R')

# ==============================================================================
# 2. Summary Statistics
# ==============================================================================

cat("\nStep 2: Generating summary statistics...\n")
source('code/AgriResp_summarystats.R')

# ==============================================================================
# 3. Model Calibration
# ==============================================================================

cat("\nStep 3: Running model calibration...\n")
source('code/AgriResp_calibrate_model.R')

# ==============================================================================
# 4. Define Parameter Sets
# ==============================================================================

cat("\nStep 4: Defining sensitivity parameter sets...\n")
source('code/AgriResp_parameters.R')

# ==============================================================================
# 5. Run Regional Simulations
# ==============================================================================

cat("\nStep 5: Running regional simulations for all parameter sets...\n")
source('code/AgriResp_run_regional_batch.R')

# ==============================================================================
# 6. Sensitivity Analysis
# ==============================================================================

cat("\nStep 6: Running sensitivity analysis...\n")
source('code/AgriResp_sensitivity_analysis.R')

# ==============================================================================
# 7. Decomposition Analysis
# ==============================================================================

cat("\nStep 7: Running decomposition analysis...\n")
source('code/AgriResp_decomposition_analysis.R')

# ==============================================================================
# 8. County-Level Simulations
# ==============================================================================
# Runs county-level simulations with baseline parameters, using three different
# approaches to derive county-level agricultural worker household distributions:
#
# - "none":           Use regional NAWS data directly (no county variation)
# - "multiplicative": Multiply NAWS by (county_ACS / regional_ACS_mean)
# - "additive":       Add (county_ACS - regional_ACS_mean) to NAWS

cat("\nStep 8: Running county-level simulations...\n")

# Use baseline parameters (from get_baseline_pars() in parameters.R)
pars <- baseline_pars

# Run with no adjustment (use regional NAWS directly)
cat("  [1/3] Running with adjust_hhvars = 'none'...\n")
pars$adjust_hhvars <- "none"
paths$county_output <- "output/county_sim_none.csv"
source('code/AgriResp_simulate.R')

# Run with multiplicative adjustment
cat("  [2/3] Running with adjust_hhvars = 'multiplicative'...\n")
pars$adjust_hhvars <- "multiplicative"
paths$county_output <- "output/county_sim_multiplicative.csv"
source('code/AgriResp_simulate.R')

# Run with additive adjustment
cat("  [3/3] Running with adjust_hhvars = 'additive'...\n")
pars$adjust_hhvars <- "additive"
paths$county_output <- "output/county_sim_additive.csv"
source('code/AgriResp_simulate.R')

cat("  County-level simulations complete.\n")

# ==============================================================================
# 9. Crop Calendar Analysis
# ==============================================================================

cat("\nStep 9: Running crop calendar productivity analysis...\n")
source('code/AgriResp_crop_calendars.R')

# ==============================================================================
# 10. Supplementary Tables and Summary Reporting
# ==============================================================================
# Regenerate the formatted SI tables from the sensitivity and crop-impact CSVs,
# and report the effective reproduction number (R_eff) under baseline
# vaccination for each R0 scenario.

cat("\nStep 10: Regenerating supplementary tables...\n")
source('code/AgriResp_generate_si_tables.R')

cat("\nStep 10b: Computing effective reproduction number (R_eff)...\n")
source('code/AgriResp_compute_reff.R')

# ==============================================================================
# 11. Main Publication Figures
# ==============================================================================

cat("\nStep 11: Generating main publication figures...\n")
source('code/AgriResp_plot_main_figures.R')

# ==============================================================================
# Summary
# ==============================================================================

cat("\n", rep("=", 60), "\n", sep = "")
cat("Analysis Pipeline Complete\n")
cat(rep("=", 60), "\n\n", sep = "")

cat("Output files saved to:\n")
cat("  - Regional simulations:", paths$output_dir, "\n")
cat("  - Figures:", paths$figures_dir, "\n")
cat("\nSensitivity summary files:\n")
cat("  - output/sensitivity_summary.csv\n")
cat("  - output/sensitivity_differential.csv\n")
cat("\nCounty-level simulation files:\n")
cat("  - output/county_sim_none.csv (no adjustment)\n")
cat("  - output/county_sim_multiplicative.csv (multiplicative adjustment)\n")
cat("  - output/county_sim_additive.csv (additive adjustment)\n")
