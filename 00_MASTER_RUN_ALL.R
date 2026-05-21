################################################################################
# MASTER SCRIPT: INFLATION FORECASTING TRAINING
# Complete Workflow for All Six Models
# 
# This script runs the entire training sequence:
# 1. Setup and utilities
# 2. All six forecasting models
# 3. Comprehensive model comparison
# 4. Results compilation
#
# Usage:
#   source("00_MASTER_RUN_ALL.R")
#
# Or run individual sections as needed
#
# Author: Nafiu B.A. (PhD)
# Date: May 2026
################################################################################

# Clear workspace (optional - comment out if you want to preserve objects)
# rm(list = ls())
# gc()

message("\n")
message(rep("#", 80))
message("# INFLATION FORECASTING TRAINING: COMPREHENSIVE MODEL SUITE")
message("# Modern Time Series Econometrics for Central Bank Policy")
message(rep("#", 80))
message("\n")

# ==============================================================================
# CONFIGURATION
# ==============================================================================

# Set global options
options(scipen = 999)  # Avoid scientific notation
options(width = 100)   # Wider console output

# Execution flags - set to FALSE to skip specific models
RUN_SETUP <- TRUE
RUN_MODEL_1_FC_VAR_CV <- TRUE
RUN_MODEL_2_TVP_VAR_CV <- TRUE
RUN_MODEL_3_TVP_VAR_SV1 <- TRUE
RUN_MODEL_4_TVP_VAR_SV2 <- TRUE
RUN_MODEL_5_TVP_VAR_SVt <- TRUE
RUN_MODEL_6_TVP_VAR_GARCH <- TRUE
RUN_COMPARISON <- TRUE

# Timing
start_time_total <- Sys.time()

# ==============================================================================
# STEP 0: SETUP AND UTILITIES
# ==============================================================================

if (RUN_SETUP) {
  message("\n", rep("=", 80))
  message("STEP 0: LOADING UTILITIES AND PACKAGES")
  message(rep("=", 80), "\n")
  
  start_time <- Sys.time()
  source("00_utilities_and_setup.R")
  end_time <- Sys.time()
  
  message(sprintf("\n✓ Setup complete in %.1f seconds\n", 
                 as.numeric(difftime(end_time, start_time, units = "secs"))))
}

# ==============================================================================
# STEP 1: FC-VAR-CV (BENCHMARK)
# ==============================================================================

if (RUN_MODEL_1_FC_VAR_CV) {
  message("\n", rep("=", 80))
  message("STEP 1: RUNNING FC-VAR-CV (Fixed Coefficient VAR)")
  message(rep("=", 80), "\n")
  
  start_time <- Sys.time()
  source("01_FC_VAR_CV.R")
  end_time <- Sys.time()
  
  message(sprintf("\n✓ Model 1 complete in %.1f seconds\n",
                 as.numeric(difftime(end_time, start_time, units = "secs"))))
  
  # Clean up to free memory
  rm(list = setdiff(ls(), c("RUN_MODEL_2_TVP_VAR_CV", "RUN_MODEL_3_TVP_VAR_SV1", 
                            "RUN_MODEL_4_TVP_VAR_SV2", "RUN_MODEL_5_TVP_VAR_SVt",
                            "RUN_MODEL_6_TVP_VAR_GARCH", "RUN_COMPARISON",
                            "start_time_total")))
  gc()
}

# ==============================================================================
# STEP 2: TVP-VAR-CV
# ==============================================================================

if (RUN_MODEL_2_TVP_VAR_CV) {
  message("\n", rep("=", 80))
  message("STEP 2: RUNNING TVP-VAR-CV (Time-Varying Parameters)")
  message(rep("=", 80), "\n")
  
  start_time <- Sys.time()
  source("02_TVP_VAR_CV.R")
  end_time <- Sys.time()
  
  message(sprintf("\n✓ Model 2 complete in %.1f seconds\n",
                 as.numeric(difftime(end_time, start_time, units = "secs"))))
  
  rm(list = setdiff(ls(), c("RUN_MODEL_3_TVP_VAR_SV1", "RUN_MODEL_4_TVP_VAR_SV2",
                            "RUN_MODEL_5_TVP_VAR_SVt", "RUN_MODEL_6_TVP_VAR_GARCH",
                            "RUN_COMPARISON", "start_time_total")))
  gc()
}

# ==============================================================================
# STEP 3: TVP-VAR-SV-1
# ==============================================================================

if (RUN_MODEL_3_TVP_VAR_SV1) {
  message("\n", rep("=", 80))
  message("STEP 3: RUNNING TVP-VAR-SV-1 (Random Walk Stochastic Volatility)")
  message(rep("=", 80), "\n")
  
  start_time <- Sys.time()
  source("03_TVP_VAR_SV1.R")
  end_time <- Sys.time()
  
  message(sprintf("\n✓ Model 3 complete in %.1f seconds\n",
                 as.numeric(difftime(end_time, start_time, units = "secs"))))
  
  rm(list = setdiff(ls(), c("RUN_MODEL_4_TVP_VAR_SV2", "RUN_MODEL_5_TVP_VAR_SVt",
                            "RUN_MODEL_6_TVP_VAR_GARCH", "RUN_COMPARISON",
                            "start_time_total")))
  gc()
}

# ==============================================================================
# STEP 4: TVP-VAR-SV-2
# ==============================================================================

if (RUN_MODEL_4_TVP_VAR_SV2) {
  message("\n", rep("=", 80))
  message("STEP 4: RUNNING TVP-VAR-SV-2 (AR(1) Stochastic Volatility)")
  message(rep("=", 80), "\n")
  
  start_time <- Sys.time()
  source("04_TVP_VAR_SV2.R")
  end_time <- Sys.time()
  
  message(sprintf("\n✓ Model 4 complete in %.1f seconds\n",
                 as.numeric(difftime(end_time, start_time, units = "secs"))))
  
  rm(list = setdiff(ls(), c("RUN_MODEL_5_TVP_VAR_SVt", "RUN_MODEL_6_TVP_VAR_GARCH",
                            "RUN_COMPARISON", "start_time_total")))
  gc()
}

# ==============================================================================
# STEP 5: TVP-VAR-SVt
# ==============================================================================

if (RUN_MODEL_5_TVP_VAR_SVt) {
  message("\n", rep("=", 80))
  message("STEP 5: RUNNING TVP-VAR-SVt (Stochastic Volatility with Fat Tails)")
  message(rep("=", 80), "\n")
  
  start_time <- Sys.time()
  source("05_TVP_VAR_SVt.R")
  end_time <- Sys.time()
  
  message(sprintf("\n✓ Model 5 complete in %.1f seconds\n",
                 as.numeric(difftime(end_time, start_time, units = "secs"))))
  
  rm(list = setdiff(ls(), c("RUN_MODEL_6_TVP_VAR_GARCH", "RUN_COMPARISON",
                            "start_time_total")))
  gc()
}

# ==============================================================================
# STEP 6: TVP-VAR-GARCH
# ==============================================================================

if (RUN_MODEL_6_TVP_VAR_GARCH) {
  message("\n", rep("=", 80))
  message("STEP 6: RUNNING TVP-VAR-GARCH (GARCH Conditional Heteroskedasticity)")
  message(rep("=", 80), "\n")
  
  start_time <- Sys.time()
  source("06_TVP_VAR_GARCH.R")
  end_time <- Sys.time()
  
  message(sprintf("\n✓ Model 6 complete in %.1f seconds\n",
                 as.numeric(difftime(end_time, start_time, units = "secs"))))
  
  rm(list = setdiff(ls(), c("RUN_COMPARISON", "start_time_total")))
  gc()
}

# ==============================================================================
# STEP 7: MODEL COMPARISON
# ==============================================================================

if (RUN_COMPARISON) {
  message("\n", rep("=", 80))
  message("STEP 7: COMPREHENSIVE MODEL COMPARISON AND SELECTION")
  message(rep("=", 80), "\n")
  
  start_time <- Sys.time()
  source("07_model_comparison.R")
  end_time <- Sys.time()
  
  message(sprintf("\n✓ Model comparison complete in %.1f seconds\n",
                 as.numeric(difftime(end_time, start_time, units = "secs"))))
}

# ==============================================================================
# FINAL SUMMARY
# ==============================================================================

end_time_total <- Sys.time()
total_elapsed <- difftime(end_time_total, start_time_total, units = "mins")

message("\n")
message(rep("#", 80))
message("# TRAINING COMPLETE: ALL MODELS ESTIMATED AND COMPARED")
message(rep("#", 80))
message("\n")

message("Execution Summary:")
message(sprintf("  Total elapsed time: %.1f minutes", as.numeric(total_elapsed)))
message("\nGenerated Files:")
message("  • results_01_FC_VAR_CV.rds")
message("  • results_02_TVP_VAR_CV.rds")
message("  • results_03_TVP_VAR_SV1.rds")
message("  • results_04_TVP_VAR_SV2.rds")
message("  • results_05_TVP_VAR_SVt.rds")
message("  • results_06_TVP_VAR_GARCH.rds")
message("  • model_comparison_summary.rds")
message("  • point_forecast_metrics.csv")
message("  • density_forecast_metrics.csv")
message("  • model_rankings.csv")

message("\nNext Steps:")
message("  1. Review model_comparison_summary.rds for detailed results")
message("  2. Examine CSV files for metrics tables")
message("  3. Load individual model results for detailed analysis:")
message("     results <- readRDS('results_XX_MODEL_NAME.rds')")
message("  4. Extract specific components:")
message("     forecasts <- results$forecasts$point")
message("     plots <- results$plots$fan_chart")

message("\n")
message(rep("#", 80))
message("# Thank you for using this Inflation Forecasting Training Suite!")
message(rep("#", 80))
message("\n")

# Save session info for reproducibility
session_info <- sessionInfo()
saveRDS(session_info, "session_info.rds")
message("✓ Session information saved to: session_info.rds\n")
