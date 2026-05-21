################################################################################
# MODEL COMPARISON AND SELECTION
# Comprehensive Evaluation of All Inflation Forecasting Models
# 
# This script:
# 1. Loads results from all 6 models
# 2. Compares forecast performance across models
# 3. Performs statistical tests for model selection
# 4. Creates publication-quality comparison tables and charts
# 5. Provides recommendations for model choice
#
# Author: Nafiu B.A. (PhD)
# Date: May 2026
################################################################################

# Source utilities
if (!exists("need_pkg")) {
  source("00_utilities_and_setup.R")
}

message("\n", rep("=", 80))
message("COMPREHENSIVE MODEL COMPARISON AND SELECTION")
message(rep("=", 80), "\n")

# ==============================================================================
# SECTION 1: LOAD ALL MODEL RESULTS
# ==============================================================================

message("Step 1: Loading All Model Results...\n")

# Check which models have been run
model_files <- c(
  "results_01_FC_VAR_CV.rds",
  "results_02_TVP_VAR_CV.rds",
  "results_03_TVP_VAR_SV1.rds",
  "results_04_TVP_VAR_SV2.rds",
  "results_05_TVP_VAR_SVt.rds",
  "results_06_TVP_VAR_GARCH.rds"
)

model_names <- c(
  "FC-VAR-CV",
  "TVP-VAR-CV",
  "TVP-VAR-SV-1",
  "TVP-VAR-SV-2",
  "TVP-VAR-SVt",
  "TVP-VAR-GARCH"
)

# Load available results
results_list <- list()
available_models <- character()

for (i in seq_along(model_files)) {
  if (file.exists(model_files[i])) {
    results_list[[model_names[i]]] <- readRDS(model_files[i])
    available_models <- c(available_models, model_names[i])
    message(sprintf("✓ Loaded: %s", model_names[i]))
  } else {
    message(sprintf("⚠ Not found: %s", model_names[i]))
  }
}

n_models <- length(available_models)
message(sprintf("\nTotal models loaded: %d\n", n_models))

if (n_models == 0) {
  stop("No model results found. Please run individual model scripts first.")
}

# ==============================================================================
# SECTION 2: EXTRACT AND ORGANIZE METRICS
# ==============================================================================

message("\nStep 2: Extracting and Organizing Forecast Metrics...\n")

# Create comparison tables
# Point forecast metrics
point_metrics_table <- matrix(NA, n_models, 5)
rownames(point_metrics_table) <- available_models
colnames(point_metrics_table) <- c("MSFE", "RMSFE", "MAE", "BIAS", "MAPE")

# Density forecast metrics
density_metrics_table <- matrix(NA, n_models, 2)
rownames(density_metrics_table) <- available_models
colnames(density_metrics_table) <- c("LPS", "CRPS")

# Extract metrics
for (i in seq_along(available_models)) {
  model_name <- available_models[i]
  result <- results_list[[model_name]]
  
  # Point metrics
  if (model_name == "FC-VAR-CV") {
    # FC-VAR has both OLS and Bayesian
    point_metrics_table[i, ] <- result$metrics$bayes_point
    density_metrics_table[i, ] <- result$metrics$bayes_density
  } else {
    point_metrics_table[i, ] <- result$metrics$point
    density_metrics_table[i, ] <- result$metrics$density
  }
}

message("--- Point Forecast Metrics (Inflation) ---")
print(round(point_metrics_table, 4))

message("\n--- Density Forecast Metrics (Inflation) ---")
print(round(density_metrics_table, 4))
message("Note: Higher LPS is better, Lower CRPS is better\n")

# ==============================================================================
# SECTION 3: MODEL RANKING
# ==============================================================================

message("\nStep 3: Ranking Models by Performance...\n")

# Rank by RMSFE (lower is better)
rmsfe_rank <- rank(point_metrics_table[, "RMSFE"])

# Rank by LPS (higher is better)
lps_rank <- rank(-density_metrics_table[, "LPS"])

# Rank by CRPS (lower is better)
crps_rank <- rank(density_metrics_table[, "CRPS"])

# Combined rank (average)
combined_rank <- (rmsfe_rank + lps_rank + crps_rank) / 3

ranking_table <- data.frame(
  Model = available_models,
  RMSFE_Rank = rmsfe_rank,
  LPS_Rank = lps_rank,
  CRPS_Rank = crps_rank,
  Combined_Rank = combined_rank,
  stringsAsFactors = FALSE
)

ranking_table <- ranking_table[order(ranking_table$Combined_Rank), ]

message("--- Model Ranking (1 = Best) ---")
print(ranking_table)

best_model <- ranking_table$Model[1]
message(sprintf("\n✓ Best Overall Model: %s\n", best_model))

# ==============================================================================
# SECTION 4: STATISTICAL TESTS
# ==============================================================================

message("\nStep 4: Pairwise Model Comparison Tests...\n")

# Diebold-Mariano tests comparing all models to the best model
if (n_models > 1) {
  
  # Get actual values (from any model result)
  h <- results_list[[1]]$forecasts$horizon
  
  # For DM test, we need the actual forecasts
  # Extract point forecasts
  forecasts_matrix <- matrix(NA, h, n_models)
  colnames(forecasts_matrix) <- available_models
  
  for (i in seq_along(available_models)) {
    model_name <- available_models[i]
    result <- results_list[[model_name]]
    
    if (model_name == "FC-VAR-CV") {
      forecasts_matrix[, i] <- as.numeric(result$forecasts$bayes_point[, 1])
    } else {
      forecasts_matrix[, i] <- as.numeric(result$forecasts$point[, 1])
    }
  }
  
  # Need actual values - assume they're the same across all models
  # Extract from test set (we'll regenerate for consistency)
  Y_data <- generate_macro_data(n_obs = 120, n_vars = 3, 
                               include_breaks = TRUE, sv_type = "sv")
  set.seed(20260518)  # Same seed as training
  
  actual_inflation <- as.numeric(tail(Y_data[, 1], 12))
  
  # Perform DM tests
  dm_results <- list()
  
  message(sprintf("Comparing all models against best model: %s\n", best_model))
  
  best_idx <- which(available_models == best_model)
  best_forecast <- forecasts_matrix[, best_idx]
  
  for (i in seq_along(available_models)) {
    if (available_models[i] != best_model) {
      dm_test_result <- dm_test(
        actual = actual_inflation,
        forecast1 = best_forecast,
        forecast2 = forecasts_matrix[, i],
        loss_type = "MSE"
      )
      
      dm_results[[available_models[i]]] <- dm_test_result
      
      message(sprintf("%s vs %s:", best_model, available_models[i]))
      message(sprintf("  DM Statistic: %.3f", dm_test_result$statistic))
      message(sprintf("  P-value: %.4f", dm_test_result$p_value))
      message(sprintf("  %s\n", dm_test_result$interpretation))
    }
  }
}

# ==============================================================================
# SECTION 5: VISUALIZATION
# ==============================================================================

message("\nStep 5: Creating Comparison Visualizations...\n")

# -------------------------
# 5.1: RMSFE Comparison Bar Chart
# -------------------------

df_rmsfe <- data.frame(
  Model = factor(available_models, levels = available_models),
  RMSFE = point_metrics_table[, "RMSFE"]
)

p1 <- ggplot(df_rmsfe, aes(x = reorder(Model, RMSFE), y = RMSFE, fill = Model)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_text(aes(label = sprintf("%.3f", RMSFE)), vjust = -0.5, size = 3.5) +
  labs(
    title = "Point Forecast Comparison: RMSFE",
    subtitle = "Lower is better",
    x = "Model",
    y = "Root Mean Squared Forecast Error"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none"
  ) +
  scale_fill_brewer(palette = "Set3")

print(p1)

# -------------------------
# 5.2: Density Forecast Comparison
# -------------------------

df_density <- data.frame(
  Model = rep(available_models, 2),
  Metric = rep(c("LPS", "CRPS"), each = n_models),
  Value = c(density_metrics_table[, "LPS"], 
           density_metrics_table[, "CRPS"])
)

# Standardize for visualization (z-scores)
df_density$Value_std <- ave(df_density$Value, df_density$Metric, 
                            FUN = function(x) (x - mean(x)) / sd(x))

p2 <- ggplot(df_density, aes(x = Model, y = Value_std, fill = Metric)) +
  geom_bar(stat = "identity", position = "dodge", width = 0.7) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  labs(
    title = "Density Forecast Comparison",
    subtitle = "Standardized scores (higher is better for both metrics)",
    x = "Model",
    y = "Standardized Score",
    fill = "Metric"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom"
  ) +
  scale_fill_manual(values = c("LPS" = "steelblue", "CRPS" = "coral"),
                   labels = c("LPS (↑)", "CRPS (inverted, ↓)"))

# Invert CRPS for visualization
df_density$Value_std[df_density$Metric == "CRPS"] <- 
  -df_density$Value_std[df_density$Metric == "CRPS"]

p2 <- ggplot(df_density, aes(x = Model, y = Value_std, fill = Metric)) +
  geom_bar(stat = "identity", position = "dodge", width = 0.7) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  labs(
    title = "Density Forecast Comparison",
    subtitle = "Standardized scores (higher is better for both metrics after inversion)",
    x = "Model",
    y = "Standardized Score",
    fill = "Metric"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom"
  ) +
  scale_fill_manual(values = c("LPS" = "steelblue", "CRPS" = "coral"))

print(p2)

# -------------------------
# 5.3: Trade-off Plot (RMSFE vs CRPS)
# -------------------------

df_tradeoff <- data.frame(
  Model = available_models,
  RMSFE = point_metrics_table[, "RMSFE"],
  CRPS = density_metrics_table[, "CRPS"]
)

p3 <- ggplot(df_tradeoff, aes(x = RMSFE, y = CRPS, label = Model)) +
  geom_point(size = 4, aes(color = Model)) +
  geom_text(vjust = -0.8, hjust = 0.5, size = 3) +
  labs(
    title = "Model Performance Trade-off",
    subtitle = "Ideal models are in bottom-left corner",
    x = "RMSFE (Point Forecast Accuracy) →",
    y = "CRPS (Density Forecast Accuracy) →"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.position = "none"
  ) +
  scale_color_brewer(palette = "Set2")

print(p3)

# ==============================================================================
# SECTION 6: MODEL SELECTION RECOMMENDATIONS
# ==============================================================================

message("\n\nStep 6: Model Selection Recommendations...\n")

message(rep("-", 80))
message("RECOMMENDATIONS")
message(rep("-", 80), "\n")

# Best model by different criteria
best_rmsfe <- available_models[which.min(point_metrics_table[, "RMSFE"])]
best_lps <- available_models[which.max(density_metrics_table[, "LPS"])]
best_crps <- available_models[which.min(density_metrics_table[, "CRPS"])]

message("Best Model by Criterion:")
message(sprintf("  • Point Forecast (RMSFE): %s", best_rmsfe))
message(sprintf("  • Density Forecast (LPS): %s", best_lps))
message(sprintf("  • Density Forecast (CRPS): %s", best_crps))
message(sprintf("  • Overall (Combined Rank): %s\n", best_model))

# Contextual recommendations
message("Contextual Recommendations:")
message("\n1. For Central Bank Policy Communication:")
message("   → Use TVP-VAR-SV models for full uncertainty quantification")
message("   → Density forecasts crucial for risk assessment")
message(sprintf("   → Recommended: %s", best_lps))

message("\n2. For Forecast Accuracy Competitions:")
message("   → Focus on point forecast metrics")
message(sprintf("   → Recommended: %s", best_rmsfe))

message("\n3. For Crisis Periods (COVID-19, Supply Shocks):")
message("   → TVP-VAR-SVt provides robustness to outliers")
message("   → Fat tails handle extreme events better")
message("   → Recommended: TVP-VAR-SVt")

message("\n4. For Operational Simplicity:")
message("   → FC-VAR-CV is fastest and easiest to implement")
message("   → Good baseline for comparison")
message("   → Recommended: FC-VAR-CV (Benchmark)")

message("\n5. For Academic Research:")
message("   → Report results from multiple specifications")
message("   → Document model uncertainty")
message(sprintf("   → Recommended: Ensemble of top 3 models\n"))

# ==============================================================================
# SECTION 7: CREATE SUMMARY REPORT
# ==============================================================================

message("\nStep 7: Generating Summary Report...\n")

# Create comprehensive summary
summary_report <- list(
  title = "Inflation Forecasting Model Comparison",
  date = Sys.Date(),
  n_models = n_models,
  models_evaluated = available_models,
  
  # Performance tables
  point_metrics = point_metrics_table,
  density_metrics = density_metrics_table,
  rankings = ranking_table,
  
  # Best models
  best_overall = best_model,
  best_point = best_rmsfe,
  best_density_lps = best_lps,
  best_density_crps = best_crps,
  
  # Statistical tests
  dm_tests = dm_results,
  
  # Plots
  plots = list(
    rmsfe_comparison = p1,
    density_comparison = p2,
    tradeoff = p3
  ),
  
  # Recommendations
  recommendations = list(
    policy_communication = best_lps,
    forecast_competition = best_rmsfe,
    crisis_periods = "TVP-VAR-SVt",
    operational = "FC-VAR-CV",
    research = paste(ranking_table$Model[1:3], collapse = ", ")
  )
)

# Save comprehensive report
saveRDS(summary_report, "model_comparison_summary.rds")
message("✓ Comprehensive report saved to: model_comparison_summary.rds\n")

# ==============================================================================
# SECTION 8: EXPORT RESULTS TO CSV
# ==============================================================================

message("\nStep 8: Exporting Results to CSV...\n")

# Export metrics table
write.csv(point_metrics_table, "point_forecast_metrics.csv", row.names = TRUE)
write.csv(density_metrics_table, "density_forecast_metrics.csv", row.names = TRUE)
write.csv(ranking_table, "model_rankings.csv", row.names = FALSE)

message("✓ Metrics exported to CSV files:")
message("  • point_forecast_metrics.csv")
message("  • density_forecast_metrics.csv")
message("  • model_rankings.csv\n")

# ==============================================================================
# SECTION 9: FINAL SUMMARY
# ==============================================================================

message("\n", rep("=", 80))
message("MODEL COMPARISON COMPLETE")
message(rep("=", 80), "\n")

message("Key Findings:")
message(sprintf("  • Best Overall Model: %s", best_model))
message(sprintf("  • Best Point Forecast: %s (RMSFE: %.4f)", 
                best_rmsfe, min(point_metrics_table[, "RMSFE"])))
message(sprintf("  • Best Density Forecast: %s (CRPS: %.4f)",
                best_crps, min(density_metrics_table[, "CRPS"])))

message("\nModel Characteristics:")
for (i in seq_along(available_models)) {
  model <- available_models[i]
  if (grepl("FC-VAR", model)) {
    char <- "Constant parameters, fast estimation"
  } else if (grepl("TVP-VAR-SV-1", model)) {
    char <- "Time-varying parameters + random walk SV"
  } else if (grepl("TVP-VAR-SV-2", model)) {
    char <- "Time-varying parameters + AR(1) SV"
  } else if (grepl("TVP-VAR-SVt", model)) {
    char <- "Time-varying parameters + SV + fat tails"
  } else if (grepl("TVP-VAR-GARCH", model)) {
    char <- "Time-varying parameters + GARCH volatility"
  } else if (grepl("TVP-VAR-CV", model)) {
    char <- "Time-varying parameters, constant variance"
  }
  message(sprintf("  • %s: %s", model, char))
}

message("\n", rep("=", 80))
message("✓ ALL ANALYSES COMPLETE")
message("\nAll results saved and ready for presentation!")
message(rep("=", 80), "\n")
