################################################################################
# MODEL 1: FIXED COEFFICIENT VAR WITH CONSTANT VARIANCE (FC-VAR-CV)
# Standard Sims's Vector Autoregression with Homoskedastic Errors
# 
# This is the benchmark model - Classical VAR with:
# - Constant parameters (no time variation)
# - Homoskedastic errors (constant variance)
# - OLS or Bayesian estimation with Minnesota prior
#
# Reference: Sims (1980), "Macroeconomics and Reality", Econometrica
################################################################################

# Source utilities (run this first if not already loaded)
if (!exists("need_pkg")) {
  source("00_utilities_and_setup.R")
}

message("\n", rep("=", 80))
message("MODEL 1: FC-VAR-CV - Fixed Coefficient VAR with Constant Variance")
message(rep("=", 80), "\n")

# ==============================================================================
# SECTION 1: DATA PREPARATION
# ==============================================================================

message("Step 1: Generating and Preparing Data...\n")

# Generate synthetic macroeconomic data
# For training purposes - replace with actual data in practice
Y_data <- generate_macro_data(
  n_obs = 120,              # 30 years quarterly data
  n_vars = 3,               # Inflation, Output Gap, Interest Rate
  include_breaks = FALSE,   # No structural breaks for FC-VAR
  sv_type = "constant"      # Constant volatility
)

# Display data summary
message("Data Summary:")
print(summary(Y_data))

# Create train-test split (hold out last 12 quarters for evaluation)
split <- create_train_test(Y_data, test_size = 12)
Y_train <- split$train
Y_test <- split$test

message(sprintf("\nTraining sample: %d observations", nrow(Y_train)))
message(sprintf("Testing sample: %d observations", nrow(Y_test)))

# ==============================================================================
# SECTION 2: MODEL SPECIFICATION AND ESTIMATION
# ==============================================================================

message("\n\nStep 2: Estimating FC-VAR-CV Model...\n")

# -------------------------
# 2.1: Lag Order Selection
# -------------------------

message("2.1 Selecting optimal lag order using information criteria...")

# Convert to regular matrix for vars package
Y_train_mat <- as.matrix(Y_train)

# Test different lag orders (1 to 8 quarters)
max_lags <- 8
lag_selection <- vars::VARselect(Y_train_mat, lag.max = max_lags, type = "const")

message("\nLag Selection Results:")
print(lag_selection$selection)

# Use AIC-selected lag order (common choice)
p <- lag_selection$selection["AIC(n)"]
message(sprintf("\n✓ Selected lag order: p = %d", p))

# -------------------------
# 2.2: OLS Estimation
# -------------------------

message("\n2.2 Estimating VAR using Ordinary Least Squares...")

# Estimate VAR model using vars package
var_ols <- vars::VAR(Y_train_mat, p = p, type = "const")

# Extract key components
coef_ols <- coef(var_ols)                    # Coefficient estimates
resid_ols <- residuals(var_ols)              # Residuals
sigma_ols <- summary(var_ols)$covres         # Error covariance matrix

message("✓ OLS estimation complete")
message(sprintf("  Degrees of freedom: %d", var_ols$obs - var_ols$K * var_ols$p - 1))

# Display coefficient estimates for inflation equation
message("\n--- Inflation Equation Coefficients ---")
print(round(coef_ols$Inflation, 4))

# -------------------------
# 2.3: Bayesian Estimation with Minnesota Prior
# -------------------------

message("\n\n2.3 Estimating VAR using Bayesian methods (Minnesota Prior)...")

# Minnesota prior hyperparameters
# λ1: Overall tightness (smaller = tighter prior, more shrinkage)
# λ2: Cross-variable shrinkage (lag decay)
# λ3: Exogenous variable shrinkage
lambda1 <- 0.2    # Tightness
lambda2 <- 0.5    # Cross-variable weight
lambda3 <- 1      # Exogenous weight

# Manual implementation of Minnesota prior for pedagogical clarity
n_vars <- ncol(Y_train_mat)
n_obs <- nrow(Y_train_mat)

# Create lagged matrices
Y_lagged <- embed(Y_train_mat, dimension = p + 1)
Y_response <- Y_lagged[, 1:n_vars]
X_lags <- Y_lagged[, -(1:n_vars)]

# Add constant term
X_design <- cbind(1, X_lags)
n_coef <- ncol(X_design)

# Minnesota prior: AR(1) for own lags, zero for cross-lags
prior_mean <- matrix(0, n_coef, n_vars)
prior_mean[2:(n_vars + 1), ] <- diag(n_vars)  # AR(1) diagonal

# Prior variance: tighter for higher lags and cross-equations
prior_var <- matrix(0, n_coef, n_coef)
prior_var[1, 1] <- 1e6  # Uninformative prior on constant

# Construct prior variance for VAR coefficients
# X_design columns per lag are: [y1_{t-lag}, y2_{t-lag}, ..., yn_{t-lag}]
# Minnesota prior: own-lag coefficients get variance (λ1/lag)^2,
# cross-lag coefficients get variance (λ1*λ2/lag)^2.
# Since prior_var is shared across all n equations, we use the average
# treatment: for coefficient j at a given lag, it is "own" in equation j
# and "cross" in the other (n_vars - 1) equations.
idx <- 2
for (lag in 1:p) {
  for (j in 1:n_vars) {
    # Use own-lag variance for the diagonal element corresponding to variable j
    # This is the standard simplification when using a single prior covariance
    prior_var[idx, idx] <- (lambda1 / lag)^2
    idx <- idx + 1
  }
}

# Bayesian estimation: posterior = likelihood × prior
# Posterior is normal with known formulas
posterior_var <- solve(solve(prior_var) + t(X_design) %*% X_design)
posterior_mean <- posterior_var %*% (solve(prior_var) %*% prior_mean + 
                                     t(X_design) %*% Y_response)

# Posterior error covariance
resid_bayes <- Y_response - X_design %*% posterior_mean
sigma_bayes <- (t(resid_bayes) %*% resid_bayes) / (nrow(Y_response) - n_coef)

message("✓ Bayesian estimation complete")
message(sprintf("  Prior tightness (λ1): %.2f", lambda1))
message(sprintf("  Cross-variable weight (λ2): %.2f", lambda2))

# Store Bayesian results
var_bayes <- list(
  coef = posterior_mean,
  coef_var = posterior_var,
  sigma = sigma_bayes,
  residuals = resid_bayes,
  p = p,
  n_vars = n_vars,
  prior = list(mean = prior_mean, var = prior_var, 
               lambda1 = lambda1, lambda2 = lambda2)
)

# ==============================================================================
# SECTION 3: POINT FORECASTING
# ==============================================================================

message("\n\nStep 3: Computing Point Forecasts...\n")

# Forecast horizon
h <- 12  # 12 quarters ahead (3 years)

# -------------------------
# 3.1: OLS Forecasts
# -------------------------

message("3.1 Generating OLS forecasts...")

# Use vars package predict function
forecast_ols <- predict(var_ols, n.ahead = h, ci = 0.95)

# Extract point forecasts
fcst_ols_point <- sapply(forecast_ols$fcst, function(x) x[, "fcst"])

# Convert to xts for easy handling
fcst_ols_dates <- seq(index(Y_test)[1], by = "quarter", length.out = h)
fcst_ols_xts <- xts(fcst_ols_point, order.by = fcst_ols_dates)

message("✓ OLS forecasts generated")

# -------------------------
# 3.2: Bayesian Forecasts
# -------------------------

message("\n3.2 Generating Bayesian forecasts...")

# Manual forecast computation for Bayesian VAR
# Initialize forecast array
fcst_bayes_point <- matrix(0, h, n_vars)
colnames(fcst_bayes_point) <- colnames(Y_train)

# Get last p observations for initialization
Y_init <- tail(Y_train_mat, p)

# Iterative forecasting
for (step in 1:h) {
  # Construct predictor vector: [1, y_{t-1}, ..., y_{t-p}]
  if (step == 1) {
    X_fcst <- c(1, as.vector(t(Y_init[p:1, ])))
  } else {
    # Update with previous forecasts
    Y_temp <- rbind(Y_init, fcst_bayes_point[1:(step-1), ])
    X_fcst <- c(1, as.vector(t(Y_temp[(p + step - 1):(step), ])))
  }
  
  # Point forecast: E[y_{t+h}] = X' * β_posterior
  fcst_bayes_point[step, ] <- t(posterior_mean) %*% X_fcst
}

# Convert to xts
fcst_bayes_xts <- xts(fcst_bayes_point, order.by = fcst_ols_dates)

message("✓ Bayesian forecasts generated")

# ==============================================================================
# SECTION 4: INTERVAL FORECASTS
# ==============================================================================

message("\n\nStep 4: Computing Interval Forecasts...\n")

# -------------------------
# 4.1: OLS Confidence Intervals
# -------------------------

message("4.1 Extracting OLS confidence intervals...")

# Extract 95% confidence intervals from vars package output
fcst_ols_lower <- sapply(forecast_ols$fcst, function(x) x[, "lower"])
fcst_ols_upper <- sapply(forecast_ols$fcst, function(x) x[, "upper"])

message("✓ OLS intervals extracted (95% confidence level)")

# -------------------------
# 4.2: Bayesian Credible Intervals
# -------------------------

message("\n4.2 Computing Bayesian credible intervals...")

# For Bayesian VAR, we can simulate forecast distribution
n_draws <- 1000  # Number of posterior draws

# Storage for forecast draws
fcst_bayes_draws <- array(0, dim = c(n_draws, h, n_vars))

# Draw from posterior distribution of coefficients
set.seed(20260518)
coef_draws <- mvtnorm::rmvnorm(n_draws, mean = as.vector(posterior_mean), 
                               sigma = kronecker(sigma_bayes, posterior_var))

# For each draw, compute forecast
for (d in 1:n_draws) {
  # Reshape coefficient draw
  beta_d <- matrix(coef_draws[d, ], n_coef, n_vars)
  
  # Initialize
  Y_init_d <- tail(Y_train_mat, p)
  fcst_d <- matrix(0, h, n_vars)
  
  # Forecast recursively with parameter uncertainty
  for (step in 1:h) {
    if (step == 1) {
      X_fcst <- c(1, as.vector(t(Y_init_d[p:1, ])))
    } else {
      Y_temp <- rbind(Y_init_d, fcst_d[1:(step-1), ])
      X_fcst <- c(1, as.vector(t(Y_temp[(p + step - 1):(step), ])))
    }
    
    # Point forecast + shock
    mu <- t(beta_d) %*% X_fcst
    shock <- mvtnorm::rmvnorm(1, sigma = sigma_bayes)
    fcst_d[step, ] <- drop(mu) + drop(shock)
  }
  
  fcst_bayes_draws[d, , ] <- fcst_d
}

# Compute credible intervals (5th and 95th percentiles)
fcst_bayes_lower <- apply(fcst_bayes_draws, c(2, 3), quantile, probs = 0.05)
fcst_bayes_upper <- apply(fcst_bayes_draws, c(2, 3), quantile, probs = 0.95)

# Also compute quantiles for fan chart
fcst_bayes_quantiles <- apply(fcst_bayes_draws[, , 1], 2, quantile, 
                              probs = c(0.05, 0.25, 0.50, 0.75, 0.95))
fcst_bayes_quantiles <- t(fcst_bayes_quantiles)

message("✓ Bayesian credible intervals computed (90% credible level)")

# ==============================================================================
# SECTION 5: DENSITY FORECASTS
# ==============================================================================

message("\n\nStep 5: Generating Density Forecasts...\n")

# Density forecasts already computed via simulation above
# The draws in fcst_bayes_draws represent the full predictive distribution

message("✓ Density forecasts available from Bayesian posterior draws")
message(sprintf("  Number of draws: %d", n_draws))
message(sprintf("  Forecast horizon: %d quarters", h))

# ==============================================================================
# SECTION 6: FORECAST EVALUATION
# ==============================================================================

message("\n\nStep 6: Evaluating Forecast Accuracy...\n")

# Extract actual inflation for evaluation (first variable)
actual_inflation <- as.numeric(Y_test[1:h, 1])

# -------------------------
# 6.1: Point Forecast Evaluation
# -------------------------

message("6.1 Evaluating point forecasts...")

# OLS point forecast metrics
metrics_ols <- compute_point_metrics(
  actual = actual_inflation,
  forecast = as.numeric(fcst_ols_point[, 1])
)

# Bayesian point forecast metrics
metrics_bayes <- compute_point_metrics(
  actual = actual_inflation,
  forecast = as.numeric(fcst_bayes_point[, 1])
)

message("\n--- OLS Point Forecast Metrics (Inflation) ---")
print(round(metrics_ols, 4))

message("\n--- Bayesian Point Forecast Metrics (Inflation) ---")
print(round(metrics_bayes, 4))

# -------------------------
# 6.2: Density Forecast Evaluation
# -------------------------

message("\n\n6.2 Evaluating density forecasts...")

# Bayesian density forecast metrics
density_metrics_bayes <- compute_density_metrics(
  actual = actual_inflation,
  forecast_draws = fcst_bayes_draws[, , 1]  # Inflation draws
)

message("\n--- Bayesian Density Forecast Metrics (Inflation) ---")
print(round(density_metrics_bayes, 4))
message("\nNote: Higher LPS is better, Lower CRPS is better")

# -------------------------
# 6.3: Forecast Comparison
# -------------------------

message("\n\n6.3 Comparing OLS vs Bayesian forecasts...")

# Diebold-Mariano test
dm_result <- dm_test(
  actual = actual_inflation,
  forecast1 = as.numeric(fcst_ols_point[, 1]),
  forecast2 = as.numeric(fcst_bayes_point[, 1]),
  loss_type = "MSE"
)

message("\n--- Diebold-Mariano Test ---")
message(sprintf("DM Statistic: %.4f", dm_result$statistic))
message(sprintf("P-value: %.4f", dm_result$p_value))
message(sprintf("Interpretation: %s", dm_result$interpretation))

# ==============================================================================
# SECTION 7: VISUALIZATION
# ==============================================================================

message("\n\nStep 7: Creating Visualizations...\n")

# -------------------------
# 7.1: Fan Chart for Bayesian Forecast
# -------------------------

p1 <- plot_fan_chart(
  actual = Y_train[, 1],
  forecast_mean = as.numeric(fcst_bayes_point[, 1]),
  forecast_quantiles = fcst_bayes_quantiles,
  title = "FC-VAR-CV: Bayesian Inflation Forecast with Uncertainty Bands",
  var_name = "Inflation (%)"
)

print(p1)

# -------------------------
# 7.2: Forecast Comparison Plot
# -------------------------

# Create comparison dataframe
df_compare <- data.frame(
  Date = rep(fcst_ols_dates, 3),
  Value = c(actual_inflation,
            as.numeric(fcst_ols_point[, 1]),
            as.numeric(fcst_bayes_point[, 1])),
  Type = rep(c("Actual", "OLS", "Bayesian"), each = h)
)

p2 <- ggplot(df_compare, aes(x = Date, y = Value, color = Type, linetype = Type)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  scale_color_manual(values = c("black", "blue", "red")) +
  scale_linetype_manual(values = c("solid", "dashed", "dotted")) +
  labs(
    title = "FC-VAR-CV: Forecast Comparison (OLS vs Bayesian)",
    x = "Date",
    y = "Inflation (%)",
    color = "Forecast Type",
    linetype = "Forecast Type"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.position = "bottom"
  )

print(p2)

# -------------------------
# 7.3: Residual Diagnostics
# -------------------------

# Plot residuals for inflation equation
resid_inflation <- resid_ols[, 1]
dates_resid <- index(Y_train)[(p+1):nrow(Y_train)]

df_resid <- data.frame(
  Date = dates_resid,
  Residual = resid_inflation
)

p3 <- ggplot(df_resid, aes(x = Date, y = Residual)) +
  geom_line(color = "darkgray") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
  geom_hline(yintercept = c(-2, 2) * sd(resid_inflation), 
             linetype = "dotted", color = "blue") +
  labs(
    title = "FC-VAR-CV: Residuals from Inflation Equation",
    x = "Date",
    y = "Residual",
    caption = "Blue lines show ±2 standard deviations"
  ) +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

print(p3)

# -------------------------
# 7.4: ACF of Residuals
# -------------------------

acf_data <- acf(resid_inflation, plot = FALSE, lag.max = 20)
df_acf <- data.frame(
  Lag = acf_data$lag[-1],
  ACF = acf_data$acf[-1]
)

p4 <- ggplot(df_acf, aes(x = Lag, y = ACF)) +
  geom_segment(aes(xend = Lag, yend = 0), color = "steelblue", linewidth = 1) +
  geom_hline(yintercept = c(-1.96, 1.96) / sqrt(length(resid_inflation)), 
             linetype = "dashed", color = "red") +
  labs(
    title = "FC-VAR-CV: Autocorrelation Function of Residuals",
    x = "Lag",
    y = "ACF",
    caption = "Dashed lines show 95% confidence bounds"
  ) +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

print(p4)

# ==============================================================================
# SECTION 8: SAVE RESULTS
# ==============================================================================

message("\n\nStep 8: Saving Results...\n")

# Create results list
results_fcvar_cv <- list(
  # Model specification
  model_name = "FC-VAR-CV",
  model_description = "Fixed Coefficient VAR with Constant Variance",
  lag_order = p,
  n_vars = n_vars,
  variable_names = colnames(Y_train),
  
  # Estimation results
  ols = list(
    model = var_ols,
    coefficients = coef_ols,
    sigma = sigma_ols,
    residuals = resid_ols
  ),
  
  bayes = list(
    coefficients = posterior_mean,
    coef_variance = posterior_var,
    sigma = sigma_bayes,
    prior = var_bayes$prior
  ),
  
  # Forecasts
  forecasts = list(
    ols_point = fcst_ols_xts,
    bayes_point = fcst_bayes_xts,
    bayes_draws = fcst_bayes_draws,
    horizon = h
  ),
  
  # Evaluation metrics
  metrics = list(
    ols_point = metrics_ols,
    bayes_point = metrics_bayes,
    bayes_density = density_metrics_bayes,
    dm_test = dm_result
  ),
  
  # Plots
  plots = list(
    fan_chart = p1,
    comparison = p2,
    residuals = p3,
    acf = p4
  )
)

# Save to RDS file
saveRDS(results_fcvar_cv, file = "results_01_FC_VAR_CV.rds")
message("✓ Results saved to: results_01_FC_VAR_CV.rds")

# ==============================================================================
# SECTION 9: SUMMARY OUTPUT
# ==============================================================================

message("\n", rep("=", 80))
message("SUMMARY: FC-VAR-CV Model Results")
message(rep("=", 80), "\n")

message("Model Specification:")
message(sprintf("  • Lag order: %d", p))
message(sprintf("  • Variables: %s", paste(colnames(Y_train), collapse = ", ")))
message(sprintf("  • Training sample: %d observations", nrow(Y_train)))
message(sprintf("  • Forecast horizon: %d quarters", h))

message("\nPoint Forecast Performance (Inflation):")
message(sprintf("  OLS RMSFE:     %.4f", metrics_ols["RMSFE"]))
message(sprintf("  Bayesian RMSFE: %.4f", metrics_bayes["RMSFE"]))

message("\nDensity Forecast Performance (Inflation):")
message(sprintf("  Log Predictive Score (LPS): %.4f (higher is better)", 
                density_metrics_bayes["LPS"]))
message(sprintf("  CRPS: %.4f (lower is better)", density_metrics_bayes["CRPS"]))

message("\nModel Comparison:")
message(sprintf("  DM test p-value: %.4f", dm_result$p_value))
message(sprintf("  Winner: %s", 
                ifelse(metrics_ols["RMSFE"] < metrics_bayes["RMSFE"], 
                      "OLS", "Bayesian")))

message("\n", rep("=", 80))
message("✓ FC-VAR-CV MODEL COMPLETE")
message(rep("=", 80), "\n")

# Clean up large objects to free memory
rm(fcst_bayes_draws, coef_draws)
gc()
