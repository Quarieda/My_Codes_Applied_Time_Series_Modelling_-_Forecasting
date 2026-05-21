################################################################################
# MODEL 2: TIME-VARYING PARAMETER VAR WITH CONSTANT VARIANCE (TVP-VAR-CV)
# 
# This model allows VAR coefficients to evolve over time while maintaining
# constant error variance. Useful for capturing:
# - Gradual structural changes
# - Evolving monetary policy transmission
# - Changing inflation dynamics
#
# State-space representation:
#   y_t = X_t * β_t + ε_t,  ε_t ~ N(0, Σ)        [Measurement equation]
#   β_t = β_{t-1} + η_t,    η_t ~ N(0, Q)        [State equation - random walk]
#
# References:
# - Primiceri (2005), "Time Varying Structural Vector Autoregressions"
# - Koop & Korobilis (2010), "Bayesian Multivariate Time Series Methods"
################################################################################

# Source utilities
if (!exists("need_pkg")) {
  source("00_utilities_and_setup.R")
}

message("\n", rep("=", 80))
message("MODEL 2: TVP-VAR-CV - Time-Varying Parameter VAR with Constant Variance")
message(rep("=", 80), "\n")

# Additional packages for state-space modeling
need_pkg("dlm")           # Dynamic Linear Models
need_pkg("KFAS")          # Kalman Filter and Smoother
need_pkg("FKF")           # Fast Kalman Filter

# ==============================================================================
# SECTION 1: DATA PREPARATION
# ==============================================================================

message("Step 1: Generating and Preparing Data...\n")

# Generate data with structural break to showcase TVP benefits
Y_data <- generate_macro_data(
  n_obs = 120,
  n_vars = 3,
  include_breaks = TRUE,    # Include structural break
  sv_type = "constant"      # Constant variance (for now)
)

message("Data Summary:")
print(summary(Y_data))

# Train-test split
split <- create_train_test(Y_data, test_size = 12)
Y_train <- split$train
Y_test <- split$test

message(sprintf("\nTraining sample: %d observations", nrow(Y_train)))
message(sprintf("Testing sample: %d observations\n", nrow(Y_test)))

# ==============================================================================
# SECTION 2: STATE-SPACE SETUP
# ==============================================================================

message("Step 2: Setting up State-Space Representation...\n")

# Model parameters
p <- 2              # Lag order (can be selected via IC as in FC-VAR)
n_vars <- ncol(Y_train)
Y_mat <- as.matrix(Y_train)
n_obs <- nrow(Y_mat)

# Create lagged design matrices
Y_lagged <- embed(Y_mat, dimension = p + 1)
Y_response <- Y_lagged[, 1:n_vars]
X_lags <- Y_lagged[, -(1:n_vars)]
X_design <- cbind(1, X_lags)  # Add constant

n_coef <- ncol(X_design)      # Number of coefficients per equation
n_state <- n_coef * n_vars    # Total state dimension
T_adj <- nrow(Y_response)     # Effective sample size

message(sprintf("Lag order: p = %d", p))
message(sprintf("State dimension: %d coefficients", n_state))
message(sprintf("Effective sample size: %d", T_adj))

# ==============================================================================
# SECTION 3: PRIOR SPECIFICATION
# ==============================================================================

message("\n\nStep 3: Specifying Priors...\n")

# -------------------------
# 3.1: Initial State Prior
# -------------------------

# Use OLS estimates from first 20% of sample for initialization
n_init <- floor(T_adj * 0.2)
Y_init <- Y_response[1:n_init, ]
X_init <- X_design[1:n_init, ]

# OLS for initial state
beta_init <- matrix(0, n_coef, n_vars)
for (i in 1:n_vars) {
  beta_init[, i] <- solve(t(X_init) %*% X_init) %*% t(X_init) %*% Y_init[, i]
}

# Initial state mean (vectorized)
beta0 <- as.vector(beta_init)

# Initial state variance (Minnesota-like prior)
lambda_init <- 0.5
P0 <- diag(n_state) * lambda_init^2

message("✓ Initial state prior set using OLS on first 20% of sample")

# -------------------------
# 3.2: Observation Error Variance (Σ)
# -------------------------

# Use OLS residuals for initial estimate
resid_init <- Y_init - X_init %*% beta_init
Sigma_ols <- (t(resid_init) %*% resid_init) / (n_init - n_coef)

message("✓ Observation error variance initialized from OLS residuals")

# -------------------------
# 3.3: State Evolution Variance (Q)
# -------------------------

# Prior for Q: controls how much parameters can drift
# Smaller Q = more stable parameters
# This is the "forgetting factor" approach
kappa_Q <- 0.01  # Forgetting factor (typically 0.01-0.05)

# Q matrix: diagonal with different variances for different coefficients
# More shrinkage on cross-lags
Q_diag <- numeric(n_state)
idx <- 1
for (i in 1:n_vars) {
  # Constant term
  Q_diag[idx] <- kappa_Q * Sigma_ols[i, i]
  idx <- idx + 1
  
  # Lagged coefficients
  for (lag in 1:p) {
    for (j in 1:n_vars) {
      if (i == j) {
        # Own lags: larger variance
        Q_diag[idx] <- kappa_Q * Sigma_ols[i, i] / lag^2
      } else {
        # Cross lags: smaller variance
        Q_diag[idx] <- kappa_Q * Sigma_ols[i, i] / (lag^2 * 10)
      }
      idx <- idx + 1
    }
  }
}

Q <- diag(Q_diag)

message(sprintf("✓ State evolution variance set with forgetting factor κ = %.3f", kappa_Q))

# ==============================================================================
# SECTION 4: KALMAN FILTER ESTIMATION
# ==============================================================================

message("\n\nStep 4: Running Kalman Filter and Smoother...\n")

# -------------------------
# 4.1: Kalman Filter Setup
# -------------------------

# State-space matrices for KFAS package
# Observation equation: y_t = Z_t * α_t + ε_t
# State equation: α_t = T_t * α_{t-1} + R_t * η_t

# For TVP-VAR:
# - Z_t contains X_t stacked for each equation
# - T_t = I (random walk)
# - R_t = I
# - H_t = Σ (observation error)
# - Q_t = Q (state error)

# Build observation equation matrices
# Z_t is time-varying (depends on X_t)
Z_array <- array(0, dim = c(n_vars, n_state, T_adj))
for (t in 1:T_adj) {
  # For each equation i, the i-th block of Z contains X_t
  for (i in 1:n_vars) {
    col_start <- (i - 1) * n_coef + 1
    col_end <- i * n_coef
    Z_array[i, col_start:col_end, t] <- X_design[t, ]
  }
}

# State transition matrix (random walk)
T_matrix <- diag(n_state)

# State error loading matrix
R_matrix <- diag(n_state)

# Observation error covariance
H_matrix <- Sigma_ols

message("✓ State-space matrices constructed")

# -------------------------
# 4.2: Run Kalman Filter
# -------------------------

message("\n4.2 Running Kalman Filter...")

# Storage for filtered states
beta_filtered <- matrix(0, T_adj, n_state)
P_filtered <- array(0, dim = c(n_state, n_state, T_adj))

# Initialize
beta_tt <- beta0
P_tt <- P0

# Kalman filter recursion
for (t in 1:T_adj) {
  # Prediction step
  beta_pred <- T_matrix %*% beta_tt
  P_pred <- T_matrix %*% P_tt %*% t(T_matrix) + Q
  
  # Observation at time t
  y_t <- Y_response[t, ]
  Z_t <- Z_array[, , t]
  
  # Forecast error
  v_t <- y_t - Z_t %*% beta_pred
  
  # Forecast error variance
  F_t <- Z_t %*% P_pred %*% t(Z_t) + H_matrix
  F_inv <- solve(F_t)
  
  # Kalman gain
  K_t <- P_pred %*% t(Z_t) %*% F_inv
  
  # Update step
  beta_tt <- beta_pred + K_t %*% v_t
  P_tt <- P_pred - K_t %*% Z_t %*% P_pred
  
  # Store
  beta_filtered[t, ] <- beta_tt
  P_filtered[, , t] <- P_tt
}

message("✓ Kalman filter complete")

# -------------------------
# 4.3: Kalman Smoother
# -------------------------

message("\n4.3 Running Kalman Smoother (backward pass)...")

# Storage for smoothed states
beta_smooth <- matrix(0, T_adj, n_state)
P_smooth <- array(0, dim = c(n_state, n_state, T_adj))

# Initialize from filtered values
beta_smooth[T_adj, ] <- beta_filtered[T_adj, ]
P_smooth[, , T_adj] <- P_filtered[, , T_adj]

# Backward recursion
for (t in (T_adj - 1):1) {
  # Prediction from t to t+1
  beta_pred_tp1 <- T_matrix %*% beta_filtered[t, ]
  P_pred_tp1 <- T_matrix %*% P_filtered[, , t] %*% t(T_matrix) + Q
  
  # Smoothing gain
  J_t <- P_filtered[, , t] %*% t(T_matrix) %*% solve(P_pred_tp1)
  
  # Smooth
  beta_smooth[t, ] <- beta_filtered[t, ] + J_t %*% (beta_smooth[t + 1, ] - beta_pred_tp1)
  P_smooth[, , t] <- P_filtered[, , t] + J_t %*% (P_smooth[, , t + 1] - P_pred_tp1) %*% t(J_t)
}

message("✓ Kalman smoother complete")

# ==============================================================================
# SECTION 5: EXTRACT TIME-VARYING COEFFICIENTS
# ==============================================================================

message("\n\nStep 5: Extracting Time-Varying Coefficients...\n")

# Reshape smoothed states into coefficient matrices
beta_tvp <- array(0, dim = c(n_coef, n_vars, T_adj))
for (t in 1:T_adj) {
  beta_tvp[, , t] <- matrix(beta_smooth[t, ], n_coef, n_vars)
}

# Example: plot evolution of inflation persistence (AR(1) coefficient)
# This is the coefficient on lagged inflation in the inflation equation
inflation_ar1 <- beta_tvp[2, 1, ]  # First lag of first variable in first equation

message("✓ Time-varying coefficients extracted")
message(sprintf("  Inflation AR(1) coefficient at start: %.3f", inflation_ar1[1]))
message(sprintf("  Inflation AR(1) coefficient at end: %.3f", inflation_ar1[T_adj]))

# ==============================================================================
# SECTION 6: POINT FORECASTING
# ==============================================================================

message("\n\nStep 6: Computing Point Forecasts...\n")

h <- 12  # Forecast horizon

# Use final smoothed state for forecasting
beta_final <- beta_tvp[, , T_adj]

# Get last p observations
Y_init <- tail(Y_mat, p)

# Point forecasts (deterministic)
fcst_tvp_point <- matrix(0, h, n_vars)
colnames(fcst_tvp_point) <- colnames(Y_train)

for (step in 1:h) {
  # Construct design vector
  if (step == 1) {
    X_fcst <- c(1, as.vector(t(Y_init[p:1, ])))
  } else {
    Y_temp <- rbind(Y_init, fcst_tvp_point[1:(step - 1), ])
    X_fcst <- c(1, as.vector(t(Y_temp[(p + step - 1):(step), ])))
  }
  
  # Forecast using final TVP coefficients
  fcst_tvp_point[step, ] <- t(beta_final) %*% X_fcst
}

# Convert to xts
fcst_dates <- seq(index(Y_test)[1], by = "quarter", length.out = h)
fcst_tvp_xts <- xts(fcst_tvp_point, order.by = fcst_dates)

message("✓ Point forecasts generated using final time-varying parameters")

# ==============================================================================
# SECTION 7: INTERVAL AND DENSITY FORECASTS
# ==============================================================================

message("\n\nStep 7: Computing Interval and Density Forecasts...\n")

# Simulate from predictive distribution
n_draws <- 1000
fcst_tvp_draws <- array(0, dim = c(n_draws, h, n_vars))

set.seed(20260518)

for (d in 1:n_draws) {
  # Draw coefficient evolution uncertainty
  # Simple approach: use final covariance
  beta_d <- mvtnorm::rmvnorm(1, mean = beta_smooth[T_adj, ], 
                             sigma = P_smooth[, , T_adj])
  beta_d_mat <- matrix(beta_d, n_coef, n_vars)
  
  # Forecast
  Y_init_d <- tail(Y_mat, p)
  fcst_d <- matrix(0, h, n_vars)
  
  for (step in 1:h) {
    if (step == 1) {
      X_fcst <- c(1, as.vector(t(Y_init_d[p:1, ])))
    } else {
      Y_temp <- rbind(Y_init_d, fcst_d[1:(step - 1), ])
      X_fcst <- c(1, as.vector(t(Y_temp[(p + step - 1):(step), ])))
    }
    
    mu <- t(beta_d_mat) %*% X_fcst
    shock <- mvtnorm::rmvnorm(1, sigma = Sigma_ols)
    fcst_d[step, ] <- as.vector(mu) + as.vector(shock)
  }
  
  fcst_tvp_draws[d, , ] <- fcst_d
}

# Compute quantiles
fcst_tvp_quantiles <- apply(fcst_tvp_draws[, , 1], 2, quantile,
                            probs = c(0.05, 0.25, 0.50, 0.75, 0.95))
fcst_tvp_quantiles <- t(fcst_tvp_quantiles)

message("✓ Density forecasts generated via simulation")
message(sprintf("  Number of draws: %d", n_draws))

# ==============================================================================
# SECTION 8: FORECAST EVALUATION
# ==============================================================================

message("\n\nStep 8: Evaluating Forecasts...\n")

actual_inflation <- as.numeric(Y_test[1:h, 1])

# Point forecast metrics
metrics_tvp <- compute_point_metrics(
  actual = actual_inflation,
  forecast = as.numeric(fcst_tvp_point[, 1])
)

message("--- TVP-VAR-CV Point Forecast Metrics (Inflation) ---")
print(round(metrics_tvp, 4))

# Density forecast metrics
density_metrics_tvp <- compute_density_metrics(
  actual = actual_inflation,
  forecast_draws = fcst_tvp_draws[, , 1]
)

message("\n--- TVP-VAR-CV Density Forecast Metrics (Inflation) ---")
print(round(density_metrics_tvp, 4))

# ==============================================================================
# SECTION 9: VISUALIZATION
# ==============================================================================

message("\n\nStep 9: Creating Visualizations...\n")

# -------------------------
# 9.1: Time-Varying Coefficients
# -------------------------

# Plot evolution of key coefficients
dates_tvp <- index(Y_train)[(p + 1):nrow(Y_train)]

# Inflation AR(1) coefficient
df_ar1 <- data.frame(
  Date = dates_tvp,
  Coefficient = inflation_ar1,
  Lower = inflation_ar1 - 2 * sqrt(P_smooth[2, 2, ]),
  Upper = inflation_ar1 + 2 * sqrt(P_smooth[2, 2, ])
)

p1 <- ggplot(df_ar1, aes(x = Date, y = Coefficient)) +
  geom_line(color = "blue", linewidth = 1) +
  geom_ribbon(aes(ymin = Lower, ymax = Upper), alpha = 0.3, fill = "lightblue") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
  labs(
    title = "TVP-VAR-CV: Evolution of Inflation Persistence (AR1 Coefficient)",
    x = "Date",
    y = "Coefficient Value",
    caption = "Shaded area shows ±2 standard error bands"
  ) +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

print(p1)

# -------------------------
# 9.2: Fan Chart
# -------------------------

p2 <- plot_fan_chart(
  actual = Y_train[, 1],
  forecast_mean = as.numeric(fcst_tvp_point[, 1]),
  forecast_quantiles = fcst_tvp_quantiles,
  title = "TVP-VAR-CV: Inflation Forecast with Uncertainty",
  var_name = "Inflation (%)"
)

print(p2)

# -------------------------
# 9.3: Coefficient Heat Map
# -------------------------

# Show all coefficients evolution
n_plot_coef <- min(6, n_coef)  # Plot first 6 coefficients
beta_matrix <- t(beta_tvp[1:n_plot_coef, 1, ])

df_heat <- expand.grid(
  Time = 1:T_adj,
  Coefficient = factor(1:n_plot_coef, labels = paste0("β", 1:n_plot_coef))
)
df_heat$Value <- as.vector(beta_matrix)

p3 <- ggplot(df_heat, aes(x = Time, y = Coefficient, fill = Value)) +
  geom_tile() +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
  labs(
    title = "TVP-VAR-CV: Coefficient Evolution Heat Map (Inflation Equation)",
    x = "Time Period",
    y = "Coefficient",
    fill = "Value"
  ) +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

print(p3)

# ==============================================================================
# SECTION 10: SAVE RESULTS
# ==============================================================================

message("\n\nStep 10: Saving Results...\n")

results_tvp_var_cv <- list(
  model_name = "TVP-VAR-CV",
  model_description = "Time-Varying Parameter VAR with Constant Variance",
  
  # Model specs
  lag_order = p,
  n_vars = n_vars,
  variable_names = colnames(Y_train),
  forgetting_factor = kappa_Q,
  
  # State-space components
  states = list(
    filtered = beta_filtered,
    smoothed = beta_smooth,
    variance_filtered = P_filtered,
    variance_smoothed = P_smooth
  ),
  
  # Time-varying coefficients
  coefficients_tvp = beta_tvp,
  
  # Variance matrices
  Sigma = Sigma_ols,
  Q = Q,
  
  # Forecasts
  forecasts = list(
    point = fcst_tvp_xts,
    draws = fcst_tvp_draws,
    quantiles = fcst_tvp_quantiles,
    horizon = h
  ),
  
  # Metrics
  metrics = list(
    point = metrics_tvp,
    density = density_metrics_tvp
  ),
  
  # Plots
  plots = list(
    tvp_evolution = p1,
    fan_chart = p2,
    coefficient_heatmap = p3
  )
)

saveRDS(results_tvp_var_cv, file = "results_02_TVP_VAR_CV.rds")
message("✓ Results saved to: results_02_TVP_VAR_CV.rds")

# ==============================================================================
# SECTION 11: SUMMARY
# ==============================================================================

message("\n", rep("=", 80))
message("SUMMARY: TVP-VAR-CV Model Results")
message(rep("=", 80), "\n")

message("Model Features:")
message("  • Time-varying coefficients via Kalman filter")
message("  • Constant observation error variance")
message(sprintf("  • Forgetting factor: κ = %.3f", kappa_Q))

message("\nCoefficient Evolution:")
message(sprintf("  Inflation AR(1) - Start: %.3f, End: %.3f", 
                inflation_ar1[1], inflation_ar1[T_adj]))

message("\nForecast Performance (Inflation):")
message(sprintf("  RMSFE: %.4f", metrics_tvp["RMSFE"]))
message(sprintf("  LPS: %.4f", density_metrics_tvp["LPS"]))
message(sprintf("  CRPS: %.4f", density_metrics_tvp["CRPS"]))

message("\n", rep("=", 80))
message("✓ TVP-VAR-CV MODEL COMPLETE")
message(rep("=", 80), "\n")

# Clean up
rm(fcst_tvp_draws, Z_array, P_filtered, P_smooth)
gc()
