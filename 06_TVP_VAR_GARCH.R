################################################################################
# MODEL 6: TVP-VAR WITH GARCH ERRORS (TVP-VAR-GARCH)
# 
# Combines time-varying parameters with GARCH-type conditional heteroskedasticity
# Different from SV models:
# - GARCH: Volatility depends on past shocks and volatility (deterministic given past)
# - SV: Volatility is stochastic (additional source of randomness)
#
# Model specification:
#   y_t = X_t * β_t + ε_t
#   β_t = β_{t-1} + η_t,   η_t ~ N(0, Q)
#   ε_t | F_{t-1} ~ N(0, H_t)
#   H_t = C + A ⊙ (ε_{t-1} ε_{t-1}') + B ⊙ H_{t-1}  [BEKK-GARCH(1,1)]
#
# Or diagonal specification:
#   h_{i,t} = ω_i + α_i ε_{i,t-1}^2 + β_i h_{i,t-1}
#
# References:
# - Engle (2002), "Dynamic Conditional Correlation"
# - Bauwens et al. (2006), "Multivariate GARCH models: a survey"
# - Koop & Korobilis (2013), "Large TVP-VARs"
################################################################################

if (!exists("need_pkg")) {
  source("00_utilities_and_setup.R")
}

message("\n", rep("=", 80))
message("MODEL 6: TVP-VAR-GARCH - TVP-VAR with GARCH Conditional Heteroskedasticity")
message(rep("=", 80), "\n")

need_pkg("rugarch")      # GARCH models
need_pkg("rmgarch")      # Multivariate GARCH
need_pkg("mvtnorm")

# Data preparation
message("Step 1: Preparing Data...\n")
Y_data <- generate_macro_data(n_obs = 120, n_vars = 3, include_breaks = TRUE, sv_type = "garch")
split <- create_train_test(Y_data, test_size = 12)
Y_train <- split$train
Y_test <- split$test
Y_mat <- as.matrix(Y_train)
n_vars <- ncol(Y_mat)

message(sprintf("Training: %d obs, Testing: %d obs\n", nrow(Y_train), nrow(Y_test)))

# Model specification
message("Step 2: TVP-VAR with Diagonal GARCH(1,1)...\n")

p <- 2

# Strategy:
# 1. Estimate TVP-VAR to get residuals
# 2. Fit diagonal GARCH(1,1) to each residual series
# 3. Use for forecasting with time-varying conditional variance

# Step 2.1: TVP estimation (simplified - use rolling OLS for speed)
message("2.1 Estimating time-varying parameters...")

Y_lagged <- embed(Y_mat, dimension = p + 1)
Y_response <- Y_lagged[, 1:n_vars]
X_design <- cbind(1, Y_lagged[, -(1:n_vars)])
n_coef <- ncol(X_design)
T_adj <- nrow(Y_response)

# Rolling window estimation (forgetting factor approach)
lambda <- 0.95  # Forgetting factor (exponential weighting)

beta_tvp <- array(0, dim = c(n_coef, n_vars, T_adj))
resid_tvp <- matrix(0, T_adj, n_vars)

# Initialize
P_t <- diag(n_coef) * 100  # Initial variance

for (t in 1:T_adj) {
  # Kalman filter update (recursive least squares with forgetting)
  y_t <- Y_response[t, ]
  x_t <- X_design[t, ]
  
  if (t == 1) {
    # Initialize with OLS on first observations
    n_init <- min(20, T_adj)
    for (i in 1:n_vars) {
      beta_tvp[, i, 1] <- solve(t(X_design[1:n_init, ]) %*% X_design[1:n_init, ]) %*%
                               t(X_design[1:n_init, ]) %*% Y_response[1:n_init, i]
    }
  } else {
    # Update for each equation
    for (i in 1:n_vars) {
      # Prediction error
      e_t <- y_t[i] - sum(x_t * beta_tvp[, i, t-1])
      
      # Gain
      K_t <- P_t %*% x_t / (lambda + sum(x_t * (P_t %*% x_t)))
      
      # Update coefficients
      beta_tvp[, i, t] <- beta_tvp[, i, t-1] + K_t * e_t
      
      # Update variance
      P_t <- (P_t - K_t %*% t(x_t) %*% P_t) / lambda
    }
  }
  
  # Compute residuals
  for (i in 1:n_vars) {
    resid_tvp[t, i] <- y_t[i] - sum(x_t * beta_tvp[, i, t])
  }
}

message("✓ TVP coefficients estimated via recursive least squares\n")

# Step 2.2: Fit GARCH models to residuals
message("2.2 Estimating GARCH(1,1) for each residual series...")

garch_models <- list()
garch_fits <- list()

for (i in 1:n_vars) {
  message(sprintf("  Variable %d: %s", i, colnames(Y_mat)[i]))
  
  # Specify GARCH(1,1) model
  spec <- rugarch::ugarchspec(
    variance.model = list(model = "sGARCH", garchOrder = c(1, 1)),
    mean.model = list(armaOrder = c(0, 0), include.mean = FALSE),
    distribution.model = "norm"
  )
  
  # Fit model
  fit <- rugarch::ugarchfit(spec, data = resid_tvp[, i], solver = "hybrid")
  
  garch_models[[i]] <- spec
  garch_fits[[i]] <- fit
  
  # Extract parameters
  omega_i <- coef(fit)["omega"]
  alpha_i <- coef(fit)["alpha1"]
  beta_i <- coef(fit)["beta1"]
  
  message(sprintf("    GARCH parameters: ω=%.4f, α=%.4f, β=%.4f", omega_i, alpha_i, beta_i))
  message(sprintf("    Persistence (α+β): %.4f", alpha_i + beta_i))
}

message("\n✓ GARCH models estimated\n")

# Forecasting
message("Step 3: Computing Forecasts...\n")

h <- 12

# Get final states
beta_final <- beta_tvp[, , T_adj]
Y_init <- tail(Y_mat, p)

# Point forecasts
fcst_point <- matrix(0, h, n_vars)
fcst_var <- matrix(0, h, n_vars)  # Conditional variance forecasts
colnames(fcst_point) <- colnames(Y_train)

# Initialize GARCH forecast
h_last <- numeric(n_vars)
resid_last <- numeric(n_vars)

for (i in 1:n_vars) {
  # Get last conditional variance and residual
  sigma_fit <- rugarch::sigma(garch_fits[[i]])
  h_last[i] <- tail(sigma_fit, 1)^2
  resid_last[i] <- tail(resid_tvp[, i], 1)
}

# Iterative forecasting
for (step in 1:h) {
  # Construct design vector
  if (step == 1) {
    X_fcst <- c(1, as.vector(t(Y_init[p:1, ])))
  } else {
    Y_temp <- rbind(Y_init, fcst_point[1:(step-1), ])
    X_fcst <- c(1, as.vector(t(Y_temp[(p+step-1):(step), ])))
  }
  
  # Point forecast
  fcst_point[step, ] <- t(beta_final) %*% X_fcst
  
  # GARCH variance forecast
  for (i in 1:n_vars) {
    omega_i <- coef(garch_fits[[i]])["omega"]
    alpha_i <- coef(garch_fits[[i]])["alpha1"]
    beta_i <- coef(garch_fits[[i]])["beta1"]
    
    if (step == 1) {
      # One-step ahead
      fcst_var[step, i] <- omega_i + alpha_i * resid_last[i]^2 + beta_i * h_last[i]
    } else {
      # Multi-step: variance converges to unconditional
      # h_t = ω/(1-α-β) + (α+β)^{t-1} * (h_1 - ω/(1-α-β))
      h_uncond <- omega_i / (1 - alpha_i - beta_i)
      fcst_var[step, i] <- h_uncond + (alpha_i + beta_i)^(step-1) * (fcst_var[1, i] - h_uncond)
    }
  }
}

# Density forecasts via simulation
n_draws <- 1000
fcst_draws <- array(0, dim = c(n_draws, h, n_vars))

set.seed(20260518)

for (d in 1:n_draws) {
  Y_init_d <- tail(Y_mat, p)
  
  # Simulate GARCH paths
  h_sim <- matrix(0, h, n_vars)
  resid_sim <- matrix(0, h, n_vars)
  
  for (step in 1:h) {
    # Construct X
    if (step == 1) {
      X_fcst <- c(1, as.vector(t(Y_init_d[p:1, ])))
    } else {
      X_fcst <- c(1, as.vector(t(rbind(Y_init_d, fcst_draws[d, 1:(step-1), ])[(p+step-1):(step), ])))
    }
    
    # Conditional mean
    mu <- t(beta_final) %*% X_fcst
    
    # Simulate GARCH variance
    for (i in 1:n_vars) {
      omega_i <- coef(garch_fits[[i]])["omega"]
      alpha_i <- coef(garch_fits[[i]])["alpha1"]
      beta_i <- coef(garch_fits[[i]])["beta1"]
      
      if (step == 1) {
        h_sim[step, i] <- omega_i + alpha_i * resid_last[i]^2 + beta_i * h_last[i]
      } else {
        h_sim[step, i] <- omega_i + alpha_i * resid_sim[step-1, i]^2 + beta_i * h_sim[step-1, i]
      }
      
      # Generate shock
      shock_i <- rnorm(1, 0, sqrt(h_sim[step, i]))
      fcst_draws[d, step, i] <- mu[i] + shock_i
      resid_sim[step, i] <- shock_i
    }
  }
}

fcst_dates <- seq(index(Y_test)[1], by = "quarter", length.out = h)
fcst_xts <- xts(fcst_point, order.by = fcst_dates)

message("✓ Forecasts generated with GARCH volatility dynamics\n")

# Evaluation
message("Step 4: Forecast Evaluation...\n")

actual_inflation <- as.numeric(Y_test[1:h, 1])
metrics_garch <- compute_point_metrics(actual_inflation, fcst_point[, 1])
density_metrics_garch <- compute_density_metrics(actual_inflation, fcst_draws[, , 1])

message("--- TVP-VAR-GARCH Metrics (Inflation) ---")
print(round(metrics_garch, 4))
print(round(density_metrics_garch, 4))

# Visualization
message("\nStep 5: Visualizations...\n")

# Fan chart
fcst_quantiles <- apply(fcst_draws[, , 1], 2, quantile, probs = c(0.05, 0.25, 0.50, 0.75, 0.95))
fcst_quantiles <- t(fcst_quantiles)

p1 <- plot_fan_chart(
  Y_train[, 1], fcst_point[, 1], fcst_quantiles,
  "TVP-VAR-GARCH: Forecast with GARCH Conditional Volatility", "Inflation (%)"
)
print(p1)

# GARCH volatility forecast plot
df_vol <- data.frame(
  Date = fcst_dates,
  Volatility = sqrt(fcst_var[, 1]),  # Standard deviation
  Variable = "Inflation"
)

p2 <- ggplot(df_vol, aes(x = Date, y = Volatility)) +
  geom_line(color = "darkred", linewidth = 1) +
  geom_point(size = 2) +
  labs(
    title = "TVP-VAR-GARCH: Conditional Volatility Forecast",
    subtitle = "GARCH(1,1) implied forecast uncertainty",
    x = "Date",
    y = "Conditional Standard Deviation"
  ) +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

print(p2)

# Save
results_tvp_var_garch <- list(
  model_name = "TVP-VAR-GARCH",
  model_description = "TVP-VAR with GARCH(1,1) Conditional Heteroskedasticity",
  lag_order = p,
  forgetting_factor = lambda,
  garch_models = garch_fits,
  forecasts = list(
    point = fcst_xts,
    draws = fcst_draws,
    quantiles = fcst_quantiles,
    conditional_variance = fcst_var
  ),
  metrics = list(point = metrics_garch, density = density_metrics_garch),
  plots = list(fan_chart = p1, volatility = p2)
)

saveRDS(results_tvp_var_garch, "results_06_TVP_VAR_GARCH.rds")

message("\n", rep("=", 80))
message("✓ TVP-VAR-GARCH MODEL COMPLETE")
message("  Key Feature: GARCH volatility clustering + time-varying parameters")
message(rep("=", 80), "\n")

gc()
