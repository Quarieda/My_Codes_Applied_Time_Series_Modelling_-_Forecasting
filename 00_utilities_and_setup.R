################################################################################
# INFLATION FORECASTING TRAINING: UTILITIES AND SETUP
# Modern Time Series Econometrics for Inflation Forecasting
# R Version: 4.6.0
# Author: Nafiu B.A. (PhD)
# Date: May 2026
################################################################################

# ==============================================================================
# SECTION 1: PACKAGE MANAGEMENT
# ==============================================================================

# Function to install and load packages efficiently
need_pkg <- function(pkg) {
  # Check if package is installed
  if (!requireNamespace(pkg, quietly = TRUE)) {
    message(paste("Installing package:", pkg))
    install.packages(pkg, dependencies = TRUE, repos = "https://cran.r-project.org")
  }
  # Load package
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
  message(paste("✓ Loaded:", pkg))
}

# Function to optionally load packages (don't fail if unavailable)
want_pkg <- function(pkg) {
  if (requireNamespace(pkg, quietly = TRUE)) {
    suppressPackageStartupMessages(library(pkg, character.only = TRUE))
    message(paste("✓ Loaded:", pkg))
    return(TRUE)
  } else {
    message(paste("⚠ Optional package not available:", pkg))
    return(FALSE)
  }
}

# Essential packages for all models
message("\n=== Installing/Loading Essential Packages ===\n")
need_pkg("tidyverse")       # Data manipulation and visualization
need_pkg("forecast")        # Forecasting utilities
need_pkg("vars")            # Vector Autoregression models
need_pkg("scoringRules")    # Density forecast evaluation
need_pkg("parallel")        # Parallel computing
need_pkg("zoo")             # Time series objects
need_pkg("xts")             # Extended time series
need_pkg("lubridate")       # Date handling

# Bayesian VAR packages
message("\n=== Installing/Loading Bayesian VAR Packages ===\n")
need_pkg("bsvars")          # Bayesian SVARs with stochastic volatility
need_pkg("stochvol")        # Stochastic volatility estimation
want_pkg("bayesianVARs")    # Modern hierarchical Bayesian VARs
want_pkg("BVAR")            # Additional Bayesian VAR tools

# Additional modeling packages
message("\n=== Installing/Loading Additional Packages ===\n")
need_pkg("mvtnorm")         # Multivariate normal distribution
need_pkg("Matrix")          # Sparse and dense matrix operations
need_pkg("coda")            # MCMC diagnostics
need_pkg("MCMCpack")        # MCMC utilities
want_pkg("GIGrvg")          # Generalized Inverse Gaussian random variables

# Visualization
message("\n=== Installing/Loading Visualization Packages ===\n")
need_pkg("ggplot2")         # Graphics
need_pkg("gridExtra")       # Multiple plots
need_pkg("scales")          # Scale functions for ggplot2
need_pkg("RColorBrewer")    # Color palettes

# ==============================================================================
# SECTION 2: GLOBAL SETTINGS
# ==============================================================================

# Set random seed for reproducibility
set.seed(20260518)

# Graphics settings
theme_set(theme_minimal(base_size = 12))

# Parallel processing setup
n_cores <- max(1, parallel::detectCores() - 1)
message(paste("\n✓ Detected", n_cores, "cores available for parallel processing\n"))

# Suppress startup messages
options(warn = -1)  # Temporarily suppress warnings during setup

# ==============================================================================
# SECTION 3: DATA SIMULATION FUNCTION
# ==============================================================================

#' Generate Synthetic Macroeconomic Data for Inflation Forecasting
#' 
#' Creates realistic quarterly macroeconomic time series with:
#' - Inflation (with time-varying volatility)
#' - Output gap
#' - Interest rate
#' - Exchange rate (optional)
#' 
#' @param n_obs Number of observations (default: 120 = 30 years quarterly)
#' @param n_vars Number of variables (default: 3)
#' @param include_breaks Logical; include structural breaks (default: TRUE)
#' @param sv_type Stochastic volatility type: "constant", "sv", "garch"
#' @return xts object with simulated data
generate_macro_data <- function(n_obs = 120, 
                               n_vars = 3,
                               include_breaks = TRUE,
                               sv_type = "sv") {
  
  # Initialize data matrix
  Y <- matrix(0, nrow = n_obs, ncol = n_vars)
  
  # Generate stochastic volatility process
  if (sv_type == "constant") {
    log_vol <- rep(log(0.5), n_obs)
  } else if (sv_type == "sv") {
    # Random walk stochastic volatility
    log_vol <- cumsum(rnorm(n_obs, 0, 0.1)) + log(0.5)
  } else if (sv_type == "garch") {
    # GARCH(1,1)-like volatility
    h <- rep(0.25, n_obs)
    for (t in 2:n_obs) {
      eps_sq <- rnorm(1)^2
      h[t] <- 0.05 + 0.85 * h[t-1] + 0.10 * eps_sq
    }
    log_vol <- log(sqrt(h))
  }
  
  vol <- exp(log_vol)
  
  # True VAR parameters (time-varying if breaks included)
  A <- array(0, dim = c(n_vars, n_vars, n_obs))
  
  # Base parameters
  A_base <- matrix(c(
    0.7,  0.1, -0.05,   # Inflation persistence, output gap effect, interest rate effect
    0.2,  0.5,  0.0,    # Output gap: inflation effect, persistence, no interest rate effect
    0.5,  0.3,  0.6     # Interest rate: Taylor rule components
  ), n_vars, n_vars, byrow = TRUE)
  
  # Apply structural break if requested
  if (include_breaks) {
    break_point <- floor(n_obs * 0.6)  # Break at 60% of sample
    for (t in 1:n_obs) {
      if (t <= break_point) {
        A[,,t] <- A_base
      } else {
        # Parameter shift after break
        A[,,t] <- A_base * matrix(c(
          0.9, 1.2, 0.8,
          1.1, 0.9, 1.0,
          0.8, 1.1, 0.95
        ), n_vars, n_vars, byrow = TRUE)
      }
    }
  } else {
    for (t in 1:n_obs) {
      A[,,t] <- A_base
    }
  }
  
  # Generate data
  for (t in 2:n_obs) {
    eps <- rnorm(n_vars) * vol[t]
    Y[t, ] <- A[,,t] %*% Y[t-1, ] + eps
  }
  
  # Create column names
  if (n_vars == 3) {
    colnames(Y) <- c("Inflation", "Output_Gap", "Interest_Rate")
  } else if (n_vars == 4) {
    colnames(Y) <- c("Inflation", "Output_Gap", "Interest_Rate", "Exchange_Rate")
  } else {
    colnames(Y) <- paste0("Var", 1:n_vars)
  }
  
  # Create quarterly dates
  start_date <- as.Date("1990-01-01")
  dates <- seq(start_date, by = "quarter", length.out = n_obs)
  
  # Convert to xts object
  Y_xts <- xts(Y, order.by = dates)
  
  return(Y_xts)
}

# ==============================================================================
# SECTION 4: FORECAST EVALUATION FUNCTIONS
# ==============================================================================

#' Compute Point Forecast Evaluation Metrics
#' 
#' Calculates MSFE, RMSFE, MAE, and BIAS for point forecasts
#' 
#' @param actual Vector of actual values
#' @param forecast Vector of forecasted values
#' @return Named vector of metrics
compute_point_metrics <- function(actual, forecast) {
  
  # Remove NA values
  valid_idx <- !is.na(actual) & !is.na(forecast)
  actual <- actual[valid_idx]
  forecast <- forecast[valid_idx]
  
  # Forecast errors
  errors <- actual - forecast
  
  # Mean Squared Forecast Error
  MSFE <- mean(errors^2)
  
  # Root Mean Squared Forecast Error
  RMSFE <- sqrt(MSFE)
  
  # Mean Absolute Error
  MAE <- mean(abs(errors))
  
  # Bias (mean forecast error)
  BIAS <- mean(errors)
  
  # Mean Absolute Percentage Error (handle zeros)
  MAPE <- mean(abs(errors / (actual + 1e-10)) * 100)
  
  return(c(MSFE = MSFE, RMSFE = RMSFE, MAE = MAE, 
           BIAS = BIAS, MAPE = MAPE))
}

#' Compute Density Forecast Evaluation Metrics
#' 
#' Calculates Log Predictive Score (LPS) and CRPS for density forecasts
#' 
#' @param actual Vector of actual values
#' @param forecast_draws Matrix of forecast draws (draws × time)
#' @return Named vector with LPS and CRPS
compute_density_metrics <- function(actual, forecast_draws) {
  
  n_time <- length(actual)
  
  # Initialize storage
  lps_vec <- numeric(n_time)
  crps_vec <- numeric(n_time)
  
  for (t in 1:n_time) {
    if (!is.na(actual[t])) {
      # Extract forecast distribution for time t
      if (is.matrix(forecast_draws)) {
        f_draws <- forecast_draws[, t]
      } else {
        f_draws <- forecast_draws[t]
      }
      
      # Remove NAs
      f_draws <- f_draws[!is.na(f_draws)]
      
      if (length(f_draws) > 10) {  # Need sufficient draws
        
        # Log Predictive Score (higher is better)
        # Estimate density at actual value using kernel density
        dens <- density(f_draws, n = 512)
        lps_vec[t] <- log(approx(dens$x, dens$y, xout = actual[t])$y + 1e-10)
        
        # Continuous Ranked Probability Score (lower is better)
        # Using scoringRules package
        crps_vec[t] <- scoringRules::crps_sample(y = actual[t], dat = f_draws)
      } else {
        lps_vec[t] <- NA
        crps_vec[t] <- NA
      }
    }
  }
  
  # Average over non-NA values
  LPS <- mean(lps_vec, na.rm = TRUE)
  CRPS <- mean(crps_vec, na.rm = TRUE)
  
  return(c(LPS = LPS, CRPS = CRPS))
}

#' Diebold-Mariano Test for Forecast Comparison
#' 
#' Tests if two forecasts have significantly different accuracy
#' 
#' @param actual Vector of actual values
#' @param forecast1 First forecast
#' @param forecast2 Second forecast
#' @param loss_type Loss function: "MSE" or "MAE"
#' @return DM test statistic and p-value
dm_test <- function(actual, forecast1, forecast2, loss_type = "MSE") {
  
  # Compute loss differential
  if (loss_type == "MSE") {
    d <- (actual - forecast1)^2 - (actual - forecast2)^2
  } else {
    d <- abs(actual - forecast1) - abs(actual - forecast2)
  }
  
  # Remove NAs
  d <- d[!is.na(d)]
  n <- length(d)
  
  # Mean of loss differential
  d_bar <- mean(d)
  
  # Long-run variance (Newey-West with automatic lag selection)
  h <- floor(4 * (n/100)^(2/9))  # Andrews (1991) rule of thumb
  
  gamma_0 <- var(d)
  gamma_sum <- 0
  
  if (h > 0) {
    for (j in 1:h) {
      if (j < n) {
        gamma_j <- cov(d[1:(n-j)], d[(1+j):n])
        weight <- 1 - j/(h+1)  # Bartlett kernel
        gamma_sum <- gamma_sum + 2 * weight * gamma_j
      }
    }
  }
  
  LRV <- gamma_0 + gamma_sum
  
  # DM statistic
  DM_stat <- d_bar / sqrt(LRV / n)
  
  # Two-sided p-value
  p_value <- 2 * pnorm(-abs(DM_stat))
  
  return(list(
    statistic = DM_stat,
    p_value = p_value,
    mean_diff = d_bar,
    interpretation = ifelse(p_value < 0.05, 
                           "Forecasts differ significantly at 5% level",
                           "No significant difference between forecasts")
  ))
}

# ==============================================================================
# SECTION 5: VISUALIZATION FUNCTIONS
# ==============================================================================

#' Plot Forecast with Fan Chart
#' 
#' Creates professional fan chart for forecasts with uncertainty bands
#' 
#' @param actual xts object with actual data
#' @param forecast_mean Vector of point forecasts
#' @param forecast_quantiles Matrix with quantiles (columns: quantiles, rows: time)
#' @param title Plot title
#' @param var_name Variable name for y-axis
plot_fan_chart <- function(actual, forecast_mean, forecast_quantiles,
                          title = "Forecast Fan Chart", 
                          var_name = "Inflation") {
  
  # Prepare data
  n_hist <- length(actual)
  n_fore <- length(forecast_mean)
  
  # Create time indices
  time_hist <- index(actual)
  last_date <- time_hist[n_hist]
  time_fore <- seq(last_date, by = "quarter", length.out = n_fore + 1)[-1]
  
  # Combine for plotting
  df_actual <- data.frame(
    Date = time_hist,
    Value = as.numeric(actual),
    Type = "Actual"
  )
  
  df_forecast <- data.frame(
    Date = time_fore,
    Value = forecast_mean,
    Type = "Forecast"
  )
  
  # Create plot
  p <- ggplot() +
    # Historical data
    geom_line(data = df_actual, aes(x = Date, y = Value), 
             color = "black", linewidth = 0.8) +
    # Point forecast
    geom_line(data = df_forecast, aes(x = Date, y = Value), 
             color = "blue", linewidth = 0.8, linetype = "dashed") +
    # Add uncertainty bands if provided
    labs(
      title = title,
      x = "Date",
      y = var_name
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      panel.grid.minor = element_blank()
    )
  
  # Add quantile bands if available
  if (!is.null(forecast_quantiles) && ncol(forecast_quantiles) >= 5) {
    df_bands <- data.frame(
      Date = time_fore,
      q05 = forecast_quantiles[, 1],
      q25 = forecast_quantiles[, 2],
      q50 = forecast_quantiles[, 3],
      q75 = forecast_quantiles[, 4],
      q95 = forecast_quantiles[, 5]
    )
    
    p <- p +
      geom_ribbon(data = df_bands, aes(x = Date, ymin = q05, ymax = q95),
                 fill = "lightblue", alpha = 0.3) +
      geom_ribbon(data = df_bands, aes(x = Date, ymin = q25, ymax = q75),
                 fill = "lightblue", alpha = 0.5)
  }
  
  return(p)
}

#' Plot Model Comparison
#' 
#' Creates comparison plot of forecast metrics across models
#' 
#' @param metrics_list List of metric vectors from different models
#' @param metric_name Name of metric to plot
plot_model_comparison <- function(metrics_list, metric_name = "RMSFE") {
  
  # Extract metric
  metric_values <- sapply(metrics_list, function(x) x[metric_name])
  model_names <- names(metrics_list)
  
  df <- data.frame(
    Model = factor(model_names, levels = model_names),
    Value = metric_values
  )
  
  # Create bar plot
  p <- ggplot(df, aes(x = Model, y = Value, fill = Model)) +
    geom_bar(stat = "identity", width = 0.7) +
    geom_text(aes(label = round(Value, 3)), 
             vjust = -0.5, size = 3.5) +
    labs(
      title = paste("Model Comparison:", metric_name),
      x = "Model",
      y = metric_name
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      legend.position = "none",
      axis.text.x = element_text(angle = 45, hjust = 1)
    ) +
    scale_fill_brewer(palette = "Set2")
  
  return(p)
}

# ==============================================================================
# SECTION 6: UTILITY FUNCTIONS
# ==============================================================================

#' Create Train-Test Split
#' 
#' Splits time series data into training and testing sets
#' 
#' @param data xts object
#' @param test_size Number of periods for testing
#' @return List with train and test datasets
create_train_test <- function(data, test_size = 12) {
  
  n <- nrow(data)
  train_end <- n - test_size
  
  train <- data[1:train_end, ]
  test <- data[(train_end + 1):n, ]
  
  return(list(
    train = train,
    test = test,
    train_idx = 1:train_end,
    test_idx = (train_end + 1):n
  ))
}

#' Compute Effective Sample Size for MCMC
#' 
#' Calculates effective sample size accounting for autocorrelation
#' 
#' @param chain MCMC chain (vector or matrix)
#' @return Effective sample size
effective_sample_size <- function(chain) {
  
  if (is.matrix(chain)) {
    ess <- apply(chain, 2, function(x) {
      coda::effectiveSize(as.mcmc(x))
    })
    return(mean(ess))
  } else {
    return(coda::effectiveSize(as.mcmc(chain)))
  }
}

# ==============================================================================
# SECTION 7: COMPLETION MESSAGE
# ==============================================================================

message("\n" , rep("=", 80), "\n")
message("✓ UTILITIES AND SETUP COMPLETE")
message("\n")
message("All packages loaded successfully!")
message("Helper functions defined:")
message("  • generate_macro_data() - Simulate macroeconomic data")
message("  • compute_point_metrics() - Point forecast evaluation")
message("  • compute_density_metrics() - Density forecast evaluation")
message("  • dm_test() - Diebold-Mariano test")
message("  • plot_fan_chart() - Visualization")
message("  • create_train_test() - Data splitting")
message("\n")
message("Random seed set to: 20260518")
message("Parallel cores available: ", n_cores)
message("\n", rep("=", 80), "\n")

# Restore warnings
options(warn = 0)
