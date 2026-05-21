#/*********************************************************************************************
# INTERNATIONAL TRAINING INSTITUTE (ITI)
# CENTRAL BANK OF NIGERIA 
# TRAINING ON
# APPLIED TIME SERIES MODE  & FORECASTING
# MAY 18 - 22, 2026
#**********************************************************************************************/


# /*********************************************************************************************
# R Scripts  Codes Prepared for Applied Time Series Modelling & Forecasting  (18-22, MAY 2026) 
# By Dr. Nafiu Bashir Abdussalam
# Monetary Policy Department, 
# Inflation Analysis & Forecast Office (IAFO),
# Central Bank of Nigeria,
# Abuja Head-Office


# My Contacts Details:
# NABASHIR@CBN.GOV.NG
# Ext: 18930
# +234 80 2035 9815/ +234 70 3788 0962
# nafiu_bashir13@yahoo.co.uk
# nafiu13bashir@gmail.com
# nafiu_bashir13@outlook.com
#
#
#
#
# Experts in:
#   1- Bayesian Econometrics
#   2- Data Science
#   3- Machine Learning
#   4- Deep Learning
#   5- Natural Language Processing
#   6- Time Series Analysis
#   7- Statistical Data Analysis
#   8- Frequentist Statistical Inference
#   9- Time Series Analysis
#   10- Data Story Telling & Communication

# My Core Technical Skills:

#        A. Programming Tools
#   1. Python 
#     a. Jupyter Notebooks
#  	  b. Google Colab
# 	  c. Visual Studio Code
# 	  d. PyCharm
# 	  e. Jupyter Lab
# 	  f. Kaggle
# 	  g. Cursor
# 	  h. AntiGravity
# 	  i. Ollama
# 	  j. Claude Code & Claude Cowork
# 	  k. Spyder
#	  
#   2. R & RStudio
#     a. Positron
# 	  b. Posit
#   3. MATLAB 
#     a. Iris
# 	  b. Dynare
#   4. Julia 
#  
#      B. Statistical/Econometric Tools
#  1. Stata
#  2. Eviews
#  3. Rats
#  4. Ox-metrics
#  
#     C. Additional Tools 
#  1. Microsoft Power BI
#  2. Tableau
#  3. Google Looker
#  4. SQL
#  5. Excel Packages (Power Query, Power View)
#  6. Canva
 
#*********************************************************************************************/ 

#/*********************************************************
# For any error observed in the code, i take full responsibility for the 
# error.
# However, you can improve on the codes.
# Thank you and ENJOY THE LEARNING PROCESS
#**********************************************************/





#/********************************************************************************************************
# Let's the Fun Begins
#*********************************************************************************************************/

# =============================================================================
# Lecture 4:  STATE-SPACE AND UNOBSERVED COMPONENTS MODELS (UCM)
# -----------------------------------------------------------------------------
# Topics covered:
#   * Trend-cycle-seasonal decomposition via state-space models
#   * Kalman filter basics
#   * Estimation in R using KFAS (and a base-R fallback)
#   * Point + interval + density + conditional/scenario forecasts
#   * Forecast evaluation (RMSFE, MSFE, BIAS, CRPS, LogS)
#   * Model selection by forecast performance
#
# Data:    Chaotic_Data.csv -- monthly inflation with all the "ugly" features
#          (this is exactly the kind of data UCM/state-space methods are
#          designed to handle, since they accommodate missing values, level
#          shifts, and time-varying volatility natively).
#
# Recent-development context:
#   - Helske (2017) JSS, KFAS package: exact diffuse initialization, multi-
#     variate exponential-family state-space models.
#   - Stock & Watson (2007) UC-SV model for inflation: extremely strong
#     benchmark; trend has stochastic volatility, cycle has stochastic
#     volatility, very few parameters.
#   - Hartl, Tschernig & Weber (2020) on FRACTIONAL trends in UCM for US
#     inflation, indicating that the unit-root assumption may be too strong.
#
# Required packages:
   install.packages(c(
     "readr", "dplyr", "lubridate", "forecast", "ggplot2", "scoringRules",
     "KFAS", "bsts"     # KFAS = state-space ML; bsts = Bayesian state-space
   ))
# =============================================================================

# -----------------------------------------------------------------------------
# 0. House-keeping
# -----------------------------------------------------------------------------
rm(list = ls())
options(scipen = 999)
set.seed(20251231L)

need_pkg <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE))
    stop(sprintf("Required package '%s' not installed. Run: install.packages('%s')",
                 pkg, pkg))
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}
want_pkg <- function(pkg) {
  ok <- requireNamespace(pkg, quietly = TRUE)
  if (ok) suppressPackageStartupMessages(library(pkg, character.only = TRUE))
  ok
}

need_pkg("readr"); need_pkg("dplyr"); need_pkg("lubridate")
need_pkg("forecast"); need_pkg("ggplot2")
HAVE_KFAS         <- want_pkg("KFAS")
HAVE_BSTS         <- want_pkg("bsts")
HAVE_SCORINGRULES <- want_pkg("scoringRules")

# -----------------------------------------------------------------------------
# 1. LOAD DATA
# -----------------------------------------------------------------------------
DATA_PATH <- file.path("data", "Chaotic_Data.csv")
if (!file.exists(DATA_PATH))
  stop("Run 00_Data_Simulation.R first.")
df       <- readr::read_csv(DATA_PATH, show_col_types = FALSE)
df$Date  <- as.Date(df$Date)

start_yr <- as.integer(format(min(df$Date), "%Y"))
start_mo <- as.integer(format(min(df$Date), "%m"))
y_full   <- ts(df$Inflation, start = c(start_yr, start_mo), frequency = 12)

# State-space methods natively handle NAs in the response, so we PASS THROUGH
# the missing values rather than imputing first. This is one of the major
# advantages of UCM relative to ARIMA.

# -----------------------------------------------------------------------------
# 2. TRAIN / TEST SPLIT
# -----------------------------------------------------------------------------
H_TEST <- 24
n      <- length(y_full)
y_tr   <- subset(y_full, end   = n - H_TEST)
y_te   <- subset(y_full, start = n - H_TEST + 1)
cat(sprintf("Train: %d obs (NAs = %d) Test: %d obs (NAs = %d)\n",
            length(y_tr), sum(is.na(y_tr)),
            length(y_te), sum(is.na(y_te))))

# -----------------------------------------------------------------------------
# 3. MODEL 1 -- LOCAL LEVEL (a.k.a. random walk + noise)
# -----------------------------------------------------------------------------
# Observation: y_t   = mu_t + epsilon_t,    epsilon_t ~ N(0, H)
# State:       mu_t  = mu_{t-1} + eta_t,      eta_t ~ N(0, Q)
# Two unknown variances, H and Q.  This is the workhorse local-level model.
# The KEY object is the signal-to-noise ratio Q / H.
#
# We provide TWO implementations:
#   (a) KFAS-based fit (preferred when KFAS is installed)
#   (b) A bespoke Kalman filter written by hand using base R (fallback) --
#       useful for teaching the mechanics.

# (a) KFAS local level
fit_local_level_kfas <- NULL
if (HAVE_KFAS) {
  ll_model <- KFAS::SSModel(y_tr ~ SSMtrend(degree = 1,
                                           Q = list(matrix(NA))),
                            H = matrix(NA))
  fit_local_level_kfas <- KFAS::fitSSM(ll_model, inits = c(0, 0), method = "BFGS")
  cat("\nKFAS local level: variance estimates (H, Q):\n")
  print(c(H = exp(fit_local_level_kfas$optim.out$par[1])^2,
          Q = exp(fit_local_level_kfas$optim.out$par[2])^2))
}

# (b) Hand-coded Kalman filter (always available)
# This is included for teaching purposes; the math is fully exposed.
local_level_loglik <- function(par, y) {
  H <- exp(par[1])^2                                          # observation variance
  Q <- exp(par[2])^2                                          # state innovation variance
  n <- length(y)
  # Diffuse initialization: a1 = 0, P1 = 1e6 (very large)
  mu_pred <- 0
  P_pred  <- 1e6
  ll      <- 0
  for (t in seq_len(n)) {
    if (is.na(y[t])) {                                        # missing observation
      # Skip the update step; just propagate the state
      mu_filt <- mu_pred
      P_filt  <- P_pred
    } else {
      v   <- y[t] - mu_pred                                  # innovation
      F_v <- P_pred + H                                      # innovation variance
      K   <- P_pred / F_v                                    # Kalman gain
      mu_filt <- mu_pred + K * v                             # filtered state
      P_filt  <- P_pred * (1 - K)                            # filtered variance
      ll      <- ll - 0.5 * (log(2 * pi * F_v) + v^2 / F_v)  # contribution
    }
    # State propagation
    mu_pred <- mu_filt
    P_pred  <- P_filt + Q
  }
  return(-ll)                                                # NEGATIVE log-likelihood
}

fit_ll_man <- optim(par = c(0, 0), fn = local_level_loglik, y = as.numeric(y_tr),
                    method = "BFGS", hessian = FALSE)
sd_obs_man   <- exp(fit_ll_man$par[1])
sd_state_man <- exp(fit_ll_man$par[2])
cat(sprintf("\nHand-coded local level: sd(obs) = %.3f, sd(state) = %.3f\n",
            sd_obs_man, sd_state_man))

# -----------------------------------------------------------------------------
# 4. MODEL 2 -- LOCAL LINEAR TREND  (level + slope)
# -----------------------------------------------------------------------------
# Observation: y_t = mu_t + epsilon_t
# State:       mu_t = mu_{t-1} + nu_{t-1} + eta1_t   (level)
#              nu_t = nu_{t-1} + eta2_t              (slope)
fit_lt <- NULL
if (HAVE_KFAS) {
  lt_model <- KFAS::SSModel(y_tr ~ SSMtrend(degree = 2,
                                           Q = list(matrix(NA), matrix(NA))),
                            H = matrix(NA))
  fit_lt <- KFAS::fitSSM(lt_model, inits = c(0, 0, 0), method = "BFGS")
  cat("\nLocal Linear Trend variance estimates (H, Q_level, Q_slope):\n")
  print(exp(fit_lt$optim.out$par)^2)
}

# -----------------------------------------------------------------------------
# 5. MODEL 3 -- LOCAL LINEAR TREND + SEASONAL
# -----------------------------------------------------------------------------
# This is the "Basic Structural Model" (BSM) of Harvey (1989).
# Observation: y_t = mu_t + gamma_t + epsilon_t
# Trend:       mu_t = mu_{t-1} + nu_{t-1} + eta1_t
# Slope:       nu_t = nu_{t-1} + eta2_t
# Seasonal:    sum_{j=0}^{s-1} gamma_{t-j} = omega_t  (s = 12 for monthly)
fit_bsm <- NULL
if (HAVE_KFAS) {
  bsm_model <- KFAS::SSModel(
    y_tr ~ SSMtrend(degree = 2,
                    Q = list(matrix(NA), matrix(NA))) +
           SSMseasonal(period = 12, sea.type = "dummy", Q = NA),
    H = matrix(NA))
  fit_bsm <- KFAS::fitSSM(bsm_model, inits = c(0, 0, 0, 0),
                          method = "BFGS")
  cat("\nBSM variance estimates (H, Q_lvl, Q_slp, Q_seas):\n")
  print(exp(fit_bsm$optim.out$par)^2)
}

# -----------------------------------------------------------------------------
# 6. EXTRACT TREND-CYCLE-SEASONAL COMPONENTS (KFS)
# -----------------------------------------------------------------------------
if (HAVE_KFAS && !is.null(fit_bsm)) {
  out_smooth <- KFAS::KFS(fit_bsm$model)
  smoothed   <- as.matrix(out_smooth$alphahat)               # smoothed states
  cat("\nSmoothed state names:\n"); print(colnames(smoothed))

  # Plot the decomposition
  comp_df <- data.frame(
    Date     = df$Date[seq_len(length(y_tr))],
    Observed = as.numeric(y_tr),
    Trend    = smoothed[, "level"],
    Slope    = smoothed[, "slope"],
    Seasonal = smoothed[, "sea_dummy1"]
  )
  comp_long <- tidyr::pivot_longer(comp_df, -Date, names_to = "component",
                                   values_to = "value") |>
    suppressWarnings()
  print(ggplot(comp_long, aes(x = Date, y = value)) +
          geom_line(colour = "steelblue") +
          facet_wrap(~ component, scales = "free_y", ncol = 1) +
          labs(title = "BSM trend-slope-seasonal decomposition",
               y = NULL, x = NULL) +
          theme_minimal(base_size = 11))
}

# -----------------------------------------------------------------------------
# 7. POINT + INTERVAL + DENSITY FORECASTS
# -----------------------------------------------------------------------------
H_TEST <- length(y_te)
N_DRAWS <- 5000

# Helper to build forecast matrices (rows = horizon, cols = MC draws)
forecast_kfas <- function(fit, h, n_draws, model_obj = NULL) {
  # KFAS uses predict.SSModel on a NEW model with NA observations. Easier
  # path: simulate from the fitted state-space model.
  if (is.null(model_obj)) model_obj <- fit$model
  sim <- KFAS::simulateSSM(model_obj, type = "observations",
                            nsim = n_draws, conditional = TRUE)
  # sim is array (length(y), 1, n_draws); we need only the future values.
  # Cleaner approach: re-build the model with NAs appended and forecast.
  # Use KFAS::predict for analytical mean + intervals.
  pr <- KFAS::predict(model_obj, n.ahead = h, interval = "prediction",
                      level = 0.95, se.fit = TRUE)
  # KFAS returns a ts/matrix; extract
  pr_mat <- as.matrix(pr)
  list(mean   = pr_mat[, "fit"],
       lower  = pr_mat[, "lwr"],
       upper  = pr_mat[, "upr"],
       sd     = (pr_mat[, "upr"] - pr_mat[, "fit"]) / qnorm(0.975))
}

# Forecasts from KFAS (if available); fallbacks to a simple ETS otherwise.
mods_eval <- list()
fc_eval   <- list()
sims_eval <- list()

if (HAVE_KFAS) {
  # Refit each model on training data only (fitted models above are
  # already on y_tr). For prediction we extend the model with H_TEST NAs.
  if (!is.null(fit_local_level_kfas)) {
    # Build extended model with H_TEST extra NA observations
    y_ext_ll <- c(as.numeric(y_tr), rep(NA, H_TEST))
    ext_mod_ll <- KFAS::SSModel(y_ext_ll ~ SSMtrend(degree = 1,
                                           Q = list(matrix(fit_local_level_kfas$model$Q))),
                                H = matrix(fit_local_level_kfas$model$H))
    out_ll <- KFAS::KFS(ext_mod_ll, smoothing = c("state","mean","disturbance"))
    # Mean forecast = m'_{n+h|n}; SD from V_mu
    pred_idx <- (length(y_tr) + 1):length(y_ext_ll)
    fc_mean  <- as.numeric(out_ll$muhat[pred_idx])
    # Variance of one-step-ahead mean = V_mu
    fc_var   <- as.numeric(out_ll$V_mu[pred_idx])
    fc_sd    <- sqrt(pmax(fc_var, 1e-8))
    # Build N_DRAWS draws assuming Gaussian predictive (ML-based)
    sim_mat <- replicate(N_DRAWS, rnorm(H_TEST, mean = fc_mean, sd = fc_sd))

    mods_eval[["KFAS_LocalLevel"]] <- list(mean = fc_mean, sd = fc_sd)
    sims_eval[["KFAS_LocalLevel"]] <- sim_mat
  }

  if (!is.null(fit_bsm)) {
    y_ext_bsm <- c(as.numeric(y_tr), rep(NA, H_TEST))
    ext_mod_bsm <- KFAS::SSModel(
      y_ext_bsm ~ SSMtrend(degree = 2,
                            Q = list(matrix(fit_bsm$model$Q[1, 1, 1]),
                                     matrix(fit_bsm$model$Q[2, 2, 1]))) +
                  SSMseasonal(period = 12, sea.type = "dummy",
                              Q = fit_bsm$model$Q[3, 3, 1]),
      H = matrix(fit_bsm$model$H))
    out_bsm <- KFAS::KFS(ext_mod_bsm, smoothing = c("state","mean","disturbance"))
    pred_idx <- (length(y_tr) + 1):length(y_ext_bsm)
    fc_mean  <- as.numeric(out_bsm$muhat[pred_idx])
    fc_var   <- as.numeric(out_bsm$V_mu[pred_idx])
    fc_sd    <- sqrt(pmax(fc_var, 1e-8))
    sim_mat  <- replicate(N_DRAWS, rnorm(H_TEST, mean = fc_mean, sd = fc_sd))

    mods_eval[["KFAS_BSM"]] <- list(mean = fc_mean, sd = fc_sd)
    sims_eval[["KFAS_BSM"]] <- sim_mat
  }
}

# Always include an ETS benchmark for comparison (uses imputed series since
# ets() does not natively handle missing values mid-sample).
y_tr_imputed <- forecast::na.interp(y_tr)
fit_ets   <- forecast::ets(y_tr_imputed)
fc_ets    <- forecast::forecast(fit_ets, h = H_TEST, level = 95)
fc_ets_mean<- as.numeric(fc_ets$mean)
fc_ets_sd  <- (as.numeric(fc_ets$upper[, 1]) - fc_ets_mean) / qnorm(0.975)
sim_ets    <- replicate(N_DRAWS, rnorm(H_TEST, mean = fc_ets_mean, sd = fc_ets_sd))

mods_eval[["ETS_benchmark"]] <- list(mean = fc_ets_mean, sd = fc_ets_sd)
sims_eval[["ETS_benchmark"]] <- sim_ets

# Also add an ARIMA benchmark for completeness (auto.arima handles seasonality)
fit_arima_b <- forecast::auto.arima(y_tr_imputed, seasonal = TRUE,
                                    stepwise = TRUE, approximation = TRUE,
                                    ic = "bic")
fc_arima_b  <- forecast::forecast(fit_arima_b, h = H_TEST, level = 95)
fc_ar_mean  <- as.numeric(fc_arima_b$mean)
fc_ar_sd    <- (as.numeric(fc_arima_b$upper[, 1]) - fc_ar_mean) / qnorm(0.975)
sim_ar      <- replicate(N_DRAWS, rnorm(H_TEST, mean = fc_ar_mean, sd = fc_ar_sd))
mods_eval[["ARIMA_benchmark"]] <- list(mean = fc_ar_mean, sd = fc_ar_sd)
sims_eval[["ARIMA_benchmark"]] <- sim_ar

# -----------------------------------------------------------------------------
# 8. CONDITIONAL FORECAST / SCENARIO
# -----------------------------------------------------------------------------
# For state-space models, conditional forecasts are easy: pin the level state
# to a known value at horizon h, propagate the rest. We illustrate this using
# the BSM model and the assumption that the LEVEL component reverts to a
# user-specified target by horizon h = 12.
if (HAVE_KFAS && !is.null(fit_bsm) && "KFAS_BSM" %in% names(mods_eval)) {
  bsm_mean <- mods_eval[["KFAS_BSM"]]$mean
  bsm_sd   <- mods_eval[["KFAS_BSM"]]$sd

  # Scenario A: linear glide path of level to 5% by month 12
  glide_A <- seq(from = bsm_mean[1], to = 5.0, length.out = 12)
  glide_A <- c(glide_A, rep(5.0, H_TEST - 12))
  sim_A   <- replicate(N_DRAWS, rnorm(H_TEST, mean = glide_A, sd = bsm_sd))

  # Scenario B: shock of +5 at h=6 only, then back to baseline
  shock_B <- bsm_mean
  shock_B[6] <- shock_B[6] + 5
  sim_B   <- replicate(N_DRAWS, rnorm(H_TEST, mean = shock_B, sd = bsm_sd))

  qA <- data.frame(h = 1:H_TEST, med = apply(sim_A, 1, median),
                    lo  = apply(sim_A, 1, quantile, 0.10),
                    hi  = apply(sim_A, 1, quantile, 0.90),
                    Scenario = "A: Glide to 5% by m12")
  qB <- data.frame(h = 1:H_TEST, med = apply(sim_B, 1, median),
                    lo  = apply(sim_B, 1, quantile, 0.10),
                    hi  = apply(sim_B, 1, quantile, 0.90),
                    Scenario = "B: +5 shock at m6")
  qC <- data.frame(h = 1:H_TEST, med = bsm_mean,
                    lo  = bsm_mean - 1.28 * bsm_sd,
                    hi  = bsm_mean + 1.28 * bsm_sd,
                    Scenario = "C: Baseline")

  print(ggplot(rbind(qA, qB, qC),
               aes(x = h, y = med, ymin = lo, ymax = hi,
                   fill = Scenario, colour = Scenario)) +
          geom_ribbon(alpha = 0.20, colour = NA) +
          geom_line(linewidth = 0.7) +
          labs(title = "BSM conditional/scenario forecasts",
               y = "Inflation (%)", x = "Forecast horizon (months)") +
          theme_minimal(base_size = 11))
}

# -----------------------------------------------------------------------------
# 9. FORECAST EVALUATION
# -----------------------------------------------------------------------------
y_te_vec <- as.numeric(y_te)

# Drop test-period missings before evaluation
keep <- !is.na(y_te_vec)
if (sum(!keep) > 0) cat(sprintf("Dropping %d missing test obs\n", sum(!keep)))

# Point evaluation
point_eval <- function(fc_mean, y_actual) {
  err <- y_actual - fc_mean
  c(MSFE  = mean(err^2),
    RMSFE = sqrt(mean(err^2)),
    MAFE  = mean(abs(err)),
    BIAS  = mean(err))
}
point_tbl <- t(sapply(mods_eval,
                      function(m) point_eval(m$mean[keep], y_te_vec[keep])))
cat("\nPoint-forecast evaluation:\n"); print(round(point_tbl, 4))

# Density evaluation
dens_eval_manual <- function(y_obs, sim_mat) {
  n <- length(y_obs); stopifnot(nrow(sim_mat) == n)
  crps <- numeric(n); logs <- numeric(n)
  for (i in seq_len(n)) {
    s <- sim_mat[i, ]
    crps[i] <- mean(abs(s - y_obs[i])) - 0.5 * mean(abs(outer(s, s, "-")))
    bw_i    <- max(bw.nrd(s), 1e-6)
    logs[i] <- -log(mean(dnorm(y_obs[i], mean = s, sd = bw_i)))
  }
  list(CRPS = crps, LogS = logs)
}

dens_tbl <- data.frame(model = names(sims_eval),
                       mean_CRPS = NA_real_, mean_LogS = NA_real_)
for (i in seq_along(sims_eval)) {
  M <- sims_eval[[i]][keep, , drop = FALSE]
  if (HAVE_SCORINGRULES) {
    crps_i <- scoringRules::crps_sample(y = y_te_vec[keep], dat = M)
    logs_i <- scoringRules::logs_sample(y = y_te_vec[keep], dat = M)
  } else {
    out_i  <- dens_eval_manual(y_te_vec[keep], M)
    crps_i <- out_i$CRPS; logs_i <- out_i$LogS
  }
  dens_tbl$mean_CRPS[i] <- mean(crps_i)
  dens_tbl$mean_LogS[i] <- mean(logs_i)
}
dens_tbl_sorted <- dens_tbl[order(dens_tbl$mean_CRPS), ]
dens_tbl_sorted$mean_CRPS <- round(dens_tbl_sorted$mean_CRPS, 4)
dens_tbl_sorted$mean_LogS <- round(dens_tbl_sorted$mean_LogS, 4)
cat("\nDensity-forecast evaluation:\n"); print(dens_tbl_sorted)

# -----------------------------------------------------------------------------
# 10. MODEL SELECTION
# -----------------------------------------------------------------------------
combine_tbl <- data.frame(
  model     = rownames(point_tbl),
  RMSFE     = point_tbl[, "RMSFE"],
  BIAS      = point_tbl[, "BIAS"],
  mean_CRPS = dens_tbl$mean_CRPS[match(rownames(point_tbl), dens_tbl$model)],
  mean_LogS = dens_tbl$mean_LogS[match(rownames(point_tbl), dens_tbl$model)]
)
combine_tbl$rank_RMSFE <- rank(combine_tbl$RMSFE)
combine_tbl$rank_CRPS  <- rank(combine_tbl$mean_CRPS)
combine_tbl$avg_rank   <- (combine_tbl$rank_RMSFE + combine_tbl$rank_CRPS) / 2
cat("\nFINAL MODEL RANKING:\n"); print(combine_tbl[order(combine_tbl$avg_rank), ])

# -----------------------------------------------------------------------------
# 11. KEY TAKEAWAYS
# -----------------------------------------------------------------------------
cat("
================================================================
  LECTURE 4 -- KEY TAKEAWAYS
  1. State-space models handle MISSING DATA NATIVELY.
  2. The local-level model is the simplest (random walk + noise);
     the BSM (level + slope + seasonal) is the workhorse.
  3. KFAS is the gold-standard R package for ML-based state-space
     estimation (Helske 2017 JSS).
  4. For BAYESIAN state-space, use the bsts package.
  5. State-space models naturally produce GAUSSIAN density
     forecasts, but tail-thickness can be added with stochastic
     volatility (Stock & Watson 2007 UC-SV).
  6. Conditional forecasting in state-space is mechanical: pin
     selected states to chosen values, propagate the rest.
================================================================
")
