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
# Lecture 6:  MARKOV-SWITCHING AR (MS-AR) MODELS
# -----------------------------------------------------------------------------
# Topics covered:
#   * Regime switching in inflation dynamics
#   * EM-based estimation (Hamilton 1989) and Hamilton/Kim filter+smoother
#   * Example: high vs. low inflation regimes
#   * Point + interval + density + conditional/scenario forecasts
#   * Forecast evaluation (RMSFE, MSFE, BIAS, CRPS, LogS)
#   * Model selection by forecast performance
#
# Data:    Chaotic_Data.csv (its three regimes -- low/crisis/high inflation
#          -- make it ideal for an MS-AR model).
#
# Recent-development context:
#   - Hamilton (1989) Econometrica -- the foundational MS-AR paper.
#   - Kim (1994) JE -- the Kim smoother for MS state-space models.
#   - Rodriguez-Rondon & Dufour (2024) "MSTest" R package -- TESTING the
#     number of regimes (Monte Carlo LR), a notoriously hard problem.
#   - Eo, Morley & Rondon (2024) on identifying inflation regimes.
#
# Required packages:
   install.packages(c(
     "readr", "dplyr", "lubridate", "forecast", "ggplot2",
     "scoringRules", "MSwM", "MSTest", "MCMCpack", "coda", "shrinkTVP", "tidyr"
   ))
# Note: we provide a hand-coded Hamilton filter + EM algorithm so the script
# runs even when MSwM is unavailable. This also exposes the inner workings.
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
HAVE_MSWM         <- want_pkg("MSwM")
HAVE_MSTEST       <- want_pkg("MSTest")
HAVE_SCORINGRULES <- want_pkg("scoringRules")

# -----------------------------------------------------------------------------
# 1. LOAD DATA
# -----------------------------------------------------------------------------
DATA_PATH <- file.path("data", "Chaotic_Data.csv")
if (!file.exists(DATA_PATH)) stop("Run 00_Data_Simulation.R first.")
df <- readr::read_csv(DATA_PATH, show_col_types = FALSE)
df$Date <- as.Date(df$Date)

start_yr <- as.integer(format(min(df$Date), "%Y"))
start_mo <- as.integer(format(min(df$Date), "%m"))
y_full   <- ts(df$Inflation, start = c(start_yr, start_mo), frequency = 12)
y_full   <- forecast::na.interp(y_full)                      # impute NAs
y_full   <- forecast::tsclean(y_full)                        # tame outliers

# -----------------------------------------------------------------------------
# 2. TRAIN / TEST SPLIT
# -----------------------------------------------------------------------------
H_TEST <- 24
n      <- length(y_full)
y_tr   <- subset(y_full, end   = n - H_TEST)
y_te   <- subset(y_full, start = n - H_TEST + 1)

# -----------------------------------------------------------------------------
# 3. MODEL DEFINITION
# -----------------------------------------------------------------------------
# y_t | s_t = j  ~  N( c_j + phi_j * y_{t-1},  sigma_j^2 ),   j = 1..K
# Pr(s_t = j | s_{t-1} = i) = P[i, j]      (transition matrix)
#
# Parameters (for K = 2):
#   c_1, c_2, phi_1, phi_2, sigma_1^2, sigma_2^2,
#   p_11, p_22  (with p_12 = 1 - p_11, p_21 = 1 - p_22)

# -----------------------------------------------------------------------------
# 4. HAMILTON FILTER + KIM SMOOTHER + EM (HAND-CODED FOR TEACHING)
# -----------------------------------------------------------------------------
# Hamilton (1989) gives the recursion:
#   xi_{t|t-1}(j)  = sum_i  P[i, j] * xi_{t-1|t-1}(i)
#   xi_{t|t}(j)    = ( eta_t(j) * xi_{t|t-1}(j) ) / sum_l ( eta_t(l) * xi_{t|t-1}(l) )
# where eta_t(j) = phi(y_t | s_t = j, theta).

# Hamilton filter (forward recursion)
hamilton_filter <- function(y, x_lag, params, K = 2) {
  T_obs <- length(y)
  c_vec     <- params$c
  phi_vec   <- params$phi
  sigma_vec <- sqrt(params$sigma2)
  P         <- params$P                                     # K x K transition
  pi0       <- params$pi0                                   # initial dist
  xi_pred   <- matrix(0, T_obs, K)
  xi_filt   <- matrix(0, T_obs, K)
  log_lik   <- 0
  xi_pred[1, ] <- pi0
  for (t in seq_len(T_obs)) {
    eta_t <- numeric(K)
    for (j in seq_len(K)) {
      mu_jt   <- c_vec[j] + phi_vec[j] * x_lag[t]
      eta_t[j] <- dnorm(y[t], mean = mu_jt, sd = sigma_vec[j])
    }
    f_t   <- sum(eta_t * xi_pred[t, ])
    f_t   <- max(f_t, 1e-300)                              # numerical floor
    xi_filt[t, ] <- (eta_t * xi_pred[t, ]) / f_t
    log_lik <- log_lik + log(f_t)
    if (t < T_obs)
      xi_pred[t + 1, ] <- as.numeric(xi_filt[t, ] %*% P)
  }
  list(xi_pred = xi_pred, xi_filt = xi_filt, log_lik = log_lik)
}

# Kim smoother (backward pass) -- Kim (1994)
kim_smoother <- function(filt_out, P, K = 2) {
  xi_filt <- filt_out$xi_filt; xi_pred <- filt_out$xi_pred
  T_obs   <- nrow(xi_filt)
  xi_smth <- matrix(0, T_obs, K)
  xi_smth[T_obs, ] <- xi_filt[T_obs, ]
  for (t in (T_obs - 1):1) {
    pred_next <- xi_pred[t + 1, ]
    pred_next <- pmax(pred_next, 1e-300)
    for (j in seq_len(K)) {
      xi_smth[t, j] <- xi_filt[t, j] *
                       sum(P[j, ] * xi_smth[t + 1, ] / pred_next)
    }
  }
  xi_smth
}

# EM algorithm (Hamilton 1990)
em_msar <- function(y, x_lag, K = 2, n_iter = 100, tol = 1e-5,
                    verbose = TRUE) {
  T_obs <- length(y)
  # Initialise -- bisect the data into low/high mean
  mu_init <- quantile(y, probs = c(0.25, 0.75))
  params <- list(
    c     = as.numeric(mu_init),
    phi   = c(0.5, 0.5),
    sigma2 = c(var(y[y < median(y)]), var(y[y >= median(y)])),
    P     = matrix(c(0.95, 0.05, 0.05, 0.95), 2, 2, byrow = TRUE),
    pi0   = c(0.5, 0.5)
  )
  ll_old <- -Inf
  for (it in seq_len(n_iter)) {
    # E-step
    filt <- hamilton_filter(y, x_lag, params, K)
    smth <- kim_smoother(filt, params$P, K)
    # M-step: regression coefficients (weighted least squares per regime)
    for (j in seq_len(K)) {
      w  <- smth[, j]
      W  <- diag(w)
      Xb <- cbind(1, x_lag)
      # WLS: (X' W X)^-1 X' W y
      coef_j <- as.numeric(solve(crossprod(Xb, w * Xb), crossprod(Xb, w * y)))
      params$c[j]   <- coef_j[1]
      params$phi[j] <- coef_j[2]
      mu_j  <- coef_j[1] + coef_j[2] * x_lag
      params$sigma2[j] <- sum(w * (y - mu_j)^2) / sum(w)
    }
    # Transition probabilities (joint probabilities use Hamilton smoother;
    # Kim smoother does NOT give joint xi_{t,t-1} directly. We use an
    # approximation: P[i,j] proportional to sum_t xi_filt[t-1,i] * P_old[i,j] *
    # eta_t(j) / xi_pred[t, j] * xi_smth[t, j]).
    P_old <- params$P
    P_new <- matrix(0, K, K)
    for (i in seq_len(K)) {
      for (j in seq_len(K)) {
        num <- 0
        for (t in 2:T_obs) {
          mu_jt   <- params$c[j] + params$phi[j] * x_lag[t]
          eta_jt  <- dnorm(y[t], mean = mu_jt, sd = sqrt(params$sigma2[j]))
          xi_pred_jt <- max(filt$xi_pred[t, j], 1e-300)
          num <- num +
            filt$xi_filt[t - 1, i] * P_old[i, j] * eta_jt / xi_pred_jt *
            smth[t, j]
        }
        P_new[i, j] <- num
      }
    }
    P_new <- P_new / rowSums(P_new)
    params$P  <- P_new
    params$pi0 <- smth[1, ]
    # Convergence check
    ll_new <- filt$log_lik
    if (verbose && it %% 10 == 0)
      cat(sprintf("  iter %3d: log-lik = %.3f\n", it, ll_new))
    if (abs(ll_new - ll_old) < tol) break
    ll_old <- ll_new
  }
  list(params = params, log_lik = ll_old, smth = smth, filt = filt)
}

# -----------------------------------------------------------------------------
# 5. ESTIMATE THE 2-REGIME MS-AR(1)
# -----------------------------------------------------------------------------
y_vec  <- as.numeric(y_tr)
T_full <- length(y_vec)
x_lag  <- c(NA, y_vec[-T_full])
keep   <- !is.na(x_lag)
y_use  <- y_vec[keep]
x_use  <- x_lag[keep]
T_use  <- length(y_use)

cat("\nFitting 2-regime MS-AR(1) via EM...\n")
fit_ms <- em_msar(y_use, x_use, K = 2, n_iter = 100, tol = 1e-5, verbose = TRUE)
cat("\nEstimated parameters (regime 1, regime 2):\n")
cat(sprintf("  c     = (%.3f, %.3f)\n",  fit_ms$params$c[1],   fit_ms$params$c[2]))
cat(sprintf("  phi   = (%.3f, %.3f)\n",  fit_ms$params$phi[1], fit_ms$params$phi[2]))
cat(sprintf("  sigma = (%.3f, %.3f)\n",  sqrt(fit_ms$params$sigma2[1]),
            sqrt(fit_ms$params$sigma2[2])))
cat("Transition matrix P:\n"); print(round(fit_ms$params$P, 3))
cat(sprintf("\nFinal log-likelihood: %.2f\n", fit_ms$log_lik))

# -----------------------------------------------------------------------------
# 6. ALSO FIT A 3-REGIME MODEL (the simulation has 3 regimes)
# -----------------------------------------------------------------------------
em_msar_K <- function(y, x_lag, K, n_iter = 100, tol = 1e-5, verbose = FALSE) {
  T_obs <- length(y)
  q_breaks <- seq(0, 1, length.out = K + 1)
  mu_init  <- as.numeric(quantile(y, probs = head(q_breaks, K) +
                                  diff(q_breaks)[1] / 2))
  params <- list(
    c      = mu_init,
    phi    = rep(0.5, K),
    sigma2 = rep(var(y), K),
    P      = matrix(0.05 / (K - 1), K, K) +
             diag(rep(0.95, K)) - diag(rep(0.05 / (K - 1), K)),
    pi0    = rep(1 / K, K)
  )
  ll_old <- -Inf
  for (it in seq_len(n_iter)) {
    filt <- hamilton_filter(y, x_lag, params, K)
    smth <- kim_smoother(filt, params$P, K)
    for (j in seq_len(K)) {
      w <- smth[, j]
      Xb <- cbind(1, x_lag)
      coef_j <- as.numeric(solve(crossprod(Xb, w * Xb), crossprod(Xb, w * y)))
      params$c[j]   <- coef_j[1]
      params$phi[j] <- coef_j[2]
      mu_j  <- coef_j[1] + coef_j[2] * x_lag
      params$sigma2[j] <- sum(w * (y - mu_j)^2) / sum(w)
    }
    P_old <- params$P
    P_new <- matrix(0, K, K)
    for (i in seq_len(K)) for (j in seq_len(K)) {
      num <- 0
      for (t in 2:T_obs) {
        mu_jt  <- params$c[j] + params$phi[j] * x_lag[t]
        eta_jt <- dnorm(y[t], mean = mu_jt, sd = sqrt(params$sigma2[j]))
        xi_pred_jt <- max(filt$xi_pred[t, j], 1e-300)
        num <- num +
          filt$xi_filt[t - 1, i] * P_old[i, j] * eta_jt / xi_pred_jt *
          smth[t, j]
      }
      P_new[i, j] <- num
    }
    P_new <- P_new / rowSums(P_new)
    params$P  <- P_new
    params$pi0 <- smth[1, ]
    ll_new <- filt$log_lik
    if (verbose && it %% 10 == 0)
      cat(sprintf("  K=%d  iter %3d: log-lik = %.3f\n", K, it, ll_new))
    if (abs(ll_new - ll_old) < tol) break
    ll_old <- ll_new
  }
  list(params = params, log_lik = ll_old, smth = smth, filt = filt, K = K)
}

cat("\nFitting 3-regime MS-AR(1) via EM...\n")
fit_ms3 <- em_msar_K(y_use, x_use, K = 3, n_iter = 100, tol = 1e-5)
cat(sprintf("3-regime log-lik: %.2f\n", fit_ms3$log_lik))

# Information criteria for model selection
n_par_K <- function(K) 3 * K + K * (K - 1)                  # c, phi, sigma2 + transition
ic_tbl <- data.frame(
  K = c(2, 3),
  log_lik = c(fit_ms$log_lik, fit_ms3$log_lik),
  n_par   = c(n_par_K(2), n_par_K(3)),
  AIC     = c(-2 * fit_ms$log_lik + 2 * n_par_K(2),
              -2 * fit_ms3$log_lik + 2 * n_par_K(3)),
  BIC     = c(-2 * fit_ms$log_lik + log(T_use) * n_par_K(2),
              -2 * fit_ms3$log_lik + log(T_use) * n_par_K(3))
)
cat("\nMS-AR information criteria:\n"); print(ic_tbl)

# -----------------------------------------------------------------------------
# 7. PLOT SMOOTHED REGIME PROBABILITIES (3-regime model)
# -----------------------------------------------------------------------------
trim_dates <- df$Date[which(!is.na(c(NA, y_vec[-T_full])))[seq_len(T_use)]]
prob_df <- data.frame(Date  = trim_dates,
                      Reg1  = fit_ms3$smth[, 1],
                      Reg2  = fit_ms3$smth[, 2],
                      Reg3  = fit_ms3$smth[, 3])
prob_long <- tidyr::pivot_longer(prob_df, -Date, names_to = "Regime",
                                 values_to = "Prob") |> suppressWarnings()
print(ggplot(prob_long, aes(x = Date, y = Prob, fill = Regime)) +
        geom_area() +
        labs(title = "Smoothed regime probabilities (MS-AR, K = 3)",
             y = "Probability", x = NULL) +
        theme_minimal(base_size = 11))

# -----------------------------------------------------------------------------
# 8. FORECASTING FROM MS-AR (MONTE CARLO)
# -----------------------------------------------------------------------------
# For h-step-ahead forecasts we (1) take the filtered probability xi_T as
# the t = 0 distribution over regimes; (2) draw a future regime path
# {s_{T+1}, ..., s_{T+h}} from the transition matrix; (3) draw y_{T+h}
# conditional on the regime path.
forecast_msar_paths <- function(fit, y_last, h, n_draws) {
  K     <- length(fit$params$c)
  P     <- fit$params$P
  c_vec <- fit$params$c
  phi   <- fit$params$phi
  sd_v  <- sqrt(fit$params$sigma2)
  xi_T  <- fit$smth[nrow(fit$smth), ]                       # smoothed prob at T
  paths <- matrix(NA, h, n_draws)
  for (s in seq_len(n_draws)) {
    # Sample initial regime from xi_T
    s_t <- sample(seq_len(K), 1, prob = xi_T)
    y_prev <- y_last
    for (t in seq_len(h)) {
      # Transition
      s_t   <- sample(seq_len(K), 1, prob = P[s_t, ])
      y_new <- c_vec[s_t] + phi[s_t] * y_prev + rnorm(1, 0, sd_v[s_t])
      paths[t, s] <- y_new
      y_prev <- y_new
    }
  }
  paths
}

N_DRAWS <- 5000
y_last  <- y_use[T_use]
sim_ms2 <- forecast_msar_paths(fit_ms,  y_last, H_TEST, N_DRAWS)
sim_ms3 <- forecast_msar_paths(fit_ms3, y_last, H_TEST, N_DRAWS)

fc_ms2_mean <- apply(sim_ms2, 1, median)
fc_ms3_mean <- apply(sim_ms3, 1, median)

# -----------------------------------------------------------------------------
# 9. CONDITIONAL FORECAST -- "PIN A REGIME"
# -----------------------------------------------------------------------------
# Scenario A: future stays permanently in the LOW-mean regime
# Scenario B: future stays permanently in the HIGH-mean regime
# Scenario C: baseline (regime evolves per estimated P)
which_low  <- which.min(fit_ms3$params$c)
which_high <- which.max(fit_ms3$params$c)

forecast_msar_pin <- function(fit, y_last, h, n_draws, regime_id) {
  K <- length(fit$params$c)
  c_vec <- fit$params$c; phi <- fit$params$phi
  sd_v  <- sqrt(fit$params$sigma2)
  paths <- matrix(NA, h, n_draws)
  for (s in seq_len(n_draws)) {
    y_prev <- y_last
    for (t in seq_len(h)) {
      y_new <- c_vec[regime_id] + phi[regime_id] * y_prev +
               rnorm(1, 0, sd_v[regime_id])
      paths[t, s] <- y_new; y_prev <- y_new
    }
  }
  paths
}
sim_low  <- forecast_msar_pin(fit_ms3, y_last, H_TEST, N_DRAWS, which_low)
sim_high <- forecast_msar_pin(fit_ms3, y_last, H_TEST, N_DRAWS, which_high)

quant_band <- function(M, lo = 0.10, hi = 0.90) {
  data.frame(med = apply(M, 1, median),
             lo  = apply(M, 1, quantile, probs = lo),
             hi  = apply(M, 1, quantile, probs = hi))
}
qA <- quant_band(sim_low);  qA$h <- 1:H_TEST; qA$Scenario <- "A: Pin LOW regime"
qB <- quant_band(sim_high); qB$h <- 1:H_TEST; qB$Scenario <- "B: Pin HIGH regime"
qC <- quant_band(sim_ms3);  qC$h <- 1:H_TEST; qC$Scenario <- "C: Baseline (Markov)"

print(ggplot(rbind(qA, qB, qC), aes(x = h, y = med, ymin = lo, ymax = hi,
                                    fill = Scenario, colour = Scenario)) +
        geom_ribbon(alpha = 0.20, colour = NA) +
        geom_line(linewidth = 0.7) +
        labs(title = "Conditional / scenario forecasts -- MS-AR (K=3)",
             y = "Inflation (%)", x = "Forecast horizon (months)") +
        theme_minimal(base_size = 11))

# -----------------------------------------------------------------------------
# 10. FORECAST EVALUATION
# -----------------------------------------------------------------------------
y_te_vec <- as.numeric(y_te)

# Constant-coefficient AR(1) benchmark
fit_ar     <- forecast::Arima(y_tr, order = c(1, 0, 0))
fc_ar      <- forecast::forecast(fit_ar, h = H_TEST, level = 95)
fc_ar_mean <- as.numeric(fc_ar$mean)
fc_ar_sd   <- (as.numeric(fc_ar$upper[, 1]) - fc_ar_mean) / qnorm(0.975)
sim_ar     <- replicate(N_DRAWS, rnorm(H_TEST, mean = fc_ar_mean, sd = fc_ar_sd))

mods_eval <- list(
  MS_AR_K2  = list(mean = fc_ms2_mean, sims = sim_ms2),
  MS_AR_K3  = list(mean = fc_ms3_mean, sims = sim_ms3),
  AR1_const = list(mean = fc_ar_mean,  sims = sim_ar)
)

point_eval <- function(fc, yobs) {
  err <- yobs - fc
  c(MSFE = mean(err^2), RMSFE = sqrt(mean(err^2)),
    MAFE = mean(abs(err)), BIAS = mean(err))
}
point_tbl <- t(sapply(mods_eval, function(m) point_eval(m$mean, y_te_vec)))
cat("\nPoint-forecast evaluation:\n"); print(round(point_tbl, 4))

dens_eval_manual <- function(yobs, sim) {
  n <- length(yobs); stopifnot(nrow(sim) == n)
  crps <- numeric(n); logs <- numeric(n)
  for (i in seq_len(n)) {
    s <- sim[i, ]
    crps[i] <- mean(abs(s - yobs[i])) - 0.5 * mean(abs(outer(s, s, "-")))
    bw_i    <- max(bw.nrd(s), 1e-6)
    logs[i] <- -log(mean(dnorm(yobs[i], mean = s, sd = bw_i)))
  }
  list(CRPS = crps, LogS = logs)
}

dens_tbl <- data.frame(model = names(mods_eval),
                       mean_CRPS = NA_real_, mean_LogS = NA_real_)
for (i in seq_along(mods_eval)) {
  M <- mods_eval[[i]]$sims
  if (HAVE_SCORINGRULES) {
    crps_i <- scoringRules::crps_sample(y_te_vec, dat = M)
    logs_i <- scoringRules::logs_sample(y_te_vec, dat = M)
  } else {
    out_i <- dens_eval_manual(y_te_vec, M)
    crps_i <- out_i$CRPS; logs_i <- out_i$LogS
  }
  dens_tbl$mean_CRPS[i] <- mean(crps_i)
  dens_tbl$mean_LogS[i] <- mean(logs_i)
}
dens_sorted <- dens_tbl[order(dens_tbl$mean_CRPS), ]
dens_sorted$mean_CRPS <- round(dens_sorted$mean_CRPS, 4)
dens_sorted$mean_LogS <- round(dens_sorted$mean_LogS, 4)
cat("\nDensity-forecast evaluation:\n"); print(dens_sorted)

# Final ranking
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
  LECTURE 6 -- KEY TAKEAWAYS
  1. MS-AR captures DISCRETE regime shifts (vs the smooth drifts
     of TVP-AR). High-/low-inflation regimes are the canonical
     application.
  2. Estimation: EM (Hamilton 1989) or MCMC (Albert & Chib 1993).
     The MSwM package implements EM in R; bayesm/MCMCpack for MCMC.
  3. Choosing K is HARD because regularity conditions for likelihood-
     ratio tests fail. Use MSTest (Rodriguez-Rondon & Dufour 2024)
     for valid Monte Carlo LR tests.
  4. Density forecasts from MS-AR are MIXTURES of normals -- they
     can capture multi-modality, which standard ARIMA cannot.
  5. Persistence-of-regime parameter (the diagonal of P) is the
     single most economically interpretable quantity.
================================================================
")
