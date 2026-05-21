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
# Lecture 5:  TIME-VARYING PARAMETER AR (TVP-AR) MODELS
# -----------------------------------------------------------------------------
# Topics covered:
#   * Motivation: structural breaks & shifting inflation regimes
#   * Bayesian estimation via Gibbs sampling
#   * Hands-on: inflation under different regimes
#   * Point + interval + density + conditional forecast
#   * Forecast evaluation (RMSFE, MSFE, BIAS, CRPS, LogS)
#   * Model selection by forecast performance
#
# Data:    Chaotic_Data.csv (its regime shifts make it perfect for TVP)
#
# Recent-development context:
#   - Primiceri (2005) RES, the seminal TVP-VAR paper.
#   - Cogley & Sargent (2005) RED, time-varying inflation persistence.
#   - Belmonte, Koop & Korobilis (2014) "Hierarchical shrinkage in TVP
#     models" -- shows that NOT every coefficient should drift.
#   - Bitto & Frühwirth-Schnatter (2019) "Achieving shrinkage in a TVP
#     model through the triple gamma prior" -- modern shrinkage approach.
#   - Hauzenberger, Huber, Koop, Onorante (2024) -- adaptive hierarchical
#     priors for TVP models.
#
# Required packages:
   install.packages(c(
     "readr", "dplyr", "lubridate", "forecast", "ggplot2",
     "scoringRules", "MCMCpack", "coda", "shrinkTVP"
   ))
# Note: shrinkTVP is the modern best-practice package (Knaus, Bitto, Cadonna,
# Frühwirth-Schnatter 2021).  The script below works without it, using a
# bespoke Gibbs sampler so the mechanics are fully exposed.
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
HAVE_SHRINKTVP    <- want_pkg("shrinkTVP")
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
# TVP-AR estimation needs no missing values; we impute via STL interpolation
y_full   <- forecast::na.interp(y_full)
y_full   <- forecast::tsclean(y_full)                      # tame extreme outliers

# -----------------------------------------------------------------------------
# 2. TRAIN / TEST SPLIT
# -----------------------------------------------------------------------------
H_TEST <- 24
n      <- length(y_full)
y_tr   <- subset(y_full, end   = n - H_TEST)
y_te   <- subset(y_full, start = n - H_TEST + 1)
cat(sprintf("Train: %d obs, Test: %d obs\n", length(y_tr), length(y_te)))

# -----------------------------------------------------------------------------
# 3. TVP-AR(1) MODEL DEFINITION
# -----------------------------------------------------------------------------
# Observation:  y_t = c_t + phi_t * y_{t-1} + e_t,    e_t  ~ N(0, sigma_t^2)
# State:        c_t   = c_{t-1}   + omega_{c,t},     omega_{c,t}   ~ N(0, Q_c)
#               phi_t = phi_{t-1} + omega_{phi,t},   omega_{phi,t} ~ N(0, Q_phi)
# Volatility:   log(sigma_t^2) = log(sigma_{t-1}^2) + xi_t,
#                              xi_t ~ N(0, Q_h)         (stochastic volatility)
#
# We will start with CONSTANT volatility (sigma_t = sigma) for clarity
# and add stochastic volatility as an extension.
#
# Priors (weakly informative):
#   Q_c   ~ Inv-Gamma(2, 0.01)
#   Q_phi ~ Inv-Gamma(2, 0.01)
#   sigma^2 ~ Inv-Gamma(2, 0.01)
#   beta_0  ~ N([0, 0.9], 4 * I_2)

# -----------------------------------------------------------------------------
# 4. BUILD DESIGN MATRIX X_t = [1, y_{t-1}]
# -----------------------------------------------------------------------------
y_vec <- as.numeric(y_tr)
T_obs <- length(y_vec)
X_mat <- cbind(1, c(NA, y_vec[-T_obs]))                     # intercept + lag
keep  <- !is.na(X_mat[, 2])
y_use <- y_vec[keep]
X_use <- X_mat[keep, , drop = FALSE]
T_use <- length(y_use)
k     <- ncol(X_use)                                        # number of TV parameters
cat(sprintf("Effective sample for TVP-AR estimation: %d\n", T_use))

# -----------------------------------------------------------------------------
# 5. KALMAN-FILTER + SMOOTHER FOR THE TVP STATES
# -----------------------------------------------------------------------------
# In a Gibbs step we draw beta_{1:T} | y, sigma^2, Q using the FFBS
# (Forward Filter Backward Sampling) algorithm of Carter & Kohn (1994).
# This is THE workhorse of modern TVP / VAR estimation.
ffbs <- function(y, X, sigma2, Q, m0, P0) {
  T_obs <- length(y); k <- ncol(X)
  # Forward pass: filter
  m_filt <- matrix(0, T_obs, k);  C_filt <- array(0, c(T_obs, k, k))
  m_pred <- m0;                    C_pred <- P0
  for (t in seq_len(T_obs)) {
    Ft <- X[t, , drop = FALSE]                              # 1 x k row vector
    v  <- y[t] - Ft %*% m_pred                              # innovation
    F_v <- (Ft %*% C_pred %*% t(Ft))[1, 1] + sigma2         # innovation variance
    K   <- C_pred %*% t(Ft) / F_v                           # k x 1 gain
    m_filt[t, ]  <- m_pred + K * v[1, 1]
    C_filt[t, , ] <- C_pred - K %*% Ft %*% C_pred
    # Symmetrize to avoid numerical drift
    C_filt[t, , ] <- (C_filt[t, , ] + t(C_filt[t, , ])) / 2
    # State propagation
    m_pred <- m_filt[t, ]
    C_pred <- C_filt[t, , ] + Q
  }
  # Backward sampling
  draws <- matrix(0, T_obs, k)
  # Sample beta_T from N(m_filt_T, C_filt_T)
  ch <- chol(C_filt[T_obs, , ] + 1e-10 * diag(k))
  draws[T_obs, ] <- m_filt[T_obs, ] + as.numeric(t(ch) %*% rnorm(k))
  for (t in (T_obs - 1):1) {
    Ct <- C_filt[t, , ]
    Ctp1_inv <- solve(Ct + Q)                               # = (C_filt_t + Q)^{-1}
    A_t <- Ct %*% Ctp1_inv                                  # k x k
    m_back <- m_filt[t, ] + A_t %*% (draws[t + 1, ] - m_filt[t, ])
    C_back <- Ct - A_t %*% Ct
    C_back <- (C_back + t(C_back)) / 2 + 1e-10 * diag(k)
    ch_b   <- chol(C_back)
    draws[t, ] <- as.numeric(m_back) + as.numeric(t(ch_b) %*% rnorm(k))
  }
  draws
}

# -----------------------------------------------------------------------------
# 6. GIBBS SAMPLER FOR TVP-AR(1) WITH CONSTANT VOLATILITY
# -----------------------------------------------------------------------------
gibbs_tvp_ar1 <- function(y, X, n_iter = 2000, burnin = 500, verbose = TRUE) {
  T_obs <- length(y); k <- ncol(X)
  # Initial values
  sigma2 <- 1.0
  Q      <- diag(k) * 0.01
  beta   <- matrix(0, T_obs, k)
  beta[, 2] <- 0.5                                          # initial AR coef
  # Storage
  n_keep <- n_iter - burnin
  beta_store   <- array(NA, c(n_keep, T_obs, k))
  sigma2_store <- numeric(n_keep)
  Q_store      <- array(NA, c(n_keep, k, k))
  # Hyperpriors
  m0 <- c(0, 0.9); P0 <- diag(k) * 4
  a_sigma <- 2; b_sigma <- 0.01
  a_Q     <- 2; b_Q     <- 0.01
  for (it in seq_len(n_iter)) {
    # 1) Draw beta_{1:T} | y, sigma2, Q via FFBS
    beta <- ffbs(y, X, sigma2, Q, m0, P0)
    # 2) Draw sigma2 | y, beta from inverse-gamma
    fitted_y <- rowSums(X * beta)
    resid_v  <- y - fitted_y
    a_post   <- a_sigma + T_obs / 2
    b_post   <- b_sigma + 0.5 * sum(resid_v^2)
    sigma2   <- 1 / rgamma(1, shape = a_post, rate = b_post)
    # 3) Draw Q (diagonal) from inverse-gamma per element
    Q_diag <- numeric(k)
    for (j in seq_len(k)) {
      d_beta <- diff(beta[, j])
      a_p    <- a_Q + (T_obs - 1) / 2
      b_p    <- b_Q + 0.5 * sum(d_beta^2)
      Q_diag[j] <- 1 / rgamma(1, shape = a_p, rate = b_p)
    }
    Q <- diag(Q_diag)
    # Store
    if (it > burnin) {
      idx <- it - burnin
      beta_store[idx, , ]   <- beta
      sigma2_store[idx]     <- sigma2
      Q_store[idx, , ]       <- Q
    }
    if (verbose && it %% 200 == 0)
      cat(sprintf("  iter %d / %d  sigma^2 = %.3f  diag(Q) = (%.4f, %.4f)\n",
                  it, n_iter, sigma2, Q_diag[1], Q_diag[2]))
  }
  list(beta = beta_store, sigma2 = sigma2_store, Q = Q_store)
}

cat("\nRunning Gibbs sampler for TVP-AR(1) (this takes a minute)...\n")
n_iter <- 1500; burnin <- 500
draws  <- gibbs_tvp_ar1(y_use, X_use, n_iter = n_iter, burnin = burnin)
n_keep <- n_iter - burnin
cat(sprintf("Gibbs done. Retained %d posterior draws.\n", n_keep))

# -----------------------------------------------------------------------------
# 7. POSTERIOR SUMMARIES OF THE TIME-VARYING COEFFICIENTS
# -----------------------------------------------------------------------------
beta_post_med <- apply(draws$beta, c(2, 3), median)
beta_post_lo  <- apply(draws$beta, c(2, 3), quantile, 0.10)
beta_post_hi  <- apply(draws$beta, c(2, 3), quantile, 0.90)

# Plot posterior median of c_t and phi_t with 80% credible bands
# Time stamps for the trimmed sample
trim_dates <- df$Date[which(!is.na(c(NA, y_vec[-T_obs])))[seq_len(T_use)]]
plot_df <- data.frame(
  Date  = trim_dates,
  c_med = beta_post_med[, 1], c_lo = beta_post_lo[, 1], c_hi = beta_post_hi[, 1],
  phi_med = beta_post_med[, 2], phi_lo = beta_post_lo[, 2], phi_hi = beta_post_hi[, 2]
)

p_c <- ggplot(plot_df, aes(x = Date)) +
  geom_ribbon(aes(ymin = c_lo, ymax = c_hi), fill = "steelblue", alpha = 0.3) +
  geom_line(aes(y = c_med), colour = "steelblue") +
  labs(title = "Time-varying intercept c_t with 80% credible band",
       y = expression(c[t]), x = NULL) + theme_minimal(base_size = 11)
p_phi <- ggplot(plot_df, aes(x = Date)) +
  geom_ribbon(aes(ymin = phi_lo, ymax = phi_hi), fill = "darkorange", alpha = 0.3) +
  geom_line(aes(y = phi_med), colour = "darkorange") +
  geom_hline(yintercept = c(0, 1), linetype = "dashed", colour = "grey50") +
  labs(title = expression(paste("Time-varying autoregressive coefficient ",
                                phi[t], " with 80% credible band")),
       y = expression(phi[t]), x = NULL) + theme_minimal(base_size = 11)
print(p_c); print(p_phi)

# -----------------------------------------------------------------------------
# 8. FORECASTING FROM TVP-AR
# -----------------------------------------------------------------------------
# For h-step forecasts we (i) keep beta_T fixed at its posterior draw and
# (ii) sample future innovations and parameter drifts.  For each posterior
# draw of (beta_T, sigma2, Q) we simulate ONE future path.
N_DRAWS <- n_keep                                            # one path per draw
h       <- H_TEST
y_last  <- y_use[T_use]

forecast_paths <- matrix(NA, h, N_DRAWS)
for (s in seq_len(N_DRAWS)) {
  beta_t <- draws$beta[s, T_use, ]                          # k-vector
  sigma2 <- draws$sigma2[s]
  Q      <- draws$Q[s, , ]
  y_prev <- y_last
  for (t in seq_len(h)) {
    # Drift the parameters
    beta_t <- beta_t + as.numeric(t(chol(Q + 1e-10 * diag(k))) %*% rnorm(k))
    # Build x_t (intercept + last y)
    x_t    <- c(1, y_prev)
    y_new  <- sum(x_t * beta_t) + rnorm(1, 0, sqrt(sigma2))
    forecast_paths[t, s] <- y_new
    y_prev <- y_new
  }
}

fc_mean <- apply(forecast_paths, 1, median)
fc_lo   <- apply(forecast_paths, 1, quantile, 0.10)
fc_hi   <- apply(forecast_paths, 1, quantile, 0.90)
cat("\nTVP-AR median forecast (first 6 horizons):\n")
print(round(head(fc_mean, 6), 3))

# -----------------------------------------------------------------------------
# 9. CONDITIONAL FORECASTS (SCENARIO ANALYSIS)
# -----------------------------------------------------------------------------
# Two scenarios:
#   A: parameters frozen at their CURRENT (last) posterior median -- "no drift"
#   B: parameters reverting to their FULL-SAMPLE average -- "regime reversal"
beta_T_med  <- apply(draws$beta[, T_use, ], 2, median)
beta_avg    <- apply(beta_post_med, 2, mean)

sim_A <- matrix(NA, h, N_DRAWS); sim_B <- matrix(NA, h, N_DRAWS)
for (s in seq_len(N_DRAWS)) {
  sigma2 <- draws$sigma2[s]
  # Scenario A: pin beta_t = beta_T forever
  y_prev <- y_last
  for (t in seq_len(h)) {
    y_new <- sum(c(1, y_prev) * beta_T_med) + rnorm(1, 0, sqrt(sigma2))
    sim_A[t, s] <- y_new; y_prev <- y_new
  }
  # Scenario B: pin beta_t = beta_avg forever
  y_prev <- y_last
  for (t in seq_len(h)) {
    y_new <- sum(c(1, y_prev) * beta_avg) + rnorm(1, 0, sqrt(sigma2))
    sim_B[t, s] <- y_new; y_prev <- y_new
  }
}

quant_band <- function(M, lo = 0.10, hi = 0.90) {
  data.frame(med = apply(M, 1, median),
             lo  = apply(M, 1, quantile, probs = lo),
             hi  = apply(M, 1, quantile, probs = hi))
}
qA <- quant_band(sim_A); qA$h <- 1:h; qA$Scenario <- "A: Freeze at current params"
qB <- quant_band(sim_B); qB$h <- 1:h; qB$Scenario <- "B: Revert to full-sample mean"
qC <- quant_band(forecast_paths); qC$h <- 1:h; qC$Scenario <- "C: Drifting (baseline)"

print(ggplot(rbind(qA, qB, qC), aes(x = h, y = med, ymin = lo, ymax = hi,
                                    fill = Scenario, colour = Scenario)) +
        geom_ribbon(alpha = 0.20, colour = NA) +
        geom_line(linewidth = 0.7) +
        labs(title = "Conditional / scenario forecasts -- TVP-AR",
             y = "Inflation (%)", x = "Forecast horizon (months)") +
        theme_minimal(base_size = 11))

# -----------------------------------------------------------------------------
# 10. FORECAST EVALUATION
# -----------------------------------------------------------------------------
y_te_vec <- as.numeric(y_te)

# Build benchmark forecasts (constant-coefficient AR + ETS) for comparison
fit_ar     <- forecast::Arima(y_tr, order = c(1, 0, 0))
fc_ar      <- forecast::forecast(fit_ar, h = h, level = 95)
fc_ar_mean <- as.numeric(fc_ar$mean)
fc_ar_sd   <- (as.numeric(fc_ar$upper[, 1]) - fc_ar_mean) / qnorm(0.975)
sim_ar     <- replicate(N_DRAWS, rnorm(h, mean = fc_ar_mean, sd = fc_ar_sd))

# Bundle results for evaluation
mods_eval <- list(
  TVP_AR     = list(mean = fc_mean, sims = forecast_paths),
  AR1_const  = list(mean = fc_ar_mean, sims = sim_ar)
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
  LECTURE 5 -- KEY TAKEAWAYS
  1. TVP models let coefficients drift -- powerful when there
     are structural breaks or shifting regimes.
  2. Bayesian estimation uses Gibbs + FFBS (Carter & Kohn 1994).
  3. The PRIORS on the variance of the drift (Q) matter A LOT.
     Recent papers (Bitto-Frühwirth 2019, Hauzenberger et al 2024)
     use HIERARCHICAL SHRINKAGE so that 'small' coefficients can
     be exactly zero, while 'large' coefficients drift freely.
  4. The shrinkTVP package is the modern best-practice tool.
  5. Stochastic volatility is often added (Primiceri 2005).
  6. Density forecasts of TVP models are NOT Gaussian, so CRPS
     and LogS are particularly important here.
================================================================
")
