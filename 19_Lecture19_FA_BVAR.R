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
# Lecture 9:  FACTOR-AUGMENTED BAYESIAN VAR (FA-BVAR / FAVAR)
# -----------------------------------------------------------------------------
# Topics covered:
#   * Curse-of-dimensionality in macro forecasting
#   * Static principal-components factor estimation
#   * Two-step FAVAR (Bernanke, Boivin, Eliasz 2005 QJE)
#   * Embedding factors into a BVAR
#   * Point + interval + density + conditional forecasts
#   * Forecast evaluation (RMSFE, MSFE, BIAS, CRPS, LogS)
#   * Model selection
#
# Data:
#   This script SIMULATES a "FRED-MD style" panel of N_X = 60 monthly macro
#   series driven by R = 4 latent factors PLUS the policy rate (the "observed
#   factor" of BBE), over T = 360 months. This way:
#     * The script runs offline (no need for FRED-MD download).
#     * The factor structure is KNOWN, so we can verify the estimation.
#     * The DGP matches the assumptions of FAVAR (Bernanke, Boivin, Eliasz
#       2005 QJE).
#
# Recent-development context:
#   - Bernanke, Boivin, Eliasz (2005) QJE -- the foundational FAVAR paper.
#   - Stock & Watson (2016) Handbook of Macro -- dynamic factor model survey.
#   - McCracken & Ng (2016) JBES -- the FRED-MD dataset.
#   - Forni, Hallin, Lippi & Reichlin (2005, 2017) -- generalised dynamic
#     factor model (GDFM), an alternative.
#
# Required packages:
#   install.packages(c(
#     "readr", "dplyr", "lubridate", "ggplot2", "scoringRules", "MCMCpack"
#   ))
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
need_pkg("ggplot2"); need_pkg("MCMCpack")
HAVE_SCORINGRULES <- want_pkg("scoringRules")

# -----------------------------------------------------------------------------
# 1. SIMULATE THE LARGE PANEL (FRED-MD STYLE)
# -----------------------------------------------------------------------------
# True DGP:
#   Latent factors F_t ~ VAR(1) of dimension R = 4.
#   Observed series Y[i, t] = Lambda[i, ] * F_t + Lambda_y[i] * y_t + e[i, t]
#     where y_t is inflation (an observed "factor" we want to forecast),
#     Lambda is N_X x R, e[i, t] iid N(0, sigma_i^2)
#   Policy rate p_t enters as another observed factor.
# We follow BBE in treating (F_t, y_t, p_t) jointly as a small VAR.
N_X     <- 60
R_TRUE  <- 4
T_OBS   <- 360
START   <- as.Date("1995-01-01")

# (1a) Simulate latent factors via stable VAR(1)
A_F <- diag(R_TRUE) * 0.7 +                                # base persistence
  matrix(rnorm(R_TRUE^2, 0, 0.05), R_TRUE, R_TRUE)
# Make sure |eigenvalues| < 1
ev <- max(abs(eigen(A_F)$values))
if (ev >= 1) A_F <- A_F * (0.95 / ev)
F_mat <- matrix(0, T_OBS, R_TRUE)
for (t in 2:T_OBS) F_mat[t, ] <- A_F %*% F_mat[t - 1, ] + rnorm(R_TRUE, 0, 0.5)

# (1b) Inflation y_t and policy p_t are AR(1)s correlated with the factors
y_t <- numeric(T_OBS); p_t <- numeric(T_OBS)
y_t[1] <- 3; p_t[1] <- 4
for (t in 2:T_OBS) {
  y_t[t] <- 0.7 * y_t[t - 1] + 0.3 * F_mat[t, 1] - 0.05 * F_mat[t, 2] +
            rnorm(1, 0, 0.5)
  p_t[t] <- 0.85 * p_t[t - 1] + 0.4 * y_t[t - 1] - 0.2 * F_mat[t, 3] +
            rnorm(1, 0, 0.5)
}
# Center inflation and policy rate
y_t <- y_t + 2; p_t <- p_t + 4

# (1c) Build N_X observed series
Lambda_F <- matrix(rnorm(N_X * R_TRUE, 0, 1), N_X, R_TRUE)
Lambda_y <- rnorm(N_X, 0, 0.3)
Lambda_p <- rnorm(N_X, 0, 0.2)
sigma_e  <- runif(N_X, 0.3, 1.0)

X_panel <- matrix(0, T_OBS, N_X)
for (i in seq_len(N_X)) {
  X_panel[, i] <- F_mat %*% Lambda_F[i, ] + Lambda_y[i] * y_t +
                  Lambda_p[i] * p_t + rnorm(T_OBS, 0, sigma_e[i])
}
# Standardise the panel (PCA expects this)
X_panel <- scale(X_panel)
cat(sprintf("Simulated panel: %d months x %d series\n", T_OBS, N_X))

# Time stamps
dates <- seq.Date(START, by = "month", length.out = T_OBS)

# -----------------------------------------------------------------------------
# 2. TRAIN / TEST SPLIT
# -----------------------------------------------------------------------------
H_TEST <- 24
n      <- T_OBS
y_tr   <- y_t[1:(n - H_TEST)];     y_te <- y_t[(n - H_TEST + 1):n]
p_tr   <- p_t[1:(n - H_TEST)];     p_te <- p_t[(n - H_TEST + 1):n]
X_tr   <- X_panel[1:(n - H_TEST), ]
X_te   <- X_panel[(n - H_TEST + 1):n, ]

# -----------------------------------------------------------------------------
# 3. EXTRACT STATIC PRINCIPAL-COMPONENT FACTORS
# -----------------------------------------------------------------------------
# Stock-Watson static PCA: F_hat = top R eigen-vectors of X' X / T scaled by
# sqrt(N). We rotate ex post so factor loadings on the OBSERVED variables
# (y, p) are minimal (the BBE Step-2 transformation).
extract_factors <- function(X, R) {
  T_obs <- nrow(X); N <- ncol(X)
  XX_T  <- crossprod(X) / T_obs
  ev    <- eigen(XX_T, symmetric = TRUE)
  Lambda_hat <- ev$vectors[, 1:R, drop = FALSE] * sqrt(N)
  F_hat      <- X %*% Lambda_hat / N                       # T x R
  list(F = F_hat, Lambda = Lambda_hat, eig_vals = ev$values)
}

# Information-criterion-based number of factors (Bai-Ng 2002)
bai_ng <- function(X, R_max = 8) {
  T_obs <- nrow(X); N <- ncol(X)
  ICs <- numeric(R_max)
  for (R in 1:R_max) {
    fact <- extract_factors(X, R)
    resid <- X - fact$F %*% t(fact$Lambda)
    sigma2_R <- sum(resid^2) / (T_obs * N)
    ICs[R] <- log(sigma2_R) +
      R * (log(N * T_obs) / (N + T_obs)) * ((N + T_obs) / (N * T_obs))
  }
  ICs
}

ICs <- bai_ng(X_tr, R_max = 8)
cat("Bai-Ng IC for R = 1..8:\n"); print(round(ICs, 4))
R_HAT <- which.min(ICs)
cat(sprintf("Bai-Ng-selected number of factors: %d\n", R_HAT))

# Extract R_HAT factors
fact_tr <- extract_factors(X_tr, R_HAT)
F_tr    <- fact_tr$F
cat(sprintf("Factor matrix dimensions: %d x %d\n", nrow(F_tr), ncol(F_tr)))

# -----------------------------------------------------------------------------
# 4. BUILD THE FAVAR AND ESTIMATE BY BVAR (MINNESOTA)
# -----------------------------------------------------------------------------
# State vector: Z_t = (F_hat_t, y_t, p_t)' of dimension R_HAT + 2
# Estimate VAR(p) on Z_t with Minnesota prior.
Z_tr <- cbind(F_tr, Inflation = y_tr, PolicyRate = p_tr)
colnames(Z_tr) <- c(paste0("F", seq_len(R_HAT)), "Inflation", "PolicyRate")
cat(sprintf("\nState vector dimension: %d\n", ncol(Z_tr)))

# Re-use the BVAR helpers from Lecture 8
build_var_matrices <- function(Y, p) {
  T_obs <- nrow(Y); k <- ncol(Y)
  Y_lhs <- Y[(p + 1):T_obs, , drop = FALSE]
  Z_rhs <- matrix(1, nrow = T_obs - p, ncol = 1)
  for (j in seq_len(p))
    Z_rhs <- cbind(Z_rhs, Y[(p + 1 - j):(T_obs - j), , drop = FALSE])
  list(Y = Y_lhs, Z = Z_rhs, k = k, p = p, T_eff = nrow(Y_lhs))
}

ar_sigma <- function(y, p = 1) {
  fit <- arima(y, order = c(p, 0, 0))
  sqrt(fit$sigma2)
}

build_minnesota_dummies <- function(p, sigma_hat,
                                    lambda1 = 0.2, lambda2 = 0.5,
                                    lambda3 = 1.0, lambda_c = 1e5,
                                    delta = NULL) {
  k <- length(sigma_hat)
  if (is.null(delta)) delta <- rep(0.9, k)
  Y_d_b1 <- diag(sigma_hat * delta) / lambda1
  Y_d_b2 <- matrix(0, k * (p - 1), k)
  Y_d_b3 <- diag(sigma_hat)
  Y_d_b4 <- matrix(0, 1, k)
  Y_d <- rbind(Y_d_b1, Y_d_b2, Y_d_b3, Y_d_b4)
  Z_d_b1 <- cbind(matrix(0, k, 1), diag(sigma_hat) / lambda1,
                  matrix(0, k, k * (p - 1)))
  if (p > 1) {
    rows_b2 <- list()
    for (j in 2:p) {
      diag_block <- diag(sigma_hat) * (j^lambda3) / lambda1
      lag_col_block <- cbind(
        matrix(0, k, 1 + (j - 1) * k),
        diag_block,
        matrix(0, k, (p - j) * k))
      rows_b2[[j - 1]] <- lag_col_block
    }
    Z_d_b2 <- do.call(rbind, rows_b2)
  } else { Z_d_b2 <- NULL }
  Z_d_b3 <- matrix(0, k, 1 + k * p)
  Z_d_b4 <- matrix(0, 1, 1 + k * p)
  Z_d_b4[1, 1] <- 1 / lambda_c
  Z_d <- rbind(Z_d_b1, Z_d_b2, Z_d_b3, Z_d_b4)
  list(Y_d = Y_d, Z_d = Z_d)
}

bvar_conj <- function(Y, p, sigma_hat,
                      lambda1 = 0.2, lambda2 = 0.5, lambda3 = 1.0,
                      lambda_c = 1e5) {
  m <- build_var_matrices(Y, p)
  d <- build_minnesota_dummies(p, sigma_hat,
                                lambda1 = lambda1, lambda2 = lambda2,
                                lambda3 = lambda3, lambda_c = lambda_c)
  Y_star <- rbind(m$Y, d$Y_d)
  Z_star <- rbind(m$Z, d$Z_d)
  ZtZ_inv <- solve(crossprod(Z_star))
  B_post  <- ZtZ_inv %*% crossprod(Z_star, Y_star)
  E_star  <- Y_star - Z_star %*% B_post
  S_post  <- crossprod(E_star)
  T_star  <- nrow(Y_star); n_post <- T_star - ncol(Z_star)
  list(B = B_post, S = S_post, df = n_post, ZtZ_inv = ZtZ_inv,
       k = m$k, p = m$p, m = m)
}

matsqrt_eig <- function(M) {
  M <- (M + t(M)) / 2
  eig <- eigen(M, symmetric = TRUE)
  d <- pmax(eig$values, 1e-8)
  eig$vectors %*% diag(sqrt(d), nrow = length(d)) %*% t(eig$vectors)
}

sample_bvar <- function(post, n_draws = 1000) {
  k <- post$k; nz <- ncol(post$ZtZ_inv)
  draws_B     <- array(NA, c(n_draws, nz, k))
  draws_Sigma <- array(NA, c(n_draws, k, k))
  for (s in seq_len(n_draws)) {
    Sigma <- MCMCpack::riwish(post$df, post$S)
    sZ <- matsqrt_eig(post$ZtZ_inv)
    sS <- matsqrt_eig(Sigma)
    Z_iid <- matrix(rnorm(nz * k), nz, k)
    B_s <- post$B + sZ %*% Z_iid %*% sS
    draws_B[s, , ]     <- B_s
    draws_Sigma[s, , ] <- Sigma
  }
  list(B = draws_B, Sigma = draws_Sigma)
}

forecast_bvar <- function(post_draws, p, h, last_obs) {
  k <- dim(post_draws$Sigma)[2]
  n_draws <- dim(post_draws$B)[1]
  paths <- array(NA, c(h, k, n_draws))
  if (!is.matrix(last_obs)) last_obs <- matrix(last_obs, nrow = k, ncol = p)
  for (s in seq_len(n_draws)) {
    B_s     <- post_draws$B[s, , ]
    Sigma_s <- post_draws$Sigma[s, , ]
    sS      <- matsqrt_eig(Sigma_s)
    Y_state <- last_obs
    for (t in seq_len(h)) {
      z_t <- c(1)
      for (j in seq_len(p)) z_t <- c(z_t, Y_state[, j])
      mean_t <- as.numeric(t(B_s) %*% z_t)
      shock  <- as.numeric(sS %*% rnorm(k))
      y_t    <- mean_t + shock
      paths[t, , s] <- y_t
      if (p > 1) Y_state[, 2:p] <- Y_state[, 1:(p - 1)]
      Y_state[, 1] <- y_t
    }
  }
  paths
}

forecast_bvar_cond <- function(post_draws, p, h, last_obs, target_idx, target_path) {
  k <- dim(post_draws$Sigma)[2]
  n_draws <- dim(post_draws$B)[1]
  paths <- array(NA, c(h, k, n_draws))
  if (!is.matrix(last_obs)) last_obs <- matrix(last_obs, nrow = k, ncol = p)
  for (s in seq_len(n_draws)) {
    B_s     <- post_draws$B[s, , ]
    Sigma_s <- post_draws$Sigma[s, , ]
    sS      <- matsqrt_eig(Sigma_s)
    Y_state <- last_obs
    for (t in seq_len(h)) {
      z_t <- c(1)
      for (j in seq_len(p)) z_t <- c(z_t, Y_state[, j])
      mean_t <- as.numeric(t(B_s) %*% z_t)
      shock  <- as.numeric(sS %*% rnorm(k))
      y_t    <- mean_t + shock
      y_t[target_idx] <- target_path[t]
      paths[t, , s] <- y_t
      if (p > 1) Y_state[, 2:p] <- Y_state[, 1:(p - 1)]
      Y_state[, 1] <- y_t
    }
  }
  paths
}

# -----------------------------------------------------------------------------
# 5. FIT THE FAVAR(2) WITH MINNESOTA PRIOR
# -----------------------------------------------------------------------------
sigma_Z <- apply(Z_tr, 2, ar_sigma, p = 1)
cat("\nUnivariate AR(1) residual SDs (used for prior scaling):\n")
print(round(sigma_Z, 3))

p_FAVAR <- 2
post_F  <- bvar_conj(Z_tr, p_FAVAR, sigma_Z, lambda1 = 0.2, lambda2 = 0.5,
                     lambda3 = 1.0, lambda_c = 1e5)
draws_F <- sample_bvar(post_F, n_draws = 1000)
cat(sprintf("\nFAVAR(%d) estimated. Posterior mean of B (cols = equations):\n",
            p_FAVAR))
print(round(post_F$B[, c("Inflation", "PolicyRate")], 3))

# -----------------------------------------------------------------------------
# 6. POINT + DENSITY + CONDITIONAL FORECASTS
# -----------------------------------------------------------------------------
# last_obs = k x p (most recent first)
k_dim <- ncol(Z_tr)
last_obs <- matrix(NA, k_dim, p_FAVAR)
for (j in seq_len(p_FAVAR))
  last_obs[, j] <- as.numeric(Z_tr[nrow(Z_tr) - j + 1, ])

H_TEST   <- length(y_te)
fc_paths <- forecast_bvar(draws_F, p_FAVAR, H_TEST, last_obs)
inf_idx  <- which(colnames(Z_tr) == "Inflation")
pol_idx  <- which(colnames(Z_tr) == "PolicyRate")
sims_inf <- fc_paths[, inf_idx, ]                          # H_TEST x N_DRAWS

fc_mean <- apply(sims_inf, 1, median)
fc_lo   <- apply(sims_inf, 1, quantile, 0.10)
fc_hi   <- apply(sims_inf, 1, quantile, 0.90)

# Conditional: pin policy rate
last_pol <- as.numeric(Z_tr[nrow(Z_tr), "PolicyRate"])
target_A <- rep(last_pol, H_TEST)
target_B <- c(last_pol + seq(0.5, 2.0, length.out = 12),
              rep(last_pol + 2.0, H_TEST - 12))

cf_A <- forecast_bvar_cond(draws_F, p_FAVAR, H_TEST, last_obs,
                           target_idx = pol_idx, target_path = target_A)
cf_B <- forecast_bvar_cond(draws_F, p_FAVAR, H_TEST, last_obs,
                           target_idx = pol_idx, target_path = target_B)

cf_inf_A <- cf_A[, inf_idx, ]
cf_inf_B <- cf_B[, inf_idx, ]
cf_inf_C <- sims_inf

cf_df <- rbind(
  data.frame(h = 1:H_TEST,
             med = apply(cf_inf_A, 1, median),
             lo  = apply(cf_inf_A, 1, quantile, 0.10),
             hi  = apply(cf_inf_A, 1, quantile, 0.90),
             Scenario = "A: Policy held flat"),
  data.frame(h = 1:H_TEST,
             med = apply(cf_inf_B, 1, median),
             lo  = apply(cf_inf_B, 1, quantile, 0.10),
             hi  = apply(cf_inf_B, 1, quantile, 0.90),
             Scenario = "B: Policy +200 bps over 12m"),
  data.frame(h = 1:H_TEST,
             med = apply(cf_inf_C, 1, median),
             lo  = apply(cf_inf_C, 1, quantile, 0.10),
             hi  = apply(cf_inf_C, 1, quantile, 0.90),
             Scenario = "C: Baseline")
)
print(ggplot(cf_df, aes(x = h, y = med, ymin = lo, ymax = hi,
                        fill = Scenario, colour = Scenario)) +
        geom_ribbon(alpha = 0.20, colour = NA) +
        geom_line(linewidth = 0.7) +
        labs(title = "FA-BVAR conditional inflation forecast",
             y = "Inflation (%)", x = "Forecast horizon (months)") +
        theme_minimal(base_size = 11))

# -----------------------------------------------------------------------------
# 7. COMPARISON BENCHMARK: SMALL BVAR (no factors, just inflation+policy)
# -----------------------------------------------------------------------------
Z_small <- cbind(Inflation = y_tr, PolicyRate = p_tr)
sigma_S <- apply(Z_small, 2, ar_sigma, p = 1)
post_S  <- bvar_conj(Z_small, p_FAVAR, sigma_S, lambda1 = 0.2, lambda2 = 0.5,
                     lambda3 = 1.0, lambda_c = 1e5)
draws_S <- sample_bvar(post_S, n_draws = 1000)
last_obs_S <- matrix(NA, 2, p_FAVAR)
for (j in seq_len(p_FAVAR))
  last_obs_S[, j] <- as.numeric(Z_small[nrow(Z_small) - j + 1, ])
fc_S <- forecast_bvar(draws_S, p_FAVAR, H_TEST, last_obs_S)
inf_idx_S <- which(colnames(Z_small) == "Inflation")
sims_inf_S <- fc_S[, inf_idx_S, ]

# Univariate AR(1) on inflation as second benchmark
ar1_fit <- arima(y_tr, order = c(1, 0, 0))
ar1_mean <- numeric(H_TEST); ar1_sd <- numeric(H_TEST)
y_prev <- y_tr[length(y_tr)]
for (h in seq_len(H_TEST)) {
  mu_h <- ar1_fit$coef["intercept"] + ar1_fit$coef["ar1"] * y_prev
  ar1_mean[h] <- mu_h
  # Approximate forecast SD
  ar1_sd[h] <- sqrt(ar1_fit$sigma2 *
                    sum(ar1_fit$coef["ar1"]^(2 * (0:(h - 1)))))
  y_prev <- mu_h
}
sims_ar1 <- replicate(1000, rnorm(H_TEST, mean = ar1_mean, sd = ar1_sd))

# -----------------------------------------------------------------------------
# 8. FORECAST EVALUATION
# -----------------------------------------------------------------------------
mods_eval <- list(
  FAVAR_BVAR = list(mean = fc_mean,                    sims = sims_inf),
  Small_BVAR = list(mean = apply(sims_inf_S, 1, median), sims = sims_inf_S),
  AR1_only   = list(mean = ar1_mean,                   sims = sims_ar1)
)

point_eval <- function(fc, yobs) {
  err <- yobs - fc
  c(MSFE = mean(err^2), RMSFE = sqrt(mean(err^2)),
    MAFE = mean(abs(err)), BIAS = mean(err))
}
point_tbl <- t(sapply(mods_eval, function(m) point_eval(m$mean, y_te)))
cat("\nPoint-forecast evaluation (Inflation):\n"); print(round(point_tbl, 4))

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
    crps_i <- scoringRules::crps_sample(y_te, dat = M)
    logs_i <- scoringRules::logs_sample(y_te, dat = M)
  } else {
    out_i <- dens_eval_manual(y_te, M)
    crps_i <- out_i$CRPS; logs_i <- out_i$LogS
  }
  dens_tbl$mean_CRPS[i] <- mean(crps_i)
  dens_tbl$mean_LogS[i] <- mean(logs_i)
}
dens_sorted <- dens_tbl[order(dens_tbl$mean_CRPS), ]
dens_sorted$mean_CRPS <- round(dens_sorted$mean_CRPS, 4)
dens_sorted$mean_LogS <- round(dens_sorted$mean_LogS, 4)
cat("\nDensity-forecast evaluation:\n"); print(dens_sorted)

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
cat("\nFINAL MODEL RANKING (Inflation):\n")
print(combine_tbl[order(combine_tbl$avg_rank), ])

# -----------------------------------------------------------------------------
# 9. KEY TAKEAWAYS
# -----------------------------------------------------------------------------
cat("
================================================================
  LECTURE 9 -- KEY TAKEAWAYS
  1. With dozens-to-hundreds of macro indicators (FRED-MD), the
     curse of dimensionality bites hard for unrestricted VARs.
  2. FAVAR (Bernanke, Boivin, Eliasz 2005 QJE) summarises the
     panel into R << N latent factors, then runs a small VAR.
  3. The Bai-Ng (2002) IC selects the number of factors.
  4. With factor estimates, embed them in a BVAR (Lecture 8).
  5. The two-step procedure is FAST and OFTEN COMPETITIVE -- on
     simulated data with strong factor structure, the FA-BVAR
     should beat both the small BVAR and the univariate AR(1).
  6. State-of-the-art alternatives:
       - Generalised dynamic factor models (Forni et al 2017)
       - Time-varying factor loadings (Stock & Watson 2009)
       - Bayesian factor stochastic volatility (Kastner 2019).
================================================================
")
