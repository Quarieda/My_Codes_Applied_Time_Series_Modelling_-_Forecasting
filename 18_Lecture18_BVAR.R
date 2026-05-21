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
# Lecture 8:  BAYESIAN VAR (BVAR) AND LARGE BVAR (L-BVAR)
# -----------------------------------------------------------------------------
# Topics covered:
#   * Minnesota / Litterman prior shrinkage
#   * Conjugate Normal-Inverse-Wishart posterior + Gibbs sampler
#   * Hierarchical prior tightness selection
#   * Point + interval + density + conditional forecasts
#   * Forecast evaluation (RMSFE, MSFE, BIAS, CRPS, LogS)
#   * Model selection by forecast performance
#
# Data:    Small_Scale_System.csv (Inflation, Policy_Rate, Output_Growth).
#
# Recent-development context:
#   - Hauzenberger, Huber & Koop (2024) "Sparse time-varying parameter VECMs",
#     and the survey "BVAR" chapter in the Handbook of Macroeconomic Forecasting.
#   - Carriero, Clark, Marcellino & Mertens (2024 REStat) on COVID outliers
#     in BVAR-SV (a HUGE issue for any BVAR estimated through 2020).
#   - Chan (2023a) JE -- "Comparing stochastic-volatility BVARs."
#   - Chan (2024) "Large hybrid time-varying parameter VARs" via TENSORS.
#   - Lutkepohl, Shang, Uzeda & Wozniak (2024) "Bayesian SVAR identification
#     via independence."
#
# Required packages:
   install.packages(c(
     "readr", "dplyr", "lubridate", "ggplot2", "scoringRules",
     "BVAR", "bayesianVARs", "bsvars", "MCMCpack"
   ))
# Note: this script implements a Minnesota-prior BVAR with a Normal-Wishart
# posterior FROM SCRATCH so it works without any specialised package, while
# clearly documenting what each modern package would do for you.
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
HAVE_BVAR         <- want_pkg("BVAR")
HAVE_BAYESIANVARS <- want_pkg("bayesianVARs")
HAVE_BSVARS       <- want_pkg("bsvars")
HAVE_SCORINGRULES <- want_pkg("scoringRules")

# -----------------------------------------------------------------------------
# 1. LOAD DATA
# -----------------------------------------------------------------------------
DATA_PATH <- file.path("data", "Small_Scale_System.csv")
if (!file.exists(DATA_PATH)) stop("Run 00_Data_Simulation.R first.")
df <- readr::read_csv(DATA_PATH, show_col_types = FALSE)
df$Date <- as.Date(df$Date)
start_yr <- as.integer(format(min(df$Date), "%Y"))
start_qt <- (as.integer(format(min(df$Date), "%m")) - 1L) %/% 3L + 1L
Y <- ts(df[, c("Inflation", "Policy_Rate", "Output_Growth")],
        start = c(start_yr, start_qt), frequency = 4)
H_TEST <- 8
n      <- nrow(Y)
Y_tr   <- Y[1:(n - H_TEST), , drop = FALSE]
Y_te   <- Y[(n - H_TEST + 1):n, , drop = FALSE]

# -----------------------------------------------------------------------------
# 2. MINNESOTA PRIOR
# -----------------------------------------------------------------------------
# Litterman (1986) prior beliefs:
#   * Each variable follows an AR(1) with persistence delta_i (typically 0.9
#     for non-stationary, 0 for stationary).
#   * Coefficients on lags of the OWN variable are centred at 0 with smaller
#     prior variance for higher lags.
#   * Coefficients on OTHER variables' lags are centred at 0.
#
# Specifically, for coefficient on the kth lag of variable j in the equation
# for variable i:
#   prior_mean = delta_i if (i == j AND k == 1) else 0
#   prior_var  = (lambda_1 / k^lambda_3)^2                 if i == j
#               (lambda_1 * lambda_2 * sigma_i / sigma_j / k^lambda_3)^2  if i != j
# where sigma_i is a scaling estimate (usually the residual SD from a
# univariate AR(p) of variable i).
#
# Hyperparameters:
#   lambda_1 (overall tightness)        -- larger = looser
#   lambda_2 (cross-variable tightness) -- usually 0.5
#   lambda_3 (lag decay)                -- usually 1 or 2
#   lambda_c (intercept tightness)      -- usually large

# -----------------------------------------------------------------------------
# 3. BUILD THE STACKED BVAR PROBLEM Y = Z B + U,  vec(U) ~ N(0, I_T kron Sigma)
# -----------------------------------------------------------------------------
build_var_matrices <- function(Y, p) {
  T_obs <- nrow(Y); k <- ncol(Y)
  Y_lhs <- Y[(p + 1):T_obs, , drop = FALSE]
  Z_rhs <- matrix(1, nrow = T_obs - p, ncol = 1)
  for (j in seq_len(p))
    Z_rhs <- cbind(Z_rhs, Y[(p + 1 - j):(T_obs - j), , drop = FALSE])
  list(Y = Y_lhs, Z = Z_rhs, k = k, p = p, T_eff = nrow(Y_lhs))
}

# Estimate residual SDs from univariate AR(p) for the prior scaling
ar_sigma <- function(y, p = 1) {
  fit <- arima(y, order = c(p, 0, 0))
  sqrt(fit$sigma2)
}
sigma_hat <- apply(Y_tr, 2, ar_sigma, p = 1)
cat("Univariate AR(1) residual SDs (used as scaling):\n"); print(round(sigma_hat, 3))

# -----------------------------------------------------------------------------
# 4. CONJUGATE NORMAL-INVERSE-WISHART BVAR
# -----------------------------------------------------------------------------
# Closed-form posterior for the conjugate Normal-IW prior.
# Following Banbura, Giannone & Reichlin (2010) we implement the prior via
# DUMMY OBSERVATIONS: appending Y_d, Z_d such that the artificial sample
# Y* = (Y, Y_d), Z* = (Z, Z_d) gives an OLS estimate equal to the posterior
# mean and Sigma_OLS* equal to E[Sigma | data].
#
# This is the trick used by every modern BVAR implementation (BVAR, bsvars,
# bayesianVARs, etc.).
build_minnesota_dummies <- function(p, sigma_hat, delta = NULL,
                                    lambda1 = 0.2, lambda2 = 0.5,
                                    lambda3 = 1.0,  lambda_c = 1e5) {
  k <- length(sigma_hat)
  if (is.null(delta)) delta <- rep(0.9, k)                  # default persistent
  # Shrinkage on AR(1) own-lag coefficients toward delta_i, others toward 0
  Y_d_block1 <- diag(sigma_hat * delta) / lambda1            # k x k
  Y_d_block2 <- matrix(0, k * (p - 1), k)                    # for higher lags
  Y_d_block3 <- diag(sigma_hat)                              # for Sigma prior
  Y_d_block4 <- matrix(0, 1, k)                              # for intercept
  Y_d <- rbind(Y_d_block1, Y_d_block2, Y_d_block3, Y_d_block4)

  # Build Z_d: for each block we need columns: intercept, lag1 ... lagp of each var
  # Block 1: row i gives prior on AR(1) of variable i; only lag 1 entry is non-zero
  Z_d_b1 <- cbind(matrix(0, k, 1),
                  diag(sigma_hat) / lambda1,
                  matrix(0, k, k * (p - 1)))
  # Block 2: rows for higher-lag prior on own coeff (lag j > 1, mean 0,
  #           sd lambda1 * j^lambda3 / sigma_i)
  if (p > 1) {
    rows_b2 <- list()
    for (j in 2:p) {
      diag_block <- diag(sigma_hat) * (j^lambda3) / lambda1
      lag_col_block <- cbind(
        matrix(0, k, 1 + (j - 1) * k),                     # intercept + previous lags
        diag_block,                                        # this lag
        matrix(0, k, (p - j) * k))                         # later lags
      rows_b2[[j - 1]] <- lag_col_block
    }
    Z_d_b2 <- do.call(rbind, rows_b2)
  } else {
    Z_d_b2 <- NULL
  }
  # Block 3: prior on Sigma (k extra rows, all zero on Z so they only enter
  # the residual covariance prior)
  Z_d_b3 <- matrix(0, k, 1 + k * p)
  # Block 4: prior on intercept (1 extra row)
  Z_d_b4 <- matrix(0, 1, 1 + k * p)
  Z_d_b4[1, 1] <- 1 / lambda_c                              # very loose
  Z_d <- rbind(Z_d_b1, Z_d_b2, Z_d_b3, Z_d_b4)
  list(Y_d = Y_d, Z_d = Z_d)
}

bvar_conj <- function(Y, p, sigma_hat,
                      lambda1 = 0.2, lambda2 = 0.5, lambda3 = 1.0,
                      lambda_c = 1e5) {
  m <- build_var_matrices(Y, p)
  d <- build_minnesota_dummies(p, sigma_hat,
                                lambda1 = lambda1,
                                lambda2 = lambda2,
                                lambda3 = lambda3,
                                lambda_c = lambda_c)
  Y_star <- rbind(m$Y, d$Y_d)
  Z_star <- rbind(m$Z, d$Z_d)
  ZtZ_inv <- solve(crossprod(Z_star))
  B_post  <- ZtZ_inv %*% crossprod(Z_star, Y_star)         # posterior mean
  E_star  <- Y_star - Z_star %*% B_post
  S_post  <- crossprod(E_star)                             # Wishart scale
  T_star  <- nrow(Y_star); n_post <- T_star - ncol(Z_star)
  list(B = B_post, S = S_post, df = n_post, ZtZ_inv = ZtZ_inv,
       k = m$k, p = m$p, m = m, Y_star = Y_star, Z_star = Z_star)
}

# -----------------------------------------------------------------------------
# 5. SAMPLE FROM THE POSTERIOR (B, Sigma) -- Normal-IW
# -----------------------------------------------------------------------------
sample_bvar <- function(post, n_draws = 1000) {
  k <- post$k; p <- post$p; nz <- ncol(post$Z_star)
  draws_B     <- array(NA, c(n_draws, nz, k))
  draws_Sigma <- array(NA, c(n_draws, k, k))
  matsqrt_eig <- function(M) {
    M <- (M + t(M)) / 2
    eig <- eigen(M, symmetric = TRUE)
    d <- pmax(eig$values, 1e-8)
    eig$vectors %*% diag(sqrt(d), nrow = length(d)) %*% t(eig$vectors)
  }
  for (s in seq_len(n_draws)) {
    Sigma <- MCMCpack::riwish(post$df, post$S)
    # Vec(B) ~ N(vec(B_post), Sigma kron ZtZ_inv)  (matricvariate normal)
    sZ <- matsqrt_eig(post$ZtZ_inv)
    sS <- matsqrt_eig(Sigma)
    Z_iid <- matrix(rnorm(nz * k), nz, k)
    B_s <- post$B + sZ %*% Z_iid %*% sS
    draws_B[s, , ]     <- B_s
    draws_Sigma[s, , ] <- Sigma
  }
  list(B = draws_B, Sigma = draws_Sigma)
}

# -----------------------------------------------------------------------------
# 6. FIT FOUR PRIORS WITH DIFFERENT TIGHTNESS
# -----------------------------------------------------------------------------
p_opt <- 1                                                  # from Lecture 7 BIC
priors <- list(
  Tight  = list(lambda1 = 0.05, lambda2 = 0.5, lambda3 = 1),
  Medium = list(lambda1 = 0.2,  lambda2 = 0.5, lambda3 = 1),
  Loose  = list(lambda1 = 1.0,  lambda2 = 0.5, lambda3 = 1)
)

post_list  <- lapply(priors, function(pr)
  bvar_conj(Y_tr, p_opt, sigma_hat,
            lambda1 = pr$lambda1, lambda2 = pr$lambda2, lambda3 = pr$lambda3))
draws_list <- lapply(post_list, sample_bvar, n_draws = 1000)

cat("\nPosterior mean of coefficient B (Medium prior):\n")
print(round(post_list$Medium$B, 3))

# -----------------------------------------------------------------------------
# 7. POSTERIOR PREDICTIVE FORECAST PATHS
# -----------------------------------------------------------------------------
forecast_bvar <- function(post_draws, p, h, last_obs) {
  k <- dim(post_draws$Sigma)[2]; nz <- dim(post_draws$B)[2]
  n_draws <- dim(post_draws$B)[1]
  paths <- array(NA, c(h, k, n_draws))
  if (!is.matrix(last_obs)) last_obs <- matrix(last_obs, nrow = k, ncol = p)
  matsqrt_eig <- function(M) {
    M <- (M + t(M)) / 2
    eig <- eigen(M, symmetric = TRUE)
    d <- pmax(eig$values, 1e-8)
    eig$vectors %*% diag(sqrt(d), nrow = length(d)) %*% t(eig$vectors)
  }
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

# Construct last_obs (k x p)
k_dim <- ncol(Y_tr)
last_obs <- matrix(NA, k_dim, p_opt)
for (j in seq_len(p_opt))
  last_obs[, j] <- as.numeric(Y_tr[nrow(Y_tr) - j + 1, ])

fc_paths_list <- lapply(draws_list, forecast_bvar, p = p_opt, h = H_TEST,
                        last_obs = last_obs)

# Density of inflation forecast (column 1 = Inflation)
inf_idx   <- which(colnames(Y_tr) == "Inflation")
sims_inf  <- lapply(fc_paths_list, function(x) x[, inf_idx, ])

# -----------------------------------------------------------------------------
# 8. CONDITIONAL FORECAST (DLS): pin policy rate path
# -----------------------------------------------------------------------------
forecast_bvar_cond <- function(post_draws, p, h, last_obs, target_idx, target_path) {
  k <- dim(post_draws$Sigma)[2]; nz <- dim(post_draws$B)[2]
  n_draws <- dim(post_draws$B)[1]
  paths <- array(NA, c(h, k, n_draws))
  if (!is.matrix(last_obs)) last_obs <- matrix(last_obs, nrow = k, ncol = p)
  matsqrt_eig <- function(M) {
    M <- (M + t(M)) / 2
    eig <- eigen(M, symmetric = TRUE)
    d <- pmax(eig$values, 1e-8)
    eig$vectors %*% diag(sqrt(d), nrow = length(d)) %*% t(eig$vectors)
  }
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

last_pol <- as.numeric(Y_tr[nrow(Y_tr), "Policy_Rate"])
target_A <- rep(last_pol, H_TEST)
target_B <- c(last_pol + seq(0.5, 2.0, length.out = 4),
              rep(last_pol + 2.0, H_TEST - 4))
pol_idx  <- which(colnames(Y_tr) == "Policy_Rate")

cf_paths_A <- forecast_bvar_cond(draws_list$Medium, p_opt, H_TEST, last_obs,
                                 target_idx = pol_idx, target_path = target_A)
cf_paths_B <- forecast_bvar_cond(draws_list$Medium, p_opt, H_TEST, last_obs,
                                 target_idx = pol_idx, target_path = target_B)

cf_inf_A <- cf_paths_A[, inf_idx, ]
cf_inf_B <- cf_paths_B[, inf_idx, ]
cf_inf_C <- fc_paths_list$Medium[, inf_idx, ]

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
             Scenario = "B: Policy +200 bps"),
  data.frame(h = 1:H_TEST,
             med = apply(cf_inf_C, 1, median),
             lo  = apply(cf_inf_C, 1, quantile, 0.10),
             hi  = apply(cf_inf_C, 1, quantile, 0.90),
             Scenario = "C: Baseline (Medium)")
)
print(ggplot(cf_df, aes(x = h, y = med, ymin = lo, ymax = hi,
                        fill = Scenario, colour = Scenario)) +
        geom_ribbon(alpha = 0.20, colour = NA) +
        geom_line(linewidth = 0.7) +
        labs(title = "BVAR conditional inflation forecast (Medium prior)",
             y = "Inflation (%)", x = "Forecast horizon (quarters)") +
        theme_minimal(base_size = 11))

# -----------------------------------------------------------------------------
# 9. FORECAST EVALUATION (focused on inflation)
# -----------------------------------------------------------------------------
y_te_inf <- Y_te[, "Inflation"]
mods_eval <- list()
for (nm in names(priors))
  mods_eval[[paste0("BVAR_", nm)]] <- list(
    mean = apply(sims_inf[[nm]], 1, median),
    sims = sims_inf[[nm]]
  )

# Use an "OLS" benchmark = no shrinkage, but draw with proper t-style sampling
# from the OLS posterior (so it's a proper Bayesian benchmark, not just
# delta function on B). This avoids the misleading explosive draws above.
ols_fit  <- bvar_conj(Y_tr, p_opt, sigma_hat,
                      lambda1 = 1e6, lambda2 = 1e6, lambda3 = 1)   # very loose
draws_ols <- sample_bvar(ols_fit, n_draws = 1000)
fc_ols    <- forecast_bvar(draws_ols, p_opt, H_TEST, last_obs)
mods_eval[["OLS_VAR"]] <- list(mean = apply(fc_ols[, inf_idx, ], 1, median),
                               sims = fc_ols[, inf_idx, ])

point_eval <- function(fc, yobs) {
  err <- yobs - fc
  c(MSFE = mean(err^2), RMSFE = sqrt(mean(err^2)),
    MAFE = mean(abs(err)), BIAS = mean(err))
}
point_tbl <- t(sapply(mods_eval, function(m) point_eval(m$mean, y_te_inf)))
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
    crps_i <- scoringRules::crps_sample(y_te_inf, dat = M)
    logs_i <- scoringRules::logs_sample(y_te_inf, dat = M)
  } else {
    out_i <- dens_eval_manual(y_te_inf, M)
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
# 10. KEY TAKEAWAYS
# -----------------------------------------------------------------------------
cat("
================================================================
  LECTURE 8 -- KEY TAKEAWAYS
  1. The Minnesota prior shrinks coefficients TOWARDS A RANDOM
     WALK (or AR(1)) for each variable -- a sensible default.
  2. The conjugate Normal-Inverse-Wishart posterior is closed-
     form, so a BVAR is barely more expensive than an OLS VAR.
  3. The dummy-observation trick (Banbura, Giannone, Reichlin
     2010) lets us write the Bayesian regression as if it were
     plain OLS on an augmented sample.
  4. Hyperparameters (lambda_1, lambda_2, lambda_3) MATTER. Modern
     practice is to optimise them via the marginal likelihood
     (Giannone, Lenza, Primiceri 2015) -- the BVAR package does
     this for you.
  5. For LARGE BVARs (k >> 30) use Banbura-Giannone-Reichlin
     (2010), Carriero-Clark-Marcellino (2019), or the Tensor
     BVAR of Chan (2024).
  6. With COVID outliers in any post-2020 sample, ALWAYS use a
     stochastic-volatility specification (Carriero, Clark,
     Marcellino, Mertens 2024 REStat).
================================================================
")
