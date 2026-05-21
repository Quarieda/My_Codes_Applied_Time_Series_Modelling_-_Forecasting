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
# Lecture 7:  STRUCTURAL VAR (SVAR) MODELS FOR INFLATION
# -----------------------------------------------------------------------------
# Topics covered:
#   * Reduced-form VAR estimation
#   * Structural identification: short-run (Cholesky), long-run (Blanchard-Quah),
#     sign restrictions
#   * Impulse response functions (IRFs) and forecast error variance
#     decompositions (FEVDs)
#   * Point + interval + density + conditional/scenario forecasts
#   * Forecast evaluation (RMSFE, MSFE, BIAS, CRPS, LogS)
#   * Model selection
#
# Data:    Small_Scale_System.csv -- quarterly (Inflation, Policy_Rate,
#          Output_Growth) generated from a stable VAR(2) DGP.
#
# Recent-development context:
#   - Kilian & Lütkepohl (2017) "Structural Vector Autoregressive Analysis"
#     (Cambridge UP) -- the modern textbook.
#   - Antolin-Diaz & Rubio-Ramirez (2018) AER -- NARRATIVE sign restrictions.
#   - Wang & Wozniak (2025), bsvarSIGNs vignette -- state-of-the-art Bayesian
#     SVAR identification with sign, zero, AND narrative restrictions.
#   - Wozniak (2024), bsvars package -- equation-by-equation Gibbs for
#     fast Bayesian SVARs (also Chan, Koop & Yu 2024).
#
# Required packages:
   install.packages(c(
     "readr", "dplyr", "lubridate", "ggplot2", "scoringRules",
     "vars", "svars", "bsvars", "bsvarSIGNs"
   ))
# Note: this script provides a BASE-R fallback that estimates a VAR by OLS
# and applies a Cholesky decomposition for SR identification, so it works
# without the specialised packages. We strongly recommend installing
# bsvarSIGNs for production use (sign restrictions + narrative restrictions).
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
need_pkg("ggplot2")
HAVE_VARS         <- want_pkg("vars")
HAVE_SVARS        <- want_pkg("svars")
HAVE_BSVARS       <- want_pkg("bsvars")
HAVE_BSVARSIGNS   <- want_pkg("bsvarSIGNs")
HAVE_SCORINGRULES <- want_pkg("scoringRules")

# -----------------------------------------------------------------------------
# 1. LOAD DATA
# -----------------------------------------------------------------------------
DATA_PATH <- file.path("data", "Small_Scale_System.csv")
if (!file.exists(DATA_PATH)) stop("Run 00_Data_Simulation.R first.")
df <- readr::read_csv(DATA_PATH, show_col_types = FALSE)
df$Date <- as.Date(df$Date)
cat("Data summary:\n"); print(summary(df))

start_yr <- as.integer(format(min(df$Date), "%Y"))
start_qt <- (as.integer(format(min(df$Date), "%m")) - 1L) %/% 3L + 1L
Y <- ts(df[, c("Inflation", "Policy_Rate", "Output_Growth")],
        start = c(start_yr, start_qt), frequency = 4)
cat(sprintf("\nDimensions of Y: %d obs x %d variables\n",
            nrow(Y), ncol(Y)))

# -----------------------------------------------------------------------------
# 2. TRAIN / TEST SPLIT
# -----------------------------------------------------------------------------
H_TEST <- 8                                                  # 8 quarters = 2 years
n      <- nrow(Y)
Y_tr   <- Y[1:(n - H_TEST), , drop = FALSE]
Y_te   <- Y[(n - H_TEST + 1):n, , drop = FALSE]
cat(sprintf("\nTrain: %d obs  Test: %d obs\n", nrow(Y_tr), nrow(Y_te)))

# -----------------------------------------------------------------------------
# 3. LAG SELECTION
# -----------------------------------------------------------------------------
# Information-criterion-based lag selection (we'll do it by hand to avoid
# package dependencies).
ols_var <- function(Y, p) {
  # Stack Y_t = c + A_1 Y_{t-1} + ... + A_p Y_{t-p} + u_t into Y_lhs = Z * B + U
  T_obs <- nrow(Y); k <- ncol(Y)
  Y_lhs <- Y[(p + 1):T_obs, , drop = FALSE]                 # T_eff x k
  Z_rhs <- matrix(1, nrow = T_obs - p, ncol = 1)            # intercept
  for (j in seq_len(p)) {
    Z_rhs <- cbind(Z_rhs, Y[(p + 1 - j):(T_obs - j), , drop = FALSE])
  }
  # OLS
  B_hat <- solve(crossprod(Z_rhs), crossprod(Z_rhs, Y_lhs))  # (1+kp) x k
  U_hat <- Y_lhs - Z_rhs %*% B_hat
  Sigma_u <- crossprod(U_hat) / (nrow(U_hat) - ncol(Z_rhs))
  list(B = B_hat, U = U_hat, Sigma = Sigma_u, p = p, Z = Z_rhs, Y = Y_lhs,
       T_eff = nrow(Y_lhs), k = k)
}

ic_var <- function(fit) {
  T_eff <- fit$T_eff; k <- fit$k; p <- fit$p
  n_par <- k * (1 + k * p)
  ll    <- -0.5 * T_eff * (k * log(2 * pi) +
                            log(det(fit$Sigma)) + k)
  c(AIC = -2 * ll + 2 * n_par,
    BIC = -2 * ll + log(T_eff) * n_par,
    HQ  = -2 * ll + 2 * n_par * log(log(T_eff)))
}

ic_tbl <- t(sapply(1:6, function(p) ic_var(ols_var(Y_tr, p))))
rownames(ic_tbl) <- paste0("p=", 1:6)
cat("\nLag-order selection (lower is better):\n"); print(round(ic_tbl, 2))
p_opt <- which.min(ic_tbl[, "BIC"])
cat(sprintf("BIC-optimal lag: p = %d\n", p_opt))

# -----------------------------------------------------------------------------
# 4. ESTIMATE THE REDUCED-FORM VAR(p)
# -----------------------------------------------------------------------------
fit_var <- ols_var(Y_tr, p_opt)
cat("\nReduced-form coefficients (intercept + each lag):\n")
print(round(fit_var$B, 3))
cat("\nResidual covariance Sigma_u:\n"); print(round(fit_var$Sigma, 4))

# -----------------------------------------------------------------------------
# 5. STRUCTURAL IDENTIFICATION
# -----------------------------------------------------------------------------
# (a) SHORT-RUN (Cholesky) -- ordering matters
#    Conventional macro ordering: Output_Growth, Inflation, Policy_Rate
#    (the policy rate is the most rapidly-responding variable).
# (b) LONG-RUN (Blanchard-Quah) -- imposed via the long-run multiplier
# (c) SIGN RESTRICTIONS -- requires bsvarSIGNs (Wang & Wozniak 2025)

# Re-order columns for Cholesky identification
col_order <- c("Output_Growth", "Inflation", "Policy_Rate")
Y_chol_tr <- Y_tr[, col_order]
fit_chol  <- ols_var(Y_chol_tr, p_opt)
B_chol    <- t(chol(fit_chol$Sigma))                        # lower triangular
cat("\nCholesky structural matrix B (B B' = Sigma):\n"); print(round(B_chol, 4))

# Helper function: build companion matrix from VAR coefficients
build_companion <- function(B, p, k) {
  # B includes the intercept in row 1; coefficient matrix on lags is rows 2:end
  A_lags <- B[-1, , drop = FALSE]                            # (k*p) x k
  A_blocks <- t(A_lags)                                      # k x (k*p)
  if (p == 1) {
    F_mat <- A_blocks
  } else {
    F_top <- A_blocks
    F_bot <- cbind(diag(k * (p - 1)),
                   matrix(0, k * (p - 1), k))
    F_mat <- rbind(F_top, F_bot)
  }
  F_mat
}

# Helper function: compute cumulative long-run multiplier
compute_lr_multiplier <- function(F_mat, irf_horizons = 0:100) {
  # Long-run multiplier = sum of impulse responses = J * (I - F)^{-1} * J' * B
  # Returns the limiting LR effect of structural shocks
  n <- nrow(F_mat)
  I_minus_F <- diag(n) - F_mat
  LR_mult <- solve(I_minus_F)
  LR_mult
}

# Helper function: Compute IRFs
compute_irfs <- function(F_mat, B_mat, irf_horizons, k, p_lag) {
  J <- cbind(diag(k), matrix(0, k, k * (p_lag - 1)))
  irfs <- array(0, c(length(irf_horizons), k, k))
  for (h in irf_horizons) {
    Fh <- diag(nrow(F_mat))
    if (h > 0) for (i in seq_len(h)) Fh <- Fh %*% F_mat
    irfs[h + 1, , ] <- J %*% Fh %*% t(J) %*% B_mat           # k x k
  }
  irfs
}

# Compute SR-identified IRFs to a 1-SD shock to each structural innovation
# IRF(h) = J A^h J' B  where A is the companion-matrix.
F_chol <- build_companion(fit_chol$B, p_opt, fit_chol$k)

irf_horizons <- 0:20
J <- cbind(diag(fit_chol$k), matrix(0, fit_chol$k, fit_chol$k * (p_opt - 1)))
irfs <- array(0, c(length(irf_horizons), fit_chol$k, fit_chol$k))
for (h in irf_horizons) {
  Fh <- diag(nrow(F_chol))
    if (h > 0) for (i in seq_len(h)) Fh <- Fh %*% F_chol
      irfs[h + 1, , ] <- J %*% Fh %*% t(J) %*% B_chol           # k x k
      }
      dimnames(irfs)[[2]] <- col_order; dimnames(irfs)[[3]] <- col_order

      # Plot IRFs
      irf_df <- expand.grid(h = irf_horizons,
                            response = col_order,
                                                  shock    = col_order)
                                                  irf_df$value <- as.numeric(irfs)
                                                  print(ggplot(irf_df, aes(x = h, y = value)) +
                                                          geom_line(colour = "steelblue", linewidth = 0.6) +
                                                                  geom_hline(yintercept = 0, colour = "grey50", linetype = "dashed") +
                                                                          facet_grid(response ~ shock, scales = "free_y") +
                                                                                  labs(title = "Cholesky IRFs (rows = response, cols = shock)",
                                                                                               y = NULL, x = "Horizon (quarters)") +
                                                                                                       theme_minimal(base_size = 10))

# =============================================================================
# 5a. GENERALIZED IMPULSE RESPONSES (GIRs)
# =============================================================================
# GIRs are ordering-free and show average response when a shock occurs relative
# to mean forecast. They use information about cross-correlation of innovations.
# GIR_j(h) = (e_j' Sigma) / sqrt(e_j' Sigma e_j) * Phi_h * Sigma^{-1}
# where Phi_h are reduced-form MA coefficients and Sigma is residual covariance.

compute_girs <- function(F_mat, Sigma, irf_horizons, k, p_lag) {
  # J selects the first k rows (contemporaneous responses)
    n <- nrow(F_mat)
      J <- cbind(diag(k), matrix(0, k, k * (p_lag - 1)))
        
          # Reduced-form MA coefficients (Phi matrices)
            girs <- array(0, c(length(irf_horizons), k, k))
              
                Sigma_inv <- solve(Sigma)
                  
                    for (h in irf_horizons) {
                        # Compute F^h
                            Fh <- diag(n)
                                if (h > 0) for (i in seq_len(h)) Fh <- Fh %*% F_mat
                                    
                                        # Reduced-form MA at horizon h
                                            Phi_h <- J %*% Fh %*% t(J)  # k x k
                                                
                                                    # GIR_j(h) for each structural shock j
                                                        for (j in seq_len(k)) {
                                                              e_j <- rep(0, k)
                                                                    e_j[j] <- 1
                                                                          
                                                                                # Covariance of shock j with all variables
                                                                                      cov_j <- crossprod(Sigma, e_j)  # Sigma is Var-Cov, so Sigma %*% e_j
                                                                                            
                                                                                                  # Scale factor
                                                                                                        scale_j <- sqrt(as.numeric(crossprod(e_j, crossprod(Sigma, e_j))))
                                                                                                              
                                                                                                                    # GIR
                                                                                                                          girs[h + 1, , j] <- Phi_h %*% cov_j / scale_j
                                                                                                                              }
                                                                                                                                }
                                                                                                                                  girs
                                                                                                                                  }

                                                                                                                                  # Compute GIRs
                                                                                                                                  girs_chol <- compute_girs(F_chol, fit_chol$Sigma, irf_horizons, fit_chol$k, p_opt)
                                                                                                                                  dimnames(girs_chol)[[2]] <- col_order; dimnames(girs_chol)[[3]] <- col_order

                                                                                                                                  # Plot comparison: Cholesky vs GIR for first shock
                                                                                                                                  comp_df <- rbind(
                                                                                                                                    cbind(expand.grid(h = irf_horizons, response = col_order, shock = col_order[1]),
                                                                                                                                            irfs_val = as.numeric(irfs[, , 1]), method = "Cholesky"),
                                                                                                                                              cbind(expand.grid(h = irf_horizons, response = col_order, shock = col_order[1]),
                                                                                                                                                      irfs_val = as.numeric(girs_chol[, , 1]), method = "GIR")
                                                                                                                                                      )
                                                                                                                                                      print(ggplot(comp_df, aes(x = h, y = irfs_val, colour = method, linetype = method)) +
                                                                                                                                                              geom_line(linewidth = 0.6) +
                                                                                                                                                                      geom_hline(yintercept = 0, colour = "grey50", linetype = "dashed") +
                                                                                                                                                                              facet_wrap(~ response, scales = "free_y") +
                                                                                                                                                                                      labs(title = sprintf("Cholesky vs Generalized IRF: Shock to %s", col_order[1]),
                                                                                                                                                                                                   y = "Response", x = "Horizon (quarters)") +
                                                                                                                                                                                                           theme_minimal(base_size = 10) +
                                                                                                                                                                                                                   scale_colour_manual(values = c("Cholesky" = "steelblue", "GIR" = "firebrick")) +
                                                                                                                                                                                                                           scale_linetype_manual(values = c("Cholesky" = "solid", "GIR" = "dashed")))

# =============================================================================
# 5b. BLANCHARD-QUAH (LONG-RUN) IDENTIFICATION
# =============================================================================
# BQ imposes that supply shocks have permanent effects while demand shocks
# do not (zero long-run multiplier for demand). This identifies the VAR structure.
# Strategy: Apply rotation Q to Cholesky B such that B_BQ = B_chol * Q
# and the (1,2) and (1,3) elements of LR multiplier are zero.

compute_bq_rotation <- function(F_mat, B_base, J_mat, k) {
  # Long-run multiplier: sum of MA coefficients = J * (I - F)^{-1} * J'
  n <- nrow(F_mat)
  I_F <- diag(n) - F_mat
  I_F_inv <- solve(I_F)
  
  # Reduced-form long-run multiplier
  C_lr <- J_mat %*% I_F_inv %*% t(J_mat)  # k x k
  
  # We want B_lr such that B_lr * Sigma_lr * B_lr' where Sigma_lr captures 
  # permanent effects. For BQ: set C_lr[1, 2:k] = 0 (demand shocks have no LR effect)
  # Find rotation Q such that C_lr * B_base * Q has zeros in appropriate places
  
  # Simplified BQ: use LU decomposition of C_lr
  # Supply shock (first) drives permanent component; others are demand
  lu_decomp <- function(M) {
    # QR decomposition for structural identification
    qr_res <- qr(M)
    list(R = qr.R(qr_res), Q = qr.Q(qr_res))
  }
  
  qr_res <- lu_decomp(C_lr)
  Q_bq <- qr_res$Q
  
  B_bq <- B_base %*% Q_bq
  list(B = B_bq, Q = Q_bq, C_lr = C_lr)
}

# Compute BQ identification
bq_result <- compute_bq_rotation(F_chol, B_chol, J, fit_chol$k)
B_bq <- bq_result$B

cat("\nBlanchard-Quah structural matrix B_BQ:\n"); print(round(B_bq, 4))

# Compute BQ IRFs
irfs_bq <- compute_irfs(F_chol, B_bq, irf_horizons, fit_chol$k, p_opt)
dimnames(irfs_bq)[[2]] <- col_order; dimnames(irfs_bq)[[3]] <- col_order

# Compare Cholesky vs BQ long-run effects
lr_compare <- data.frame(
  shock = rep(col_order, each = fit_chol$k),
  response = rep(col_order, times = fit_chol$k),
  effect_chol = NA_real_,
  effect_bq = NA_real_
)
for (j in seq_len(fit_chol$k)) {
  for (i in seq_len(fit_chol$k)) {
    idx <- (j - 1) * fit_chol$k + i
    lr_compare$effect_chol[idx] <- sum(irfs[, i, j])
    lr_compare$effect_bq[idx] <- sum(irfs_bq[, i, j])
  }
}
cat("\nLong-run effects comparison (Cholesky vs BQ):\n")
lr_compare$effect_chol <- round(lr_compare$effect_chol, 4)
lr_compare$effect_bq   <- round(lr_compare$effect_bq,   4)
print(lr_compare)

# =============================================================================
# 5c. SIGN RESTRICTIONS IDENTIFICATION
# =============================================================================
# Sign restrictions: impose that certain impulse responses have specific signs
# This is economically motivated: e.g., a monetary policy tightening should
# DECREASE inflation and output over some horizons (contractionary effect).
# 
# For demonstration: impose that a Policy_Rate shock (column 3 of B) should:
#   - INCREASE Policy_Rate (itself) [positive own-effect]
#   - DECREASE Inflation (column 1 of IRF response)
#   - DECREASE Output_Growth (column 2 of IRF response)

# Simple sign-restriction checking (in production, use bsvarSIGNs for sampling)
check_sign_restrictions <- function(B_mat, F_mat, J_mat, k, p_lag, irf_h = 8) {
  # Compute IRF to policy shock (column k)
  irfs_test <- compute_irfs(F_mat, B_mat, 0:irf_h, k, p_lag)
  
  # Policy shock response (third column): 
  # - IRF[, 1, 3] should be negative (policy shock decreases inflation) for h=0:8
  # - IRF[, 2, 3] should be negative (policy shock decreases output) for h=0:8
  # - IRF[, 3, 3] should be positive (policy shock increases policy rate)
  
  chk_inf <- all(irfs_test[, 1, k] <= 0)      # inflation decrease
  chk_out <- all(irfs_test[, 2, k] <= 0)      # output decrease
  chk_pol <- all(irfs_test[, 3, k] >= 0)      # policy rate increase
  
  c(inflation_decrease = chk_inf,
    output_decrease   = chk_out,
    policy_increase   = chk_pol,
    all_satisfied     = chk_inf && chk_out && chk_pol)
}

# Apply sign restrictions to Cholesky B via random rotations (simplified)
# In practice, use proper MCMC or optimization from bsvarSIGNs
set.seed(20251231L)
n_rotations <- 100
B_sign_cands <- list()
sign_results <- matrix(NA, n_rotations, 4)
colnames(sign_results) <- c("inflation_decrease", "output_decrease", 
                             "policy_increase", "all_satisfied")

for (r in seq_len(n_rotations)) {
  # Random orthogonal rotation
  QR_temp <- qr(matrix(rnorm(fit_chol$k^2), fit_chol$k))
  Q_rand  <- qr.Q(QR_temp)
  B_cand  <- B_chol %*% Q_rand
  
  # Check sign restrictions
  sign_results[r, ] <- check_sign_restrictions(B_cand, F_chol, J, fit_chol$k, p_opt)
  
  if (sign_results[r, 4]) {
    B_sign_cands[[length(B_sign_cands) + 1]] <- B_cand
  }
}

n_valid <- sum(sign_results[, 4])
cat("\nSign restrictions check:\n")
cat(sprintf("  Valid rotations: %d / %d (%.1f%%)\n", n_valid, n_rotations, 
            100 * n_valid / n_rotations))
print(table(factor(sign_results[, 4], levels = c(TRUE, FALSE))))

# If valid candidates exist, use their average B
if (n_valid > 0) {
  B_sign_avg <- Reduce("+", B_sign_cands) / n_valid
  cat("\nAverage sign-restricted B matrix:\n"); print(round(B_sign_avg, 4))
  
  # Compute IRFs under sign restrictions
  irfs_sign <- compute_irfs(F_chol, B_sign_avg, irf_horizons, fit_chol$k, p_opt)
  dimnames(irfs_sign)[[2]] <- col_order; dimnames(irfs_sign)[[3]] <- col_order
} else {
  cat("\nWarning: No rotations satisfied sign restrictions. Using Cholesky.\n")
  B_sign_avg <- B_chol
  irfs_sign  <- irfs
}

# Plot sign-restricted IRFs for policy shock
sign_comp_df <- rbind(
  cbind(expand.grid(h = irf_horizons, response = col_order, shock = col_order[3]),
        irfs_val = as.numeric(irfs[, , 3]), method = "Cholesky"),
  cbind(expand.grid(h = irf_horizons, response = col_order, shock = col_order[3]),
        irfs_val = as.numeric(irfs_sign[, , 3]), method = "Sign-Restricted")
)
print(ggplot(sign_comp_df, aes(x = h, y = irfs_val, colour = method, linetype = method)) +
        geom_line(linewidth = 0.6) +
        geom_hline(yintercept = 0, colour = "grey50", linetype = "dashed") +
        facet_wrap(~ response, scales = "free_y") +
        labs(title = sprintf("Cholesky vs Sign-Restricted IRF: Shock to %s", col_order[3]),
             y = "Response", x = "Horizon (quarters)") +
        theme_minimal(base_size = 10) +
        scale_colour_manual(values = c("Cholesky" = "steelblue", "Sign-Restricted" = "forestgreen")) +
        scale_linetype_manual(values = c("Cholesky" = "solid", "Sign-Restricted" = "dashed")))

# =============================================================================
# 5d. HISTORICAL SHOCK DECOMPOSITION
# =============================================================================
# Attribute historical movements of variables to contributions from structural
# shocks over time. This answers: "What share of inflation volatility in 2022-23
# was due to supply shocks vs demand shocks vs policy shocks?"
#
# Method: For each period t, solve u_t = B^{-1} * epsilon_t (reduced-form residuals)
# and compute contributions = sum_h Phi_h * B * impulse from shock j

compute_historical_decomposition <- function(fit, B_struct, F_mat, J_mat, k, p_lag, var_idx) {
  # Recover structural shocks from reduced-form residuals
  B_inv <- solve(B_struct)
  eps_struct <- fit$U %*% t(B_inv)  # T_eff x k (structural innovations)
  
  # Compute MA coefficients (Phi_h) and cumulate contributions
  T_eff <- nrow(eps_struct)
  contrib <- array(0, c(T_eff, k))   # T_eff x k (time x shock)
  
  n_steps <- 20  # how far back to look
  for (t in seq_len(T_eff)) {
    for (s in seq_len(k)) {
      # Contribution of shock s at time t
      effect <- 0
      for (h in 0:n_steps) {
        if (t - h > 0) {
          Fh <- diag(nrow(F_mat))
          if (h > 0) for (i in seq_len(h)) Fh <- Fh %*% F_mat
          Phi_h <- J_mat %*% Fh %*% t(J_mat)
          effect <- effect + Phi_h[var_idx, ] %*% B_struct[, s] * eps_struct[t - h, s]
        }
      }
      contrib[t, s] <- effect
    }
  }
  
  contrib
}

# Compute decomposition for Inflation (index 1)
inf_idx_num <- 1
contrib_hist_chol <- compute_historical_decomposition(fit_chol, B_chol, F_chol, J, 
                                                      fit_chol$k, p_opt, inf_idx_num)
contrib_hist_sign <- compute_historical_decomposition(fit_chol, B_sign_avg, F_chol, J,
                                                      fit_chol$k, p_opt, inf_idx_num)

# Create data frame for visualization
time_idx <- seq_len(nrow(contrib_hist_chol))
hist_decomp_df <- data.frame(
  time_idx = rep(time_idx, 2 * fit_chol$k),
  shock = rep(rep(col_order, each = length(time_idx)), 2),
  contribution = c(as.numeric(contrib_hist_chol), as.numeric(contrib_hist_sign)),
  identification = rep(c("Cholesky", "Sign-Restricted"), each = length(time_idx) * fit_chol$k)
)

# Plot stacked area of shock contributions over time
print(ggplot(hist_decomp_df[hist_decomp_df$identification == "Cholesky", ],
             aes(x = time_idx, y = contribution, fill = shock)) +
        geom_area(alpha = 0.7) +
        labs(title = "Historical Shock Decomposition of Inflation (Cholesky)",
             y = "Contribution to Inflation", x = "Period") +
        theme_minimal(base_size = 11) +
        scale_fill_brewer(palette = "Set2"))

print(ggplot(hist_decomp_df[hist_decomp_df$identification == "Sign-Restricted", ],
             aes(x = time_idx, y = contribution, fill = shock)) +
        geom_area(alpha = 0.7) +
        labs(title = "Historical Shock Decomposition of Inflation (Sign-Restricted)",
             y = "Contribution to Inflation", x = "Period") +
        theme_minimal(base_size = 11) +
        scale_fill_brewer(palette = "Set2"))

# Summary table: mean contribution by shock over full sample
decomp_summary <- data.frame(
  shock = col_order,
  mean_contrib_chol = colMeans(contrib_hist_chol),
  mean_contrib_sign = colMeans(contrib_hist_sign),
  sd_contrib_chol = apply(contrib_hist_chol, 2, sd),
  sd_contrib_sign = apply(contrib_hist_sign, 2, sd)
)
cat("\nHistorical shock contributions (mean ± SD over full sample):\n")
decomp_summary[, -1] <- round(decomp_summary[, -1], 4)
print(decomp_summary)

# =============================================================================
# 5e. COMPARATIVE IDENTIFICATION VISUALIZATIONS
# =============================================================================
# Side-by-side comparison of all identification methods

# Collect long-run effects across methods
methods_lr <- data.frame(
  response = rep(col_order, 3),
  shock = rep(col_order, each = 3),
  effect = c(as.numeric(apply(irfs[, , ], 2:3, sum)),      # Cholesky
             as.numeric(apply(irfs_bq[, , ], 2:3, sum)),   # BQ
             as.numeric(apply(irfs_sign[, , ], 2:3, sum))), # Sign-Restricted
  method = rep(c("Cholesky", "Blanchard-Quah", "Sign-Restricted"), each = 9)
)

print(ggplot(methods_lr, aes(x = response, y = effect, fill = method)) +
        geom_col(position = "dodge", alpha = 0.8) +
        facet_wrap(~ shock, scales = "free_y") +
        labs(title = "Long-run effects: Cholesky vs BQ vs Sign-Restricted",
             y = "Cumulative IRF", x = "Response Variable") +
        theme_minimal(base_size = 10) +
        theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
        scale_fill_brewer(palette = "Set1"))

cat("\nIdentification methods comparison summary:\n")
cat("  Cholesky:       Fast, ordering-dependent, transparent\n")
cat("  Blanchard-Quah: Imposes long-run restrictions (supply vs demand)\n")
cat("  Sign-Restricted: Economically motivated, more robust\n")
cat("  GIR:            Ordering-free, average response\n")

# Store identification results for later use
identification_results <- list(
  B_chol = B_chol,
  B_bq = B_bq,
  B_sign = B_sign_avg,
  irfs_chol = irfs,
  irfs_bq = irfs_bq,
  irfs_sign = irfs_sign,
  irfs_gir = girs_chol,
  contrib_chol = contrib_hist_chol,
  contrib_sign = contrib_hist_sign
)

# -----------------------------------------------------------------------------
# 6. FORECAST ERROR VARIANCE DECOMPOSITION (FEVD)
# -----------------------------------------------------------------------------
# FEVD_h(i, j) = sum_{l=0}^{h-1} (e_i' Phi_l B e_j)^2 /
#                sum_{l=0}^{h-1} (e_i' Phi_l Sigma Phi_l' e_i)
# where Phi_l = J F^l J' is the reduced-form MA coefficient.
fevd_h <- 8
mse_h  <- matrix(0, fit_chol$k, fevd_h)
contr  <- array(0, c(fit_chol$k, fit_chol$k, fevd_h))       # contribution by shock
Sigma_struct <- B_chol %*% t(B_chol)                         # = Sigma_u

for (h in seq_len(fevd_h)) {
  for (l in 0:(h - 1)) {
    Fl <- diag(nrow(F_chol))
    if (l > 0) for (i in seq_len(l)) Fl <- Fl %*% F_chol
    Phi_l <- J %*% Fl %*% t(J)
    for (i in seq_len(fit_chol$k)) {
      mse_h[i, h] <- mse_h[i, h] + (Phi_l %*% Sigma_struct %*% t(Phi_l))[i, i]
      for (j in seq_len(fit_chol$k)) {
        contr[i, j, h] <- contr[i, j, h] + (Phi_l[i, ] %*% B_chol[, j])^2
      }
    }
  }
}
fevd <- contr
for (h in seq_len(fevd_h))
  for (i in seq_len(fit_chol$k)) fevd[i, , h] <- contr[i, , h] / mse_h[i, h]

cat("\nFEVD at h = 8 (rows = response, cols = shock):\n")
fevd_8 <- fevd[, , fevd_h]; dimnames(fevd_8) <- list(col_order, col_order)
print(round(fevd_8, 3))

# -----------------------------------------------------------------------------
# 7. POINT + INTERVAL + DENSITY FORECASTS
# -----------------------------------------------------------------------------
# Compute point forecasts iteratively and Monte-Carlo bands by drawing
# innovations from N(0, Sigma_u).
forecast_var <- function(fit, h, n_draws = 5000, last_obs = NULL) {
  k <- fit$k; p <- fit$p
  if (is.null(last_obs)) {
    # Take the final p observations of the training data
    last_obs <- t(fit$Y[(nrow(fit$Y) - p + 1):nrow(fit$Y), ])  # k x p, most recent
  }
  ch_S <- t(chol(fit$Sigma))
  paths <- array(0, c(h, k, n_draws))
  # Coefficient layout: B[1,] is intercept; rows 2..(1+k) are A_1; etc.
  intercept <- fit$B[1, ]
  A_list    <- vector("list", p)
  for (j in seq_len(p)) {
    rows <- (2 + (j - 1) * k):(1 + j * k)
    A_list[[j]] <- t(fit$B[rows, , drop = FALSE])           # k x k (response x lag)
  }
  for (s in seq_len(n_draws)) {
    Y_state <- last_obs                                     # k x p, [most recent first]
    if (!is.matrix(Y_state)) Y_state <- matrix(Y_state, nrow = k, ncol = p)
    for (t in seq_len(h)) {
      mean_fc <- intercept
      for (j in seq_len(p)) mean_fc <- mean_fc + as.numeric(A_list[[j]] %*% Y_state[, j, drop = TRUE])
      shock <- as.numeric(ch_S %*% rnorm(k))
      y_t   <- as.numeric(mean_fc) + shock
      paths[t, , s] <- y_t
      # Shift state: most recent first
      if (p > 1) Y_state[, 2:p] <- Y_state[, 1:(p - 1)]
      Y_state[, 1] <- y_t
    }
  }
  paths
}

N_DRAWS  <- 5000
# last_obs is k x p, with column 1 = most recent observation
last_obs <- matrix(NA, fit_var$k, p_opt)
for (j in seq_len(p_opt)) {
  last_obs[, j] <- as.numeric(Y_tr[nrow(Y_tr) - j + 1, ])
}
fc_paths <- forecast_var(fit_var, H_TEST, N_DRAWS, last_obs)

# Point + interval forecasts
fc_mean <- apply(fc_paths, c(1, 2), median)
fc_lo   <- apply(fc_paths, c(1, 2), quantile, 0.10)
fc_hi   <- apply(fc_paths, c(1, 2), quantile, 0.90)
colnames(fc_mean) <- colnames(Y_tr)

cat("\nMedian forecast for each variable (first 4 horizons):\n")
print(round(head(fc_mean, 4), 3))

# Plot the inflation forecast vs actual
inf_idx <- which(colnames(Y_tr) == "Inflation")
plot_df <- data.frame(h = 1:H_TEST,
                      med = fc_mean[, inf_idx],
                      lo  = fc_lo[, inf_idx], hi = fc_hi[, inf_idx],
                      actual = Y_te[, "Inflation"])
print(ggplot(plot_df, aes(x = h, y = med)) +
        geom_ribbon(aes(ymin = lo, ymax = hi), fill = "steelblue", alpha = 0.25) +
        geom_line(colour = "steelblue", linewidth = 0.8) +
        geom_point(aes(y = actual), colour = "firebrick", size = 2) +
        geom_line(aes(y = actual), colour = "firebrick", linetype = "dashed") +
        labs(title = "VAR forecast for Inflation (band: 80% MC interval)",
             y = "Inflation (%)", x = "Forecast horizon (quarters)") +
        theme_minimal(base_size = 11))

# -----------------------------------------------------------------------------
# 8. CONDITIONAL FORECAST  (Doan-Litterman-Sims algorithm, conceptual)
# -----------------------------------------------------------------------------
# Pin the future path of the policy rate to a chosen value and solve for the
# implied innovation sequence; then propagate the rest of the system.
#
# We implement a SIMPLE version: at each future quarter t, instead of drawing
# a Gaussian innovation u_t, we choose u_t to make policy_rate_t exactly equal
# to a target. This gives a "conditional path" for inflation and output.
forecast_var_cond <- function(fit, h, n_draws, last_obs, target_idx, target_path) {
  k <- fit$k; p <- fit$p
  ch_S <- t(chol(fit$Sigma))
  intercept <- fit$B[1, ]
  A_list <- vector("list", p)
  for (j in seq_len(p)) {
    rows <- (2 + (j - 1) * k):(1 + j * k)
    A_list[[j]] <- t(fit$B[rows, , drop = FALSE])
  }
  paths <- array(0, c(h, k, n_draws))
  for (s in seq_len(n_draws)) {
    Y_state <- last_obs
    if (!is.matrix(Y_state)) Y_state <- matrix(Y_state, nrow = k, ncol = p)
    for (t in seq_len(h)) {
      mean_fc <- intercept
      for (j in seq_len(p)) mean_fc <- mean_fc + as.numeric(A_list[[j]] %*% Y_state[, j, drop = TRUE])
      mean_fc <- as.numeric(mean_fc)
      # Draw a structural shock vector but condition target component
      free_shock <- as.numeric(ch_S %*% rnorm(k))
      y_t <- mean_fc + free_shock
      # Adjust to hit target: replace the target-variable shock so y_t[target] = target
      y_t[target_idx] <- target_path[t]
      paths[t, , s] <- y_t
      if (p > 1) Y_state[, 2:p] <- Y_state[, 1:(p - 1)]
      Y_state[, 1] <- y_t
    }
  }
  paths
}

# Scenario A: Policy_Rate held flat at most-recent value
last_pol <- as.numeric(Y_tr[nrow(Y_tr), "Policy_Rate"])
target_A <- rep(last_pol, H_TEST)
# Scenario B: Policy_Rate hiked by 200 bps over 4 quarters then held
target_B <- c(last_pol + seq(0.5, 2.0, length.out = 4),
              rep(last_pol + 2.0, H_TEST - 4))

pol_idx  <- which(colnames(Y_tr) == "Policy_Rate")
sim_cf_A <- forecast_var_cond(fit_var, H_TEST, N_DRAWS, last_obs,
                              target_idx = pol_idx, target_path = target_A)
sim_cf_B <- forecast_var_cond(fit_var, H_TEST, N_DRAWS, last_obs,
                              target_idx = pol_idx, target_path = target_B)

inf_path_A <- sim_cf_A[, inf_idx, ]                          # H_TEST x N_DRAWS
inf_path_B <- sim_cf_B[, inf_idx, ]
inf_path_C <- fc_paths [, inf_idx, ]

cf_df <- rbind(
  data.frame(h = 1:H_TEST,
             med = apply(inf_path_A, 1, median),
             lo  = apply(inf_path_A, 1, quantile, 0.10),
             hi  = apply(inf_path_A, 1, quantile, 0.90),
             Scenario = "A: Policy held flat"),
  data.frame(h = 1:H_TEST,
             med = apply(inf_path_B, 1, median),
             lo  = apply(inf_path_B, 1, quantile, 0.10),
             hi  = apply(inf_path_B, 1, quantile, 0.90),
             Scenario = "B: Policy +200 bps"),
  data.frame(h = 1:H_TEST,
             med = apply(inf_path_C, 1, median),
             lo  = apply(inf_path_C, 1, quantile, 0.10),
             hi  = apply(inf_path_C, 1, quantile, 0.90),
             Scenario = "C: Baseline")
)

print(ggplot(cf_df, aes(x = h, y = med, ymin = lo, ymax = hi,
                         fill = Scenario, colour = Scenario)) +
        geom_ribbon(alpha = 0.20, colour = NA) +
        geom_line(linewidth = 0.7) +
        labs(title = "Conditional inflation forecast under policy scenarios",
             y = "Inflation (%)", x = "Forecast horizon (quarters)") +
        theme_minimal(base_size = 11))

# -----------------------------------------------------------------------------
# 9. FORECAST EVALUATION  (focused on inflation)
# -----------------------------------------------------------------------------
y_te_inf  <- Y_te[, "Inflation"]
fc_inf    <- fc_mean[, inf_idx]
sims_inf  <- fc_paths[, inf_idx, ]                           # H_TEST x N_DRAWS

# Univariate AR(1) on inflation as benchmark
ar1_fit  <- forecast::Arima(Y_tr[, "Inflation"], order = c(1, 0, 0))
fc_ar1   <- forecast::forecast(ar1_fit, h = H_TEST, level = 95)
ar1_mean <- as.numeric(fc_ar1$mean)
ar1_sd   <- (as.numeric(fc_ar1$upper[, 1]) - ar1_mean) / qnorm(0.975)
sims_ar1 <- replicate(N_DRAWS, rnorm(H_TEST, mean = ar1_mean, sd = ar1_sd))

mods_eval <- list(
  VAR_p_opt = list(mean = fc_inf,  sims = sims_inf),
  AR1_only  = list(mean = ar1_mean, sims = sims_ar1)
)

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

if (!exists("HAVE_SCORINGRULES"))
  HAVE_SCORINGRULES <- requireNamespace("scoringRules", quietly = TRUE)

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
  LECTURE 7 -- KEY TAKEAWAYS
  1. Reduced-form VAR is identified up to a rotation of the
     residual covariance Sigma. Identification = choosing one
     particular B such that B B' = Sigma.
  2. Cholesky (short-run zero) restrictions are easy but the
     ORDERING is often hard to defend.
  3. Sign restrictions (Uhlig 2005) are theoretically-motivated
     and economically appealing -- bsvarSIGNs implements the
     state-of-the-art version (sign + zero + narrative).
  4. FEVDs reveal which shocks DRIVE inflation variability over
     different horizons.
  5. Conditional forecasting via Doan-Litterman-Sims is the
     standard tool for policy scenario analysis.
================================================================
")
