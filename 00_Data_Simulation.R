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
# Script:  00_Data_Simulation.R
# Purpose: Simulate three datasets used across the inflation-forecasting course
#            (1) Chaotic_Data       -- monthly, used in Lectures 1, 4, 5, 6
#            (2) NonChaotic_Data    -- monthly, used in Lectures 2 and 3
#            (3) Small_Scale_System -- quarterly (inflation, policy rate, output growth)
#                                      used in Lectures 7 and 8
# Author:  Inflation-Forecasting Training Series
# Note:    Lecture 9 uses the Bernanke-Boivin-Eliasz (2005) FAVAR data of 130
#          variables; that dataset is NOT simulated here -- it is downloaded
#          inside the Lecture 9 script itself.
# =============================================================================

# -----------------------------------------------------------------------------
# 0. House-keeping
# -----------------------------------------------------------------------------
rm(list = ls())              # clear the workspace so the script always starts clean
set.seed(20251231L)          # set a reproducibility seed (any integer is fine)

# Resolve a writable "data" directory next to this script. We try the project
# layout first; otherwise we fall back to the working directory.
# (Edit DATA_DIR if you keep your data in a different place.)
DATA_DIR <- file.path(getwd(), "data")
if (!dir.exists(DATA_DIR)) dir.create(DATA_DIR, recursive = TRUE, showWarnings = FALSE)

# -----------------------------------------------------------------------------
# 1. CHAOTIC DATA  -- monthly inflation with all the "ugly" features
#    Required features (as per the training brief):
#       a. Missing values
#       b. Outliers
#       c. Structural breaks (mean and variance shifts)
#       d. Large skewness and excess kurtosis
#       e. Trend + time trend
#       f. Long-enough monthly span
# -----------------------------------------------------------------------------

# Time grid: 30 years of monthly data, 1995-Jan to 2024-Dec (T = 360)
n_chaotic   <- 360                                          # number of monthly observations
date_grid_c <- seq(from = as.Date("1995-01-01"),            # first month
                   by   = "month",
                   length.out = n_chaotic)                  # length = T

# A small linear time trend -- mild drift in inflation
trend_c <- 0.01 * seq_len(n_chaotic)                        # 0.01 ppt per month

# Persistence: AR(1) with a regime-dependent autoregressive coefficient
phi1_low  <- 0.55                                           # AR(1) coef in the "calm" regime
phi1_high <- 0.92                                           # AR(1) coef in the "crisis" regime

# Define structural-break dates (used to switch mean and variance)
# Three regimes: low-inflation (1995-2007), crisis (2008-2014), post-crisis high (2015-2024)
regime <- rep(1L, n_chaotic)                                # default regime = 1
regime[date_grid_c >= as.Date("2008-01-01") &
       date_grid_c <  as.Date("2015-01-01")] <- 2L          # regime 2: crisis years
regime[date_grid_c >= as.Date("2015-01-01")] <- 3L          # regime 3: post-crisis high

mean_by_regime <- c(`1` = 3.0, `2` = 8.5, `3` = 14.0)       # regime-specific unconditional means
sd_by_regime   <- c(`1` = 0.6, `2` = 1.8, `3` = 1.2)        # regime-specific innovation SDs

# Skewed, heavy-tailed innovations -- a Student-t base with a positive-skew mixture
# component. Combining the two guarantees both visible skewness AND positive excess
# kurtosis (heavier-than-Gaussian tails).
draw_skew_heavy <- function(n, sd_t) {
  # 80% mass from a (rescaled) Student-t with df = 5 (already heavy-tailed),
  # 20% mass from a positive-mean Gaussian "spike" (creates right-skew).
  df_t <- 5                                                  # Student-t degrees of freedom
  # Rescale t-draws to have SD ~= sd_t:  Var(t_df) = df/(df-2)
  t_draws <- rt(n, df = df_t) * sd_t / sqrt(df_t / (df_t - 2))
  z       <- rbinom(n, 1, 0.20)                              # mixture indicator
  eps     <- (1 - z) * t_draws +
                  z  * rnorm(n, mean = 2.5 * sd_t, sd = 1.5 * sd_t)
  return(eps)
}

# Recursive AR(1) simulation conditional on regime
y_chaotic <- numeric(n_chaotic)                             # storage vector
y_chaotic[1] <- mean_by_regime[regime[1]]                   # initialize at regime mean
for (t in 2:n_chaotic) {
  phi_t   <- ifelse(regime[t] == 2L, phi1_high, phi1_low)   # higher persistence in crisis
  mu_t    <- mean_by_regime[regime[t]]                      # regime mean
  sd_t    <- sd_by_regime[regime[t]]                        # regime sd
  shock_t <- draw_skew_heavy(1, sd_t)                       # heavy-tailed/skewed shock
  # AR(1) deviation form: y_t - mu = phi*(y_{t-1} - mu) + eps
  y_chaotic[t] <- mu_t + phi_t * (y_chaotic[t - 1] - mu_t) + shock_t
}

# Add the small trend on top of the regime-switching AR(1)
y_chaotic <- y_chaotic + trend_c

# Inject explicit additive outliers (e.g., COVID-shock-like spikes)
outlier_idx <- c(125, 180, 304, 305, 320)                   # arbitrary spike months
y_chaotic[outlier_idx] <- y_chaotic[outlier_idx] +
                         c(8.0, -6.0, 12.0, 11.5, 9.0)      # large positive/negative outliers

# Inject missing values (~3% of the sample) at random positions
missing_idx <- sample(seq_len(n_chaotic), size = floor(0.03 * n_chaotic))
y_chaotic[missing_idx] <- NA_real_                          # mark as NA

# Build the final data frame for export
chaotic_df <- data.frame(
  Date      = date_grid_c,
  Inflation = y_chaotic,
  Regime    = regime
)

# Quick sanity print: skewness and kurtosis (computed by hand to avoid extra deps)
y_complete <- y_chaotic[!is.na(y_chaotic)]
y_centered <- y_complete - mean(y_complete)
sk <- mean(y_centered^3) / (mean(y_centered^2)^1.5)
ku <- mean(y_centered^4) / (mean(y_centered^2)^2)           # raw kurtosis (Pearson)
cat("Chaotic_Data summary:\n")
cat(sprintf("  n = %d, missing = %d, mean = %.2f, sd = %.2f\n",
            length(y_chaotic), sum(is.na(y_chaotic)),
            mean(y_complete), sd(y_complete)))
cat(sprintf("  skewness = %.3f, excess kurtosis = %.3f (full series)\n", sk, ku - 3))

# Per-regime moments -- shows that within-regime tails are heavy/skewed even when
# the unconditional kurtosis looks low because of the multimodal (regime-mixture)
# distribution. This is the more meaningful diagnostic for downstream forecasting.
for (r in 1:3) {
  y_r <- y_chaotic[regime == r & !is.na(y_chaotic)]
  y_c <- y_r - mean(y_r)
  sk_r <- mean(y_c^3) / (mean(y_c^2)^1.5)
  ku_r <- mean(y_c^4) / (mean(y_c^2)^2)
  cat(sprintf("  regime %d: n = %d, mean = %.2f, sd = %.2f, skew = %.3f, ex-kurt = %.3f\n",
              r, length(y_r), mean(y_r), sd(y_r), sk_r, ku_r - 3))
}

# Save to CSV
write.csv(chaotic_df,
          file = file.path(DATA_DIR, "Chaotic_Data.csv"),
          row.names = FALSE)
cat("  -> Saved Chaotic_Data.csv\n\n")


# -----------------------------------------------------------------------------
# 2. NON-CHAOTIC DATA  -- monthly inflation + monthly oil price (Lectures 2 & 3)
#    Required features:
#       a. Stable, no missing observations
#       b. No structural breaks
#       c. No significant skew / heavy tails
#       d. Long monthly span
#       e. Includes seasonality
#       f. Oil price as an exogenous regressor X (used in Lecture 3 as ARIMAX/SARIMAX)
# -----------------------------------------------------------------------------

# Time grid: 25 years of monthly data, 2000-Jan to 2024-Dec (T = 300)
n_nc       <- 300
date_grid_nc <- seq(from = as.Date("2000-01-01"),
                    by = "month",
                    length.out = n_nc)

month_idx  <- as.integer(format(date_grid_nc, "%m"))         # 1..12 month index

# Deterministic seasonal pattern (12-month, smooth, small amplitude)
seasonal_amp <- 0.3                                          # amplitude in percentage points
seasonal     <- seasonal_amp * sin(2 * pi * month_idx / 12) +
                0.15            * cos(2 * pi * month_idx / 12)

# 1) Simulate oil-price log-changes as a stable AR(1) (small, well-behaved)
oil_phi   <- 0.40                                            # AR(1) coef -- moderate
oil_mean  <- 0.0                                             # zero-mean log-change
oil_sigma <- 0.04                                            # ~4% monthly SD (mild)
oil_log_ch <- numeric(n_nc)
oil_log_ch[1] <- 0
for (t in 2:n_nc) {
  oil_log_ch[t] <- oil_mean +
                   oil_phi * (oil_log_ch[t - 1] - oil_mean) +
                   rnorm(1, mean = 0, sd = oil_sigma)
}
# Construct an oil-price LEVEL series by exponentiating the cumulative log-changes
# This produces a positive series resembling crude oil prices in USD/barrel
oil_price <- 60 * exp(cumsum(oil_log_ch))                    # start near $60/bbl

# 2) Simulate inflation as a SARIMA-like process driven (weakly) by oil
#    y_t = mu + phi * (y_{t-1} - mu) + theta * eps_{t-12} + beta * dlog(oil_t) + eps_t
mu_nc    <- 2.0                                              # long-run inflation mean
phi_nc   <- 0.55                                             # AR(1) coef -- well below unity
theta_nc <- 0.30                                             # 12-month MA seasonal coef
beta_oil <- 0.50                                             # pass-through from oil log-change
sigma_nc <- 0.20                                             # innovation SD -- small/stable

eps_nc   <- rnorm(n_nc, mean = 0, sd = sigma_nc)             # Gaussian innovations
y_nc     <- numeric(n_nc)
y_nc[1]  <- mu_nc + seasonal[1]                              # initial value
for (t in 2:n_nc) {
  ma_term   <- if (t > 12) theta_nc * eps_nc[t - 12] else 0  # seasonal MA(12) term
  y_nc[t]   <- mu_nc +
               phi_nc * (y_nc[t - 1] - mu_nc) +
               ma_term +
               beta_oil * oil_log_ch[t] +
               seasonal[t] +
               eps_nc[t]
}

nonchaotic_df <- data.frame(
  Date         = date_grid_nc,
  Inflation    = y_nc,
  Oil_Price    = oil_price,                                  # exogenous regressor (level)
  Oil_LogChg   = oil_log_ch                                  # also keep the log-change
)

# Quick sanity print
y_centered_nc <- y_nc - mean(y_nc)
sk_nc <- mean(y_centered_nc^3) / (mean(y_centered_nc^2)^1.5)
ku_nc <- mean(y_centered_nc^4) / (mean(y_centered_nc^2)^2)
cat("NonChaotic_Data summary:\n")
cat(sprintf("  n = %d, missing = %d, mean = %.2f, sd = %.2f\n",
            length(y_nc), sum(is.na(y_nc)), mean(y_nc), sd(y_nc)))
cat(sprintf("  skewness = %.3f, excess kurtosis = %.3f\n", sk_nc, ku_nc - 3))

write.csv(nonchaotic_df,
          file = file.path(DATA_DIR, "NonChaotic_Data.csv"),
          row.names = FALSE)
cat("  -> Saved NonChaotic_Data.csv\n\n")


# -----------------------------------------------------------------------------
# 3. SMALL-SCALE SYSTEM  -- quarterly: inflation, policy rate, output growth
#    Used in Lectures 7 (SVAR) and 8 (BVAR / L-BVAR).
#    Generated from a small structural VAR(2) model so that the data exhibit
#    economically reasonable cross-dynamics (a la FRED-QD).
# -----------------------------------------------------------------------------

# Time grid: 35 years of quarterly data, 1990-Q1 to 2024-Q4 (T = 140)
n_q        <- 140
date_grid_q <- seq(from = as.Date("1990-01-01"),
                   by = "quarter",
                   length.out = n_q)

# Reduced-form VAR(2) coefficients for (Inflation, Policy_Rate, Output_Growth)
# The matrices were chosen by hand to give a stable (eigenvalues < 1) system with
# realistic-looking impulse responses for an emerging-market-style economy.
A1 <- matrix(c( 0.55,  0.10, -0.05,        # row 1: equation for Inflation
                0.20,  0.75,  0.05,        # row 2: equation for Policy_Rate
               -0.10, -0.05,  0.50),       # row 3: equation for Output_Growth
             nrow = 3, byrow = TRUE)
A2 <- matrix(c( 0.05,  0.05,  0.00,
                0.05,  0.10,  0.00,
                0.00,  0.00,  0.10),
             nrow = 3, byrow = TRUE)

# Reduced-form innovation covariance (positive definite, modest cross-correlation)
Sigma_u <- matrix(c(0.25, 0.05, -0.03,
                    0.05, 0.40, -0.02,
                   -0.03,-0.02,  0.30),
                  nrow = 3, byrow = TRUE)
chol_S  <- chol(Sigma_u)                                     # Cholesky for sampling

# Long-run means (constant + intercept implies these unconditional means)
mu_q   <- c(Inflation = 4.0, Policy_Rate = 6.0, Output_Growth = 2.5)

# Pre-allocate matrix Y (3 columns)
Y <- matrix(0, nrow = n_q, ncol = 3)
Y[1, ] <- mu_q
Y[2, ] <- mu_q

# Simulate the VAR(2) recursively using deviations from the means
for (t in 3:n_q) {
  dev1 <- Y[t - 1, ] - mu_q                                  # lag-1 deviation
  dev2 <- Y[t - 2, ] - mu_q                                  # lag-2 deviation
  shock <- as.numeric(t(chol_S) %*% rnorm(3))                # ~ N(0, Sigma_u)
  Y[t, ] <- mu_q + A1 %*% dev1 + A2 %*% dev2 + shock
}
colnames(Y) <- names(mu_q)

small_scale_df <- data.frame(
  Date          = date_grid_q,
  Inflation     = Y[, "Inflation"],
  Policy_Rate   = Y[, "Policy_Rate"],
  Output_Growth = Y[, "Output_Growth"]
)

cat("Small_Scale_System summary:\n")
fmt_q <- function(d) {
  yr <- as.integer(format(d, "%Y"))
  qt <- (as.integer(format(d, "%m")) - 1L) %/% 3L + 1L
  sprintf("%d-Q%d", yr, qt)
}
cat(sprintf("  n = %d, frequency = quarterly, span = %s to %s\n",
            n_q, fmt_q(min(date_grid_q)), fmt_q(max(date_grid_q))))
cat(sprintf("  Means -> Inf: %.2f, Pol: %.2f, Out: %.2f\n",
            mean(small_scale_df$Inflation),
            mean(small_scale_df$Policy_Rate),
            mean(small_scale_df$Output_Growth)))

write.csv(small_scale_df,
          file = file.path(DATA_DIR, "Small_Scale_System.csv"),
          row.names = FALSE)
cat("  -> Saved Small_Scale_System.csv\n\n")

cat("=== All datasets generated successfully. ===\n")
cat("Files saved in: ", DATA_DIR, "\n", sep = "")
