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
# Lecture 06:  EXPLORATORY DATA ANALYSIS AND STATIONARITY FOR INFLATION
# -----------------------------------------------------------------------------
# Topics covered:
#   * Plotting and visualizing inflation series
#       - Time plots, rolling statistics, decomposition, seasonality
#   * Theory & Intuition
#       - Strict vs. weak stationarity; unit roots vs. trend stationarity
#   * Stationarity tests:
#       - Augmented Dickey-Fuller (ADF)
#       - Kwiatkowski-Phillips-Schmidt-Shin (KPSS)
#       - Phillips-Perron (PP)
#       - Bai-Perron structural break test
#       - Lee-Strazicich (LS) LM unit-root test with structural breaks
#   * Transformations:
#       - Differencing (first- and seasonal)
#       - Log-returns
#       - Growth rates (month-on-month, year-on-year)
#   * Nonlinear Stationarity Test (KSS -- Kapetanios, Shin & Snell 2003)
#
# Data:    NonChaotic_Data.csv  (monthly inflation series)
#          Chaotic_Data.csv     (monthly; breaks, heavy tails -- for contrast)
#
# Key references:
#   - Dickey & Fuller (1979), JASA -- the ADF test.
#   - Kwiatkowski et al. (1992), JoE -- KPSS test (null = stationarity).
#   - Phillips & Perron (1988), Biometrika -- PP test.
#   - Bai & Perron (1998, 2003), Econometrica / J.Applied Econometrics --
#     multiple structural break tests.
#   - Lee & Strazicich (2003), ReStat -- LM unit-root test with two breaks.
#   - Kapetanios, Shin & Snell (2003), Journal of Econometrics --
#     nonlinear (ESTAR) unit-root / stationarity test.
#   - Stock & Watson (2007), JMCB -- inflation stationarity debate.
#   - Hamilton (1994), "Time Series Analysis" -- ch. 15-17 (unit roots).
#
# Required packages:
install.packages(c(
  "readr", "dplyr", "lubridate", "ggplot2", "tseries",
  "forecast", "urca", "strucchange", "zoo", "patchwork"
))
# Optional (for Lee-Strazicich and KSS):
#   install.packages(c("nls2", "mbreaks"))   # mbreaks covers Bai-Perron too
# =============================================================================


# -----------------------------------------------------------------------------
# 0. HOUSE-KEEPING
# -----------------------------------------------------------------------------
rm(list = ls())
options(scipen = 999)
set.seed(20251231L)

need_pkg <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE))
    stop(sprintf("Required: install.packages('%s')", pkg))
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}
want_pkg <- function(pkg) {
  ok <- requireNamespace(pkg, quietly = TRUE)
  if (ok) suppressPackageStartupMessages(library(pkg, character.only = TRUE))
  invisible(ok)
}

need_pkg("readr");   need_pkg("dplyr");   need_pkg("lubridate")
need_pkg("ggplot2"); need_pkg("forecast"); need_pkg("tseries")
need_pkg("urca");    need_pkg("strucchange"); need_pkg("zoo")
HAVE_PATCHWORK  <- want_pkg("patchwork")
HAVE_MBREAKS    <- want_pkg("mbreaks")      # for Bai-Perron via mbreaks::dotest()

# ── palette ──────────────────────────────────────────────────────────────────
col_main <- "steelblue"
col_alt  <- "firebrick"
col_3rd  <- "forestgreen"

# ── helper: print a section banner ───────────────────────────────────────────
banner <- function(title) {
  cat(sprintf(
    "\n%s\n  %s\n%s\n",
    paste(rep("=", 70), collapse = ""),
    title,
    paste(rep("=", 70), collapse = "")
  ))
}


# =============================================================================
# 1. LOAD AND PREPARE DATA
# =============================================================================
banner("1. LOAD AND PREPARE DATA")

DATA_PATH_NC <- file.path("data", "NonChaotic_Data.csv")
DATA_PATH_C  <- file.path("data", "Chaotic_Data.csv")

if (!file.exists(DATA_PATH_NC))
  stop("Run 00_Data_Simulation.R first to generate NonChaotic_Data.csv")

df_nc <- readr::read_csv(DATA_PATH_NC, show_col_types = FALSE)
df_nc$Date <- as.Date(df_nc$Date)

# Build ts objects
start_yr <- as.integer(format(min(df_nc$Date), "%Y"))
start_mo <- as.integer(format(min(df_nc$Date), "%m"))
y <- ts(df_nc$Inflation, start = c(start_yr, start_mo), frequency = 12)

cat("Observations:", length(y), "\n")
cat("Period:      ", format(min(df_nc$Date), "%b %Y"), "–",
    format(max(df_nc$Date), "%b %Y"), "\n")
cat("Summary:\n"); print(summary(as.numeric(y)))

# Also load Chaotic data if available (for break-heavy illustrations)
HAVE_CHAOTIC <- file.exists(DATA_PATH_C)
if (HAVE_CHAOTIC) {
  df_c  <- readr::read_csv(DATA_PATH_C, show_col_types = FALSE)
  df_c$Date <- as.Date(df_c$Date)
  y_c   <- ts(df_c$Inflation,
              start = c(as.integer(format(min(df_c$Date), "%Y")),
                        as.integer(format(min(df_c$Date), "%m"))),
              frequency = 12)
}


# =============================================================================
# 2. VISUALISING THE INFLATION SERIES
# =============================================================================
banner("2. VISUALISING THE INFLATION SERIES")

# ── 2a. Basic time plot ───────────────────────────────────────────────────────
p1 <- ggplot(df_nc, aes(x = Date, y = Inflation)) +
  geom_line(colour = col_main, linewidth = 0.65) +
  geom_hline(yintercept = mean(df_nc$Inflation, na.rm = TRUE),
             linetype = "dashed", colour = col_alt, linewidth = 0.5) +
  labs(title   = "Monthly Inflation",
       subtitle = paste("Dashed = sample mean (", round(mean(df_nc$Inflation), 2), "%)"),
       x = NULL, y = "Inflation (%)") +
  theme_minimal(base_size = 12)
print(p1)

# ── 2b. Rolling mean and rolling SD (window = 12 months) ─────────────────────
k_roll <- 12
df_nc <- df_nc |>
  dplyr::mutate(
    roll_mean = zoo::rollmean(Inflation, k = k_roll, fill = NA, align = "right"),
    roll_sd   = zoo::rollapply(Inflation, width = k_roll,
                               FUN = sd, fill = NA, align = "right")
  )

p_mean <- ggplot(df_nc, aes(x = Date)) +
  geom_line(aes(y = Inflation), colour = col_main,  linewidth = 0.5, alpha = 0.6) +
  geom_line(aes(y = roll_mean), colour = col_alt,   linewidth = 0.8) +
  labs(title = "Rolling 12-Month Mean", x = NULL, y = "Inflation (%)") +
  theme_minimal(base_size = 12)

p_sd <- ggplot(df_nc, aes(x = Date, y = roll_sd)) +
  geom_line(colour = col_3rd, linewidth = 0.8) +
  labs(title = "Rolling 12-Month Std Dev (proxy for conditional variance)",
       x = NULL, y = "SD (%)") +
  theme_minimal(base_size = 12)

# Print side by side if patchwork is available, otherwise sequentially
if (HAVE_PATCHWORK) {
  print(p_mean / p_sd)
} else {
  print(p_mean); print(p_sd)
}

# ── 2c. Histogram + density overlay ──────────────────────────────────────────
p_hist <- ggplot(df_nc, aes(x = Inflation)) +
  geom_histogram(aes(y = after_stat(density)),
                 bins = 30, fill = col_main, colour = "white", alpha = 0.75) +
  geom_density(colour = col_alt, linewidth = 0.8) +
  stat_function(fun = dnorm, args = list(mean = mean(df_nc$Inflation, na.rm = TRUE),
                                         sd   = sd(df_nc$Inflation, na.rm = TRUE)),
                colour = "black", linetype = "dashed", linewidth = 0.7) +
  labs(title = "Distribution of Monthly Inflation",
       subtitle = "Red = KDE; Dashed = Normal fit",
       x = "Inflation (%)", y = "Density") +
  theme_minimal(base_size = 12)
print(p_hist)

# ── 2d. ACF and PACF ─────────────────────────────────────────────────────────
par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))
acf(y,  lag.max = 48, main = "ACF – Inflation level",  col = col_main)
pacf(y, lag.max = 48, main = "PACF – Inflation level", col = col_main)
par(mfrow = c(1, 1))

# ── 2e. STL decomposition ─────────────────────────────────────────────────────
#   STL (Seasonal and Trend decomposition using Loess) splits the series into
#   trend, seasonal, and remainder components.  A large, slowly-varying trend
#   is consistent with non-stationarity.
stl_fit <- stl(y, s.window = "periodic", robust = TRUE)
plot(stl_fit, main = "STL Decomposition of Monthly Inflation")

# ── 2f. Seasonal subseries plot ───────────────────────────────────────────────
print(
  ggseasonplot(y, year.labels = FALSE, col = rainbow(length(unique(floor(time(y)))))) +
    labs(title = "Seasonal Subseries Plot", y = "Inflation (%)") +
    theme_minimal(base_size = 12)
)

# ── 2g. Box-plot by month (detects seasonal mean shifts) ─────────────────────
df_nc$Month <- factor(format(df_nc$Date, "%b"),
                      levels = month.abb)
p_box <- ggplot(df_nc, aes(x = Month, y = Inflation)) +
  geom_boxplot(fill = col_main, alpha = 0.5, outlier.colour = col_alt) +
  labs(title = "Inflation by Calendar Month",
       x = NULL, y = "Inflation (%)") +
  theme_minimal(base_size = 12)
print(p_box)


# =============================================================================
# 3. THEORY & INTUITION OF STATIONARITY
# =============================================================================
banner("3. THEORY & INTUITION OF STATIONARITY")

cat("
KEY CONCEPTS:
─────────────────────────────────────────────────────────────────────────────
Strict stationarity:
  The joint distribution of (y_t1, ..., y_tk) equals that of
  (y_{t1+h}, ..., y_{tk+h}) for all t1,...,tk, h, k.

Weak (covariance) stationarity [required for ARMA models]:
  (i)  E[y_t]           = μ           (constant mean)
  (ii) Var(y_t)         = σ²          (constant, finite variance)
  (iii)Cov(y_t, y_{t-k}) = γ(k)       (autocovariance depends only on lag k)

Unit-root non-stationarity (I(1)):
  y_t = y_{t-1} + ε_t   ⇒ shocks are PERMANENT, variance grows with time.
  After first-differencing: Δy_t = ε_t is I(0) (stationary).

Trend stationarity:
  y_t = α + βt + ε_t   ⇒ shocks are TRANSITORY; de-trending suffices.
  DISTINGUISHING unit-root from trend stationarity is empirically hard
  (Cochrane 1991; Elliott, Rothenberg & Stock 1996).

Why it matters for inflation:
  - An I(1) inflation process implies that any shock has a PERMANENT effect.
  - Stock & Watson (2007) argue that US inflation became 'harder to forecast'
    partly because its persistence increased (close to I(1)).
  - ADF, KPSS, PP give conflicting answers for many real inflation series;
    multiple tests + structural-break awareness are needed.
─────────────────────────────────────────────────────────────────────────────
")

# Illustrate: simulate I(0) vs I(1) and compare rolling variance
set.seed(42)
N_sim <- length(y)
eps   <- rnorm(N_sim, 0, 1)
y_i0  <- cumsum(c(0, diff(eps)))          # stationary AR(1)-style
y_i1  <- cumsum(eps)                      # random walk = I(1)

df_sim <- data.frame(
  t   = 1:N_sim,
  I0  = y_i0,
  I1  = y_i1
)

par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
plot(df_sim$t, df_sim$I0, type = "l", col = col_main, main = "Simulated I(0)", ylab = "y")
abline(h = mean(df_sim$I0), col = col_alt, lty = 2)
plot(df_sim$t, df_sim$I1, type = "l", col = col_alt, main = "Simulated I(1) = Random Walk", ylab = "y")
acf(df_sim$I0, main = "ACF – I(0)", col = col_main)
acf(df_sim$I1, main = "ACF – I(1)", col = col_alt)
par(mfrow = c(1, 1))

cat("Observation: The ACF of I(1) decays very slowly (all bars remain
significant), whereas I(0) ACF cuts off quickly.\n")


# =============================================================================
# 4. STATIONARITY TESTS
# =============================================================================
banner("4. STATIONARITY TESTS")

# ── 4a. Augmented Dickey-Fuller (ADF) ────────────────────────────────────────
#   H0: unit root (non-stationary)   H1: stationary
#   Critical values come from the non-standard Dickey-Fuller distribution.
#   Test types:
#     "none"    -- no intercept, no trend   (demeaned series)
#     "drift"   -- constant only
#     "trend"   -- constant + linear trend  (most common for inflation levels)
#
# Lag selection: Akaike's lag selection (default in tseries::adf.test) is AIC-
# based; urca::ur.df allows explicit `lags` and selection method = "AIC" or "BIC".

cat("\n── ADF Test (tseries::adf.test, automatic lag selection) ──\n")
adf_out <- tseries::adf.test(y, alternative = "stationary")
print(adf_out)
cat(sprintf("  p-value = %.4f  →  %s\n",
            adf_out$p.value,
            ifelse(adf_out$p.value < 0.05,
                   "REJECT H0: series appears stationary",
                   "FAIL TO REJECT H0: unit root not ruled out")))

# More informative: urca::ur.df with all three model types
cat("\n── ADF via urca::ur.df (type = 'trend', BIC lag selection) ──\n")
adf_urca <- urca::ur.df(y, type = "trend", selectlags = "BIC")
print(summary(adf_urca))
# Key output: test statistic must be BELOW the critical value to reject H0.

# ── 4b. KPSS Test ─────────────────────────────────────────────────────────────
#   IMPORTANT: KPSS reverses the null and alternative:
#   H0: level-stationary (or trend-stationary)
#   H1: non-stationary (unit root)
#   Null CANNOT be rejected = evidence FOR stationarity.
#   Null IS rejected = evidence AGAINST stationarity.
#
#   Complement to ADF: if ADF fails to reject AND KPSS rejects, the evidence
#   for non-stationarity is STRONG.

cat("\n── KPSS Test (null = level stationarity) ──\n")
kpss_level <- tseries::kpss.test(y, null = "Level")
print(kpss_level)

cat("\n── KPSS Test (null = trend stationarity) ──\n")
kpss_trend <- tseries::kpss.test(y, null = "Trend")
print(kpss_trend)

cat("
Interpretation guide (ADF + KPSS together):
  ADF rejects  + KPSS does NOT reject → evidence FOR stationarity
  ADF rejects  + KPSS rejects         → conflicting (often true for inflation)
  ADF fails    + KPSS rejects         → strong evidence AGAINST stationarity
  ADF fails    + KPSS does NOT reject → data are inconclusive (weak tests)
\n")

# ── 4c. Phillips-Perron (PP) Test ─────────────────────────────────────────────
#   H0: unit root (same as ADF)
#   Advantage over ADF: uses a non-parametric correction for serial correlation
#   and heteroscedasticity in the errors, without the need to add lags.
#   urca::ur.pp provides critical values; tseries::pp.test gives a p-value.

cat("\n── Phillips-Perron Test (tseries::pp.test) ──\n")
pp_out <- tseries::pp.test(y)
print(pp_out)
cat(sprintf("  p-value = %.4f  →  %s\n",
            pp_out$p.value,
            ifelse(pp_out$p.value < 0.05,
                   "REJECT H0: series appears stationary",
                   "FAIL TO REJECT H0: unit root not ruled out")))

cat("\n── Phillips-Perron via urca::ur.pp ──\n")
pp_urca <- urca::ur.pp(y, type = "Z-tau", model = "trend", use.lag = NULL)
print(summary(pp_urca))

# ── 4d. Summary table of classical tests ─────────────────────────────────────
cat("\n── Summary: Classical Unit-Root / Stationarity Tests ──\n")
test_summary <- data.frame(
  Test     = c("ADF (tseries)", "KPSS (Level)", "KPSS (Trend)", "PP (tseries)"),
  H0       = c("Unit root", "Level stationary", "Trend stationary", "Unit root"),
  Stat     = round(c(
    adf_out$statistic,
    kpss_level$statistic,
    kpss_trend$statistic,
    pp_out$statistic
  ), 4),
  p_value  = round(c(
    adf_out$p.value,
    kpss_level$p.value,
    kpss_trend$p.value,
    pp_out$p.value
  ), 4),
  Decision = c(
    ifelse(adf_out$p.value   < 0.05, "Reject H0", "Fail to reject H0"),
    ifelse(kpss_level$p.value< 0.05, "Reject H0", "Fail to reject H0"),
    ifelse(kpss_trend$p.value< 0.05, "Reject H0", "Fail to reject H0"),
    ifelse(pp_out$p.value    < 0.05, "Reject H0", "Fail to reject H0")
  )
)
print(test_summary)

# ── 4e. Bai-Perron Structural Break Test ─────────────────────────────────────
#   Tests for UNKNOWN number and location of structural breaks in mean / trend.
#   H0: no structural break     H1: k breaks (k = 1, 2, ..., up to m_max)
#   strucchange::breakpoints() implements the Bai-Perron (1998, 2003) algorithm.
#
#   Strategy:
#   (i)  Estimate the breakpoints for 0 up to m_max breaks.
#   (ii) Use BIC to select the optimal number.
#   (iii) Plot the series with the break dates and regime means.

cat("\n── Bai-Perron Structural Break Test (strucchange) ──\n")
bp <- strucchange::breakpoints(y ~ 1, h = 0.10)   # h = min segment fraction
print(summary(bp))                                 # BIC-optimal # of breaks

# Plot the series with fitted breakpoints and segment means
#plot(bp, main = "Bai-Perron Break Detection – Inflation")
#lines(fitted(bp, breaks = bp$breakpoints), col = col_alt, lwd = 2)

bp_dates <- df_nc$Date[bp$breakpoints]
cat("\nEstimated break dates:\n")
print(bp_dates)

# Use mbreaks if available (handles more exotic break structures)
if (HAVE_MBREAKS) {
  cat("\n── Bai-Perron via mbreaks::dotest() ──\n")
  # Convert to matrix for mbreaks
  y_mat <- as.matrix(as.numeric(y))
  bp_mb <- mbreaks::dotest(y_mat, p = 0, q = 1, m = 5, eps1 = 0.10)
  cat("mbreaks Bai-Perron output:\n")
  print(bp_mb)
}

# ── 4f. Lee-Strazicich (LS) LM Unit-Root Test with Structural Breaks ──────────
#   Standard ADF/PP have low power when the true DGP has breaks.
#   Lee & Strazicich (2003) derive an LM-type unit-root test with TWO endogenous
#   breaks under BOTH H0 and H1, avoiding the Perron (1989) criticism.
#   H0: unit root with breaks    H1: stationary with breaks
#
#   NOTE: A full implementation requires the "nls2" package or custom code.
#   The function below is a SELF-CONTAINED approximation that:
#     (a) Grids over possible break fractions λ1, λ2
#     (b) For each (λ1, λ2) fits the LM regression and saves the t-statistic
#     (c) Reports the MINIMUM t-statistic (most favourable for H1)

cat("\n── Lee-Strazicich LM Unit-Root Test (endogenous 2-break, manual) ──\n")

ls_lm_test <- function(y, max_breaks = 2, trim = 0.10, max_lags = 8) {
  # y      : numeric vector (or ts)
  # trim   : fraction of obs to trim from each end for break-date search
  n   <- length(y)
  dy  <- diff(as.numeric(y))      # Δy_t
  nn  <- length(dy)               # = n - 1
  T_trim <- floor(trim * n)       # minimum segment length

  # Grid of possible break fractions (Model C: crash + trend shift)
  lambda_grid <- seq(T_trim, n - T_trim, by = 1)

  best_t  <- Inf
  best_bp <- NA

  for (bp1 in lambda_grid) {
    # Dummy variables for a level-break at t = bp1
    D1 <- as.numeric(seq_len(n) > bp1)        # 0/1 step dummy
    S1 <- cumsum(D1)                           # level-shift cumulative

    # Build the de-trending regression under H0 (LM principle)
    # Zt = [1, t, D1t]  for model A (crash only); extend for trend shift
    Zt  <- cbind(1, seq_len(n), D1)
    # Regress y on Zt to get ẽ_t (detrended series under H0)
    e_hat <- lm(as.numeric(y) ~ Zt - 1)$residuals

    # Run ADF on ẽ_t with data-dependent lag selection (AIC)
    best_aic <- Inf; best_tau <- NA
    for (p in 0:max_lags) {
      if ((p + 2) >= nn) next
      de  <- diff(e_hat)
      n_  <- length(de)
      de_lagged <- embed(de, p + 1)        # [Δẽ_t, Δẽ_{t-1}, ..., Δẽ_{t-p}]
      e_lag <- e_hat[(p + 1):(n_ + p)]
      X_reg <- cbind(e_lag, if (p > 0) de_lagged[, -1, drop = FALSE])
      fit_  <- lm(de_lagged[, 1] ~ X_reg - 1)
      aic_  <- AIC(fit_)
      if (aic_ < best_aic) {
        best_aic <- aic_
        best_tau <- coef(summary(fit_))[1, "t value"]
      }
    }
    if (!is.na(best_tau) && best_tau < best_t) {
      best_t  <- best_tau
      best_bp <- bp1
    }
  }
  list(statistic = best_t, break_index = best_bp,
       break_date = if (!is.null(attr(y, "tsp"))) time(y)[best_bp] else best_bp)
}

ls_out <- ls_lm_test(y, trim = 0.10, max_lags = 6)
cat(sprintf(
  "  LS LM test statistic: %.4f  |  Estimated break at index %d\n",
  ls_out$statistic, ls_out$break_index))
cat(sprintf("  Approximate critical values (Model A, 1 break):\n"))
cat("    1%%: -4.24   5%%: -3.56   10%%: -3.23  (Lee & Strazicich 2003, Table 1)\n")
cat(sprintf(
  "  Decision: If %.4f < -3.56: reject H0 (unit root with break)\n",
  ls_out$statistic))


# =============================================================================
# 5. TRANSFORMATIONS
# =============================================================================
banner("5. TRANSFORMATIONS: DIFFERENCING, LOG-RETURNS, GROWTH RATES")

# ── 5a. First differencing ────────────────────────────────────────────────────
dy  <- diff(y, differences = 1)          # Δy_t  = y_t - y_{t-1}
d2y <- diff(y, differences = 2)          # Δ²y_t

cat("ndiffs() recommendation (KPSS-based):",
    forecast::ndiffs(y, test = "kpss", alpha = 0.05), "\n")

par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
plot(y,   main = "Level",            ylab = "Inflation (%)", col = col_main)
plot(dy,  main = "First Difference", ylab = "Δ Inflation",   col = col_alt)
acf(dy,   main = "ACF  – First Diff",  lag.max = 36)
pacf(dy,  main = "PACF – First Diff",  lag.max = 36)
par(mfrow = c(1, 1))

# ADF on the differenced series
cat("\nADF on first-differenced inflation:\n")
print(tseries::adf.test(dy, alternative = "stationary"))

# ── 5b. Seasonal differencing ─────────────────────────────────────────────────
#   For monthly data, Δ12 y_t = y_t - y_{t-12} removes seasonal unit roots.
d12y <- diff(y, lag = 12)
cat("\nnsdiffs() recommendation:", forecast::nsdiffs(y, test = "seas"), "\n")

par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))
plot(d12y, main = "Seasonal (lag-12) Difference", ylab = "Δ12 Inflation", col = col_3rd)
acf(d12y,  main = "ACF – Seasonal Diff", lag.max = 48)
par(mfrow = c(1, 1))

# ── 5c. Log-returns ───────────────────────────────────────────────────────────
#   Appropriate when the SERIES represents a PRICE LEVEL, not already a rate.
#   If the series is an index P_t, then r_t = log(P_t / P_{t-1}) ≈ %change.
#   We illustrate by converting back to an artificial price index.

P <- exp(cumsum(as.numeric(y) / 100))    # artificial CPI-like index
log_ret <- diff(log(P)) * 100             # log-return in percent

par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
plot(P,       main = "Artificial Price Index",   type = "l", col = col_main)
plot(log_ret, main = "Log-Returns (×100)",       type = "l", col = col_alt)
acf(log_ret,  main = "ACF – Log-Returns")
pacf(log_ret, main = "PACF – Log-Returns")
par(mfrow = c(1, 1))

# ── 5d. Month-on-Month and Year-on-Year Growth Rates ─────────────────────────
y_num <- as.numeric(y)

# MoM: simple percentage change from previous month
mom <- (y_num[-1] / y_num[-length(y_num)] - 1) * 100

# YoY: percentage change from 12 months ago
n_y <- length(y_num)
yoy <- (y_num[13:n_y] / y_num[1:(n_y - 12)] - 1) * 100

cat("\nMoM growth rate: mean =", round(mean(mom, na.rm = TRUE), 4),
    "  sd =", round(sd(mom, na.rm = TRUE), 4), "\n")
cat("YoY growth rate: mean =", round(mean(yoy, na.rm = TRUE), 4),
    "  sd =", round(sd(yoy, na.rm = TRUE), 4), "\n")

par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))
plot(mom, type = "l", main = "Month-on-Month Growth",       col = col_main, ylab = "%")
plot(yoy, type = "l", main = "Year-on-Year Growth (lag 12)", col = col_alt,  ylab = "%")
par(mfrow = c(1, 1))

# Which transformation is most "stationary"?  Check ADF p-values
trans_adf <- sapply(
  list(Level = as.numeric(y), `1st Diff` = as.numeric(dy),
       `Seasonal Diff` = as.numeric(d12y),
       `Log-Return`    = log_ret, `MoM Growth` = mom, `YoY Growth` = yoy),
  function(x) {
    out <- tryCatch(tseries::adf.test(na.omit(x), alternative = "stationary"),
                   error = function(e) list(p.value = NA))
    round(out$p.value, 4)
  }
)
cat("\nADF p-values across transformations (< 0.05 → reject unit-root H0):\n")
print(trans_adf)


# =============================================================================
# 6. NONLINEAR STATIONARITY TEST (KSS)
# =============================================================================
banner("6. NONLINEAR STATIONARITY TEST: KAPETANIOS, SHIN & SNELL (2003)")

cat("
The KSS test is designed for processes that are GLOBALLY non-stationary
but LOCALLY stationary around a nonlinear attractor.

The test is based on the ESTAR (Exponential STAR) model:
  Δy_t = δ y_{t-1}[1 - exp(-θ y²_{t-1})] + ε_t

Under H0: θ = 0 ⟹ linear unit root (no mean-reversion speed)
Under H1: θ > 0 ⟹ nonlinear (faster mean-reversion for large deviations)

Testing via the auxiliary regression (Taylor expansion around θ = 0):
  Δy_t ≈ β y³_{t-1} + error
  t-statistic on β  →  compare to KSS Table 1 critical values.

Reference: Kapetanios, Shin & Snell (2003), J. Econometrics 112(2), 359-379.
")

kss_test <- function(y, lags = 0, demean = TRUE, detrend = FALSE) {
  y_num <- as.numeric(y)
  n     <- length(y_num)

  # De-mean or de-trend the series first
  if (detrend) {
    fit_det <- lm(y_num ~ seq_len(n))
    y_use   <- residuals(fit_det)
  } else if (demean) {
    y_use <- y_num - mean(y_num)
  } else {
    y_use <- y_num
  }

  dy <- diff(y_use)
  nn <- length(dy)

  y_lag  <- y_use[1:nn]
  y3_lag <- y_lag^3           # the cube term from Taylor expansion

  if (lags > 0 && (lags + 1) < nn) {
    # Augment with lagged differences (like ADF augmentation)
    dy_embed <- embed(dy, lags + 1)
    dy_reg   <- dy_embed[, 1]
    y3_reg   <- y3_lag[(lags + 1):nn]
    lag_diff <- dy_embed[, -1, drop = FALSE]
    X        <- cbind(y3_reg, lag_diff)
  } else {
    dy_reg <- dy
    y3_reg <- y3_lag
    X      <- matrix(y3_reg, ncol = 1)
  }

  fit <- lm(dy_reg ~ X - 1)   # regression through origin on cubed lag
  t_kss <- coef(summary(fit))[1, "t value"]

  # Critical values from KSS (2003) Table 1 (demeaned case):
  cv <- c(`1%` = -2.82, `5%` = -2.22, `10%` = -1.92)

  list(statistic = t_kss, critical_values = cv,
       decision = ifelse(t_kss < cv["5%"],
                         "Reject H0: nonlinear mean-reversion present",
                         "Fail to reject H0: unit root not ruled out"))
}

kss_out <- kss_test(y, lags = 1, demean = TRUE)
cat(sprintf("  KSS test statistic:  %.4f\n", kss_out$statistic))
cat("  Critical values (demeaned):\n"); print(kss_out$critical_values)
cat(sprintf("  Decision: %s\n", kss_out$decision))

# Visualise the cube regression (intuition)
y_dm   <- as.numeric(y) - mean(as.numeric(y))
dy_v   <- diff(y_dm)
y3_v   <- y_dm[1:length(dy_v)]^3
df_kss <- data.frame(y3 = y3_v, dy = dy_v)

p_kss <- ggplot(df_kss, aes(x = y3, y = dy)) +
  geom_point(alpha = 0.4, colour = col_main) +
  geom_smooth(method = "lm", formula = y ~ x - 1, colour = col_alt, se = TRUE) +
  labs(title = "KSS Test: Δy_t on y³_{t-1}  (negative slope → mean-reversion)",
       x = "y³_{t-1}  (demeaned cubed lag)",
       y = "Δy_t") +
  theme_minimal(base_size = 12)
print(p_kss)


# =============================================================================
# 7. CONSOLIDATED STATIONARITY DECISION TABLE
# =============================================================================
banner("7. CONSOLIDATED STATIONARITY DECISION TABLE")

cat("
  ┌─────────────────────────┬───────────────────────────┬───────────┐
  │ Test                    │ H0                        │ Decision  │
  ├─────────────────────────┼───────────────────────────┼───────────┤
  │ ADF (level)             │ Unit root                 │ See above │
  │ KPSS (level stationary) │ Level stationary          │ See above │
  │ KPSS (trend stationary) │ Trend stationary          │ See above │
  │ Phillips-Perron         │ Unit root                 │ See above │
  │ Bai-Perron              │ No structural break       │ See above │
  │ Lee-Strazicich          │ Unit root WITH break      │ See above │
  │ KSS (nonlinear)         │ Linear unit root          │ See above │
  └─────────────────────────┴───────────────────────────┴───────────┘

Practical recommendation for inflation series:
  1. START with ADF (level & trend spec) + KPSS (Level).
  2. If conflicting: add PP as tie-breaker.
  3. If rolling mean shifts visually: run Bai-Perron to date breaks;
     then re-run ADF on sub-samples.
  4. If Bai-Perron suggests breaks under both H0 and H1: use LS test.
  5. If theory suggests nonlinear reversion (target zones, ZLB): use KSS.
  6. Transform the series (first-diff, log-return, YoY) before modelling
     if the evidence of non-stationarity is strong.
")


# =============================================================================
# 8. KEY TAKEAWAYS
# =============================================================================
cat("
================================================================
  LECTURE 10 -- KEY TAKEAWAYS
  1. VISUALISE before testing: rolling stats, STL, seasonal plots
     reveal structure that tests may miss.
  2. ADF and KPSS have COMPLEMENTARY nulls -- run both.
  3. PP corrects for serial correlation non-parametrically; useful
     as a robustness check alongside ADF.
  4. Structural BREAKS bias classical tests toward non-rejection
     of the unit root; Bai-Perron dates the breaks and LS accounts
     for them in the test itself.
  5. DIFFERENCING, log-returns, and growth rates are the standard
     remedies for non-stationarity; choose based on economic meaning.
  6. KSS tests for NONLINEAR mean-reversion -- important when
     deviations from target are large (e.g., post-COVID inflation).
  7. No single test is definitive for inflation; triangulate across
     multiple tests and economic theory.
================================================================
")
