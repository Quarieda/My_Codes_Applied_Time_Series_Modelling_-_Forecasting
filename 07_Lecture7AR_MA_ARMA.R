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
# Lecture 11:  AR, MA, AND ARMA MODELS FOR INFLATION
# -----------------------------------------------------------------------------
# Topics covered:
#   * Model identification: ACF / PACF fingerprints for AR(p) and MA(q)
#   * Estimation
#       - Method of Moments (Yule-Walker for AR)
#       - Conditional Least Squares (CLS)
#       - Maximum Likelihood (ML) and Conditional ML
#   * Model selection (AIC, BIC, AICc)
#   * Hands-on forecasting exercise:
#       - h-step ahead point forecasts
#       - Recursive (expanding-window) real-time forecast simulation
#   * Forecast evaluation
#       - Point:   RMSFE, MSFE, MAFE, BIAS, MAPE
#       - Density: Log Predictive Score (LogS), CRPS
#       - Diebold-Mariano test for equal predictive accuracy
#
# Data:    NonChaotic_Data.csv  (monthly inflation; stable, no missing values)
#
# Key references:
#   - Box, Jenkins & Reinsel (2015), "Time Series Analysis" -- the canonical text.
#   - Brockwell & Davis (2016), "Introduction to Time Series and Forecasting".
#   - Hyndman & Athanasopoulos (2021), "Forecasting: Principles and Practice"
#     (3rd ed., freely at otexts.com/fpp3).
#   - Gneiting & Raftery (2007), "Strictly Proper Scoring Rules", JASA.
#   - Diebold & Mariano (1995), JBES -- the DM forecast comparison test.
#   - Stock & Watson (2007), JMCB -- why AR benchmarks for inflation are hard to beat.
#
# Required packages:
install.packages(c(
  "readr", "dplyr", "lubridate", "ggplot2",
  "forecast", "tseries", "scoringRules"
))
# =============================================================================


# -----------------------------------------------------------------------------
# 0. HOUSE-KEEPING & PACKAGE LOADING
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

need_pkg("readr");  need_pkg("dplyr");  need_pkg("lubridate")
need_pkg("ggplot2"); need_pkg("forecast"); need_pkg("tseries")
HAVE_SCORINGRULES <- want_pkg("scoringRules")
if (!HAVE_SCORINGRULES)
  message("scoringRules not found; CRPS/LogS will be computed manually.")

col_main <- "steelblue"
col_alt  <- "firebrick"
col_3rd  <- "forestgreen"

banner <- function(title) {
  cat(sprintf(
    "\n%s\n  %s\n%s\n",
    paste(rep("=", 70), collapse = ""),
    title,
    paste(rep("=", 70), collapse = "")
  ))
}


# =============================================================================
# 1. LOAD DATA
# =============================================================================
banner("1. LOAD DATA")

DATA_PATH <- file.path("data", "NonChaotic_Data.csv")
if (!file.exists(DATA_PATH))
  stop("Run 00_Data_Simulation.R first to generate NonChaotic_Data.csv")

df <- readr::read_csv(DATA_PATH, show_col_types = FALSE)
df$Date <- as.Date(df$Date)

start_yr <- as.integer(format(min(df$Date), "%Y"))
start_mo <- as.integer(format(min(df$Date), "%m"))
y <- ts(df$Inflation, start = c(start_yr, start_mo), frequency = 12)

cat("Observations:", length(y), "\n")
cat("Period:       ", format(min(df$Date), "%b %Y"), "–",
    format(max(df$Date), "%b %Y"), "\n")
print(summary(as.numeric(y)))


# =============================================================================
# 2. THEORY & INTUITION: AR, MA, ARMA
# =============================================================================
banner("2. THEORY & INTUITION: AR, MA, ARMA MODELS")

cat("
─────────────────────────────────────────────────────────────────────────────
AR(p) -- Autoregressive Model of Order p:
  y_t = c + φ₁ y_{t-1} + φ₂ y_{t-2} + ... + φ_p y_{t-p} + ε_t
  ε_t ~ WN(0, σ²)

  Stationarity: all roots of 1 - φ₁z - ... - φ_p z^p = 0 lie OUTSIDE the
  unit circle.

  Identification fingerprint:
    ACF:  decays geometrically (exponential or damped sinusoidal)
    PACF: cuts off after lag p  ← this is the key diagnostic

─────────────────────────────────────────────────────────────────────────────
MA(q) -- Moving Average Model of Order q:
  y_t = μ + ε_t + θ₁ ε_{t-1} + ... + θ_q ε_{t-q}
  ε_t ~ WN(0, σ²)

  Always stationary (finite sum of WN terms).
  Invertibility: all roots of 1 + θ₁z + ... + θ_q z^q = 0 lie OUTSIDE the
  unit circle.

  
  Identification fingerprint:
    ACF:  cuts off after lag q  ← key diagnostic
    PACF: decays geometrically

─────────────────────────────────────────────────────────────────────────────
ARMA(p, q):
  y_t = c + φ₁ y_{t-1} + ... + φ_p y_{t-p}
            + ε_t + θ₁ ε_{t-1} + ... + θ_q ε_{t-q}

  Mixed model: both ACF and PACF decay geometrically.
  Model order selection: use AIC / BIC / AICc.

─────────────────────────────────────────────────────────────────────────────
Why AR/MA for INFLATION?
  - Inflation is autocorrelated: last month's price level influences this month.
  - MA terms capture transitory supply/demand shocks.
  - ARMA parsimoniously combines both effects.
  - Benchmark: Stock & Watson (2007) show that for US CPI, an AR(1) or AR(2)
    is hard to beat systematically.
─────────────────────────────────────────────────────────────────────────────
")


# =============================================================================
# 3. MODEL IDENTIFICATION: ACF / PACF FINGERPRINTS
# =============================================================================
banner("3. MODEL IDENTIFICATION")

# ── 3a. Stationarity check first ─────────────────────────────────────────────
d_est <- forecast::ndiffs(y, test = "kpss", alpha = 0.05)
cat(sprintf("ndiffs (KPSS): %d  →  series treated as I(%d)\n", d_est, d_est))
y_stat <- if (d_est > 0) diff(y, differences = d_est) else y
cat(sprintf("Working series length: %d\n", length(y_stat)))

# ── 3b. ACF and PACF of the (possibly differenced) series ────────────────────
par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))
acf(y_stat,  lag.max = 36, main = paste0("ACF  – Inflation", if (d_est > 0) " (differenced)" else ""),
    col = col_main)
pacf(y_stat, lag.max = 36, main = paste0("PACF – Inflation", if (d_est > 0) " (differenced)" else ""),
    col = col_alt)
par(mfrow = c(1, 1))

cat("
Reading the ACF/PACF:
  ● PACF cuts off after lag 1-2, ACF decays   → AR(1) or AR(2)
  ● ACF cuts off after lag 1-2, PACF decays   → MA(1) or MA(2)
  ● Both decay gradually                       → ARMA(p,q)
  ● Both effectively zero                      → White Noise
\n")

# ── 3c. Simulate canonical patterns for illustration ─────────────────────────
set.seed(42)
n_sim <- 300

par(mfrow = c(3, 2), mar = c(4, 4, 3, 1))
# AR(1) φ = 0.7
sim_ar1 <- arima.sim(list(ar = 0.7), n = n_sim)
acf(sim_ar1,  main = "ACF  – AR(1): φ = 0.7")
pacf(sim_ar1, main = "PACF – AR(1): φ = 0.7  [cut-off at lag 1]")

# MA(1) θ = 0.6
sim_ma1 <- arima.sim(list(ma = 0.6), n = n_sim)
acf(sim_ma1,  main = "ACF  – MA(1): θ = 0.6  [cut-off at lag 1]")
pacf(sim_ma1, main = "PACF – MA(1): θ = 0.6")

# ARMA(1,1)
sim_arma11 <- arima.sim(list(ar = 0.5, ma = 0.4), n = n_sim)
acf(sim_arma11,  main = "ACF  – ARMA(1,1): both decay")
pacf(sim_arma11, main = "PACF – ARMA(1,1): both decay")
par(mfrow = c(1, 1))

# ── 3d. Information criteria scan ────────────────────────────────────────────
#   Systematically fit ARMA(p, q) for p = 0..P_MAX, q = 0..Q_MAX and compare
P_MAX <- 4; Q_MAX <- 4

ic_grid <- expand.grid(p = 0:P_MAX, q = 0:Q_MAX)
ic_grid <- ic_grid[!(ic_grid$p == 0 & ic_grid$q == 0), ]   # exclude WN

fit_aic <- rep(NA_real_, nrow(ic_grid))
fit_bic <- rep(NA_real_, nrow(ic_grid))
fit_aicc<- rep(NA_real_, nrow(ic_grid))

for (i in seq_len(nrow(ic_grid))) {
  p <- ic_grid$p[i]; q <- ic_grid$q[i]
  fit <- tryCatch(
    forecast::Arima(y_stat, order = c(p, 0, q), method = "CSS-ML"),
    error   = function(e) NULL,
    warning = function(w) suppressWarnings(
      forecast::Arima(y_stat, order = c(p, 0, q), method = "CSS"))
  )
  if (!is.null(fit)) {
    fit_aic[i]  <- AIC(fit)
    fit_bic[i]  <- BIC(fit)
    fit_aicc[i] <- fit$aicc
  }
}

ic_grid$AIC  <- fit_aic
ic_grid$BIC  <- fit_bic
ic_grid$AICc <- fit_aicc
ic_grid <- ic_grid[!is.na(ic_grid$AIC), ]

cat("\nInformation criteria scan (sorted by BIC):\n")
print(head(ic_grid[order(ic_grid$BIC), ], 10))

best_bic_idx <- which.min(ic_grid$BIC)
best_p <- ic_grid$p[best_bic_idx]; best_q <- ic_grid$q[best_bic_idx]
cat(sprintf("\nBIC-selected model: ARMA(%d, %d)\n", best_p, best_q))


# =============================================================================
# 4. ESTIMATION
# =============================================================================
banner("4. ESTIMATION")

# ── 4a. Method of Moments (Yule-Walker) for AR(p) ────────────────────────────
#   The Yule-Walker equations relate the theoretical ACF to the AR coefficients:
#   [γ(0)  γ(1) ... γ(p-1)]   [φ₁]   [γ(1)]
#   [γ(1)  γ(0) ... γ(p-2)] × [φ₂] = [γ(2)]
#   [  ⋮                  ]   [ ⋮]   [  ⋮ ]
#
#   stats::ar() with method = "yule-walker" implements this.

cat("\n── Yule-Walker Estimation: AR(2) ──\n")
yw_fit <- ar(y_stat, order.max = 2, aic = FALSE, method = "yule-walker")
cat("Yule-Walker AR coefficients:\n")
print(yw_fit$ar)
cat("Innovation variance estimate:", round(yw_fit$var.pred, 6), "\n")

cat("
Yule-Walker:
  Pros: Closed-form, always yields stationary estimates, very fast.
  Cons: Less efficient than ML; biased for small samples.
\n")

# ── 4b. Conditional Least Squares (CLS) ──────────────────────────────────────
#   Treats initial values as FIXED and minimises the sum of squared residuals:
#   S(φ, θ) = Σ_{t=max(p,q)+1}^{T} ε̂²_t
#   This is equivalent to regressing on lagged values (for pure AR).

cat("── Conditional Least Squares: AR(1) ──\n")
# For a pure AR(1), CLS = OLS of y_t on y_{t-1}
y_vec  <- as.numeric(y_stat)
y_lag  <- y_vec[-length(y_vec)]
y_dep  <- y_vec[-1]
cls_ar1 <- lm(y_dep ~ y_lag)
cat("CLS estimate of φ₁:  ", round(coef(cls_ar1)["y_lag"], 6), "\n")
cat("Arima() CSS estimate:", round(coef(
  forecast::Arima(y_stat, order = c(1, 0, 0), method = "CSS", include.mean = FALSE)
), 6), "\n")
cat("  (These should agree closely for large T.)\n")

# ── 4c. Maximum Likelihood (ML / CSS-ML) ─────────────────────────────────────
#   Maximises the exact Gaussian likelihood (or initialises with CSS then
#   switches to ML).  This is the standard `method = "CSS-ML"` default.
#   For MA and mixed models, ML is generally preferred over CLS.

cat("\n── ML Estimation: candidate models ──\n")
models <- list(
  `AR(1)`      = forecast::Arima(y_stat, order = c(1, 0, 0), method = "CSS-ML"),
  `AR(2)`      = forecast::Arima(y_stat, order = c(2, 0, 0), method = "CSS-ML"),
  `MA(1)`      = forecast::Arima(y_stat, order = c(0, 0, 1), method = "CSS-ML"),
  `MA(2)`      = forecast::Arima(y_stat, order = c(0, 0, 2), method = "CSS-ML"),
  `ARMA(1,1)`  = forecast::Arima(y_stat, order = c(1, 0, 1), method = "CSS-ML"),
  `ARMA(2,1)`  = forecast::Arima(y_stat, order = c(2, 0, 1), method = "CSS-ML"),
  `ARMA(1,2)`  = forecast::Arima(y_stat, order = c(1, 0, 2), method = "CSS-ML"),
  `ARMA(2,2)`  = forecast::Arima(y_stat, order = c(2, 0, 2), method = "CSS-ML"),
  `auto.arima` = forecast::auto.arima(y_stat, seasonal = FALSE,
                                      stepwise = FALSE, approximation = FALSE,
                                      ic = "bic")
)

# ── 4d. Coefficient table for the BIC-best model ─────────────────────────────
best_name <- names(models)[which.min(sapply(models, BIC))]
cat(sprintf("\nBIC-best model: %s\n", best_name))
print(summary(models[[best_name]]))

# ── 4e. IC comparison table ───────────────────────────────────────────────────
ic_models <- data.frame(
  Model = names(models),
  AIC   = round(sapply(models, AIC), 2),
  BIC   = round(sapply(models, BIC), 2),
  AICc  = round(sapply(models, function(m) m$aicc), 2),
  LogLik= round(sapply(models, logLik), 2)
)
cat("\nIC comparison:\n")
print(ic_models[order(ic_models$BIC), ])

# ── 4f. Residual diagnostics ──────────────────────────────────────────────────
#   Good fit: residuals ≈ WN (zero autocorrelation, no ARCH effects)
cat("\n── Residual Diagnostics ──\n")
best_fit <- models[[best_name]]
checkresiduals(best_fit)    # Ljung-Box test + ACF + histogram

# Ljung-Box at several lags
cat("\nLjung-Box p-values on residuals (H0: no autocorrelation up to lag k):\n")
lb_lags <- c(6, 12, 18, 24)
lb_res <- sapply(lb_lags, function(k) {
  Box.test(residuals(best_fit), lag = k, type = "Ljung-Box",
           fitdf = length(coef(best_fit)))$p.value
})
names(lb_res) <- paste0("lag.", lb_lags)
print(round(lb_res, 4))

# ARCH-LM test (heteroscedasticity in squared residuals)
cat("\nARCH-LM test on residuals (H0: no conditional heteroscedasticity):\n")
arch_lm <- Box.test(residuals(best_fit)^2, lag = 6, type = "Ljung-Box")
cat(sprintf("  χ² = %.4f,  p-value = %.4f\n", arch_lm$statistic, arch_lm$p.value))


# =============================================================================
# 5. HANDS-ON FORECASTING EXERCISE
# =============================================================================
banner("5. HANDS-ON FORECASTING EXERCISE")

# ── 5a. Static train/test split (last 24 months = test horizon) ───────────────
H_TEST  <- 24
n       <- length(y_stat)
y_tr    <- subset(y_stat, end   = n - H_TEST)
y_te    <- subset(y_stat, start = n - H_TEST + 1)
cat(sprintf("Train: %d obs   Test: %d obs\n", length(y_tr), length(y_te)))

# Re-fit models on training set
models_tr <- list(
  `AR(1)`      = forecast::Arima(y_tr, order = c(1, 0, 0), method = "CSS-ML"),
  `AR(2)`      = forecast::Arima(y_tr, order = c(2, 0, 0), method = "CSS-ML"),
  `MA(1)`      = forecast::Arima(y_tr, order = c(0, 0, 1), method = "CSS-ML"),
  `ARMA(1,1)`  = forecast::Arima(y_tr, order = c(1, 0, 1), method = "CSS-ML"),
  `ARMA(2,2)`  = forecast::Arima(y_tr, order = c(2, 0, 2), method = "CSS-ML"),
  `auto.arima` = forecast::auto.arima(y_tr, seasonal = FALSE,
                                      stepwise = FALSE, ic = "bic")
)

# ── 5b. H-step ahead point forecasts ─────────────────────────────────────────
forecasts_h <- lapply(models_tr,
                      function(m) forecast::forecast(m, h = H_TEST, level = 80))

# Plot: best model's forecast vs. actual
best_tr_nm <- names(models_tr)[which.min(sapply(models_tr, BIC))]
fc_best_tr  <- forecasts_h[[best_tr_nm]]

print(
  autoplot(fc_best_tr) +
    autolayer(y_te, series = "Actual", color = col_alt) +
    labs(title   = sprintf("%s – H-step forecast vs. actual", best_tr_nm),
         subtitle = sprintf("Training: %d obs | Horizon: %d months", length(y_tr), H_TEST),
         x = NULL, y = "Inflation (%)") +
    theme_minimal(base_size = 12)
)

# ── 5c. Recursive (expanding window) forecast simulation ─────────────────────
#   More realistic than a single split: at each time t in the test window,
#   re-estimate the model on all data up to t and produce a 1-step forecast.
#   This mimics a practitioner who updates their model monthly.

cat("\n── Recursive 1-Step Forecast Simulation ──\n")
cat("  Models re-estimated at each step (expanding window).\n")
cat("  This may take 1-2 minutes ...\n")

n_total <- length(y_stat)
t_start <- n_total - H_TEST          # index of first forecast origin

recursive_fcst <- function(y_full, order, t_start) {
  n_fc <- length(y_full) - t_start
  fc_1step <- numeric(n_fc)
  for (i in seq_len(n_fc)) {
    y_window <- subset(y_full, end = t_start + i - 1)
    fit_i    <- tryCatch(
      forecast::Arima(y_window, order = order, method = "CSS-ML"),
      error = function(e) NULL
    )
    if (!is.null(fit_i)) {
      fc_1step[i] <- as.numeric(forecast::forecast(fit_i, h = 1)$mean)
    } else {
      fc_1step[i] <- tail(as.numeric(y_window), 1)   # fallback = last value
    }
  }
  fc_1step
}

rec_models <- list(
  `AR(1)`     = c(1, 0, 0),
  `AR(2)`     = c(2, 0, 0),
  `MA(1)`     = c(0, 0, 1),
  `ARMA(1,1)` = c(1, 0, 1)
)

rec_fc <- lapply(rec_models,
                 function(ord) recursive_fcst(y_stat, ord, t_start))

# Build a plot data frame
y_te_num  <- as.numeric(y_te)
time_te   <- time(y_te)
df_rec    <- data.frame(
  time   = rep(time_te, length(rec_models)),
  actual = rep(y_te_num, length(rec_models)),
  fc     = unlist(rec_fc),
  model  = rep(names(rec_models), each = H_TEST)
)

print(
  ggplot(df_rec, aes(x = time)) +
    geom_line(aes(y = actual), colour = "black", linewidth = 0.8) +
    geom_line(aes(y = fc, colour = model), linewidth = 0.6) +
    facet_wrap(~model, ncol = 2) +
    labs(title   = "Recursive 1-Step Forecasts vs. Actual Inflation",
         subtitle = "Black = actual; coloured = model forecast",
         x = NULL, y = "Inflation (%)") +
    theme_minimal(base_size = 12) +
    theme(legend.position = "none")
)


# =============================================================================
# 6. DENSITY FORECASTS BY MONTE CARLO SIMULATION
# =============================================================================
banner("6. DENSITY FORECASTS (MONTE CARLO)")

cat("
Gaussian ARMA predictive distributions:
  The `forecast::forecast()` function returns symmetric normal intervals.
  To approximate the FULL predictive density (useful for CRPS / LogS evaluation),
  we draw N_DRAWS simulated future paths from each fitted model.
\n")

N_DRAWS <- 2000

sim_paths <- function(fit, h, n_draws) {
  out <- replicate(n_draws,
                   simulate(fit, nsim = h, future = TRUE, bootstrap = FALSE))
  if (is.null(dim(out))) out <- matrix(out, nrow = h)
  out   # h × n_draws
}

dens_paths <- lapply(models_tr,
                     function(m) sim_paths(m, h = H_TEST, n_draws = N_DRAWS))

# Fan-chart for the best model
quant_band <- function(M) {
  data.frame(
    med = apply(M, 1, median),
    lo10 = apply(M, 1, quantile, 0.10),
    hi90 = apply(M, 1, quantile, 0.90),
    lo25 = apply(M, 1, quantile, 0.25),
    hi75 = apply(M, 1, quantile, 0.75)
  )
}

qb <- quant_band(dens_paths[[best_tr_nm]])
qb$h      <- seq_along(time_te)
qb$actual <- y_te_num

print(
  ggplot(qb, aes(x = h)) +
    geom_ribbon(aes(ymin = lo10, ymax = hi90), fill = col_main, alpha = 0.20) +
    geom_ribbon(aes(ymin = lo25, ymax = hi75), fill = col_main, alpha = 0.35) +
    geom_line(aes(y = med), colour = col_main, linewidth = 0.8) +
    geom_line(aes(y = actual), colour = col_alt, linewidth = 0.7, linetype = "dashed") +
    labs(title   = sprintf("Fan Chart – %s Predictive Density", best_tr_nm),
         subtitle = "Blue shading: 50% and 80% prediction intervals | Red dashed: actual",
         x = "Forecast horizon (months)", y = "Inflation (%)") +
    theme_minimal(base_size = 12)
)


# =============================================================================
# 7. POINT-FORECAST EVALUATION
# =============================================================================
banner("7. POINT-FORECAST EVALUATION")

cat("
Metrics:
  MSFE  = Mean Squared Forecast Error = E[(y - ŷ)²]
  RMSFE = Root MSFE = √MSFE  (same units as y, easy to communicate)
  MAFE  = Mean Absolute Forecast Error = E[|y - ŷ|]  (robust to outliers)
  BIAS  = Mean Error = E[y - ŷ]  (should be ≈ 0 for unbiased forecasts)
  MAPE  = Mean Absolute Percentage Error  (caution: undefined when y = 0)
\n")

y_te_vec <- as.numeric(y_te)

point_eval <- function(fc_mean, y_actual) {
  err <- y_actual - as.numeric(fc_mean)
  c(MSFE  = mean(err^2),
    RMSFE = sqrt(mean(err^2)),
    MAFE  = mean(abs(err)),
    BIAS  = mean(err),
    MAPE  = mean(abs(err / y_actual)) * 100)
}

# H-step forecasts (static origin)
point_tbl <- t(sapply(forecasts_h, function(f) point_eval(f$mean, y_te_vec)))
cat("H-step point-forecast evaluation (lower |metric| is better):\n")
print(round(point_tbl, 4))

# Recursive 1-step forecasts
cat("\nRecursive 1-step point-forecast evaluation:\n")
rec_point_tbl <- t(sapply(rec_fc, function(fc) point_eval(fc, y_te_vec)))
print(round(rec_point_tbl, 4))


# =============================================================================
# 8. DENSITY-FORECAST EVALUATION (CRPS, LogS)
# =============================================================================
banner("8. DENSITY-FORECAST EVALUATION (CRPS AND LOG SCORE)")

cat("
CRPS (Continuous Ranked Probability Score):
  CRPS(F, y) = ∫_{-∞}^{∞} [F(z) - 1(z ≥ y)]² dz
             = E_F|Y - y| - 0.5 E_F|Y - Y'|
  • Strictly proper: minimised in expectation only when F = true distribution.
  • Lower is better; in same units as y.
  • Sample estimate from draws (Y₁, ..., Yₘ):
    CRPS ≈ (1/m) Σ|Yᵢ - y| - (1/2m²) Σᵢ Σⱼ |Yᵢ - Yⱼ|

Log Score (LogS):
  LogS(F, y) = -log f(y)
  • Also strictly proper; penalises over-confident distributions more heavily.
  • Estimated from KDE of the draws.
  • Lower is better.

References:
  Gneiting & Raftery (2007), JASA.
  Gneiting & Katzfuss (2014), Annual Review of Statistics.
\n")

# Manual CRPS / LogS implementation (used when scoringRules is unavailable)
dens_eval_manual <- function(y_obs, sim_mat) {
  n <- length(y_obs); m <- ncol(sim_mat)
  stopifnot(nrow(sim_mat) == n)
  crps <- numeric(n); logs <- numeric(n)
  for (i in seq_len(n)) {
    s       <- sim_mat[i, ]
    crps[i] <- mean(abs(s - y_obs[i])) -
               0.5 * mean(abs(outer(s, s, "-")))
    bw_i    <- max(bw.nrd(s), 1e-6)
    logs[i] <- -log(mean(dnorm(y_obs[i], mean = s, sd = bw_i)))
  }
  list(CRPS = crps, LogS = logs)
}

dens_tbl <- data.frame(
  model     = names(dens_paths),
  mean_CRPS = NA_real_,
  mean_LogS = NA_real_
)
for (i in seq_along(dens_paths)) {
  M <- dens_paths[[i]]
  if (HAVE_SCORINGRULES) {
    crps_i <- scoringRules::crps_sample(y = y_te_vec, dat = M)
    logs_i <- scoringRules::logs_sample(y = y_te_vec, dat = M)
  } else {
    out_i  <- dens_eval_manual(y_te_vec, M)
    crps_i <- out_i$CRPS; logs_i <- out_i$LogS
  }
  dens_tbl$mean_CRPS[i] <- mean(crps_i)
  dens_tbl$mean_LogS[i] <- mean(logs_i)
}
cat("Density-forecast evaluation (lower is better):\n")
print(dens_tbl[order(dens_tbl$mean_CRPS), ] |>
        (\(d) { d$mean_CRPS <- round(d$mean_CRPS, 4); d$mean_LogS <- round(d$mean_LogS, 4); d })())

# Visualise CRPS by horizon for two models
best_dens_nm   <- dens_tbl$model[which.min(dens_tbl$mean_CRPS)]
second_dens_nm <- dens_tbl$model[order(dens_tbl$mean_CRPS)[2]]

crps_horizon <- function(y_obs, sim_mat, model_nm) {
  n <- length(y_obs)
  if (HAVE_SCORINGRULES) {
    cr <- scoringRules::crps_sample(y = y_obs, dat = sim_mat)
  } else {
    cr <- dens_eval_manual(y_obs, sim_mat)$CRPS
  }
  data.frame(h = 1:n, CRPS = cr, model = model_nm)
}

df_crps <- rbind(
  crps_horizon(y_te_vec, dens_paths[[best_dens_nm]],   best_dens_nm),
  crps_horizon(y_te_vec, dens_paths[[second_dens_nm]], second_dens_nm)
)
print(
  ggplot(df_crps, aes(x = h, y = CRPS, colour = model)) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 1.5) +
    labs(title   = "CRPS by Forecast Horizon",
         subtitle = "Lower = better calibrated density forecast",
         x = "Horizon (months)", y = "CRPS") +
    theme_minimal(base_size = 12)
)


# =============================================================================
# 9. DIEBOLD-MARIANO TEST FOR EQUAL PREDICTIVE ACCURACY
# =============================================================================
banner("9. DIEBOLD-MARIANO TEST (FORECAST COMPARISON)")

cat("
Diebold & Mariano (1995):
  H0: E[d_t] = 0, where d_t = g(e1_t) - g(e2_t), g = loss function
  H1: forecast 1 and forecast 2 have DIFFERENT accuracy on average

  Test statistic: DM = d̄ / √(V̂(d̄)) → N(0,1)

  Under squared error loss: d_t = e²_{1t} - e²_{2t}
  Under absolute error loss: d_t = |e_{1t}| - |e_{2t}|

  Harvey, Leybourne & Newbold (1997) small-sample correction is used by
  forecast::dm.test().
\n")

# Compare every pair of models (H-step forecasts)
model_names <- names(forecasts_h)
n_m <- length(model_names)
dm_mat <- matrix(NA_real_, n_m, n_m, dimnames = list(model_names, model_names))

for (i in seq_len(n_m)) {
  for (j in seq_len(n_m)) {
    if (i == j) next
    e_i <- y_te_vec - as.numeric(forecasts_h[[i]]$mean)
    e_j <- y_te_vec - as.numeric(forecasts_h[[j]]$mean)
    
    # Check if forecasts are identical to avoid zero variance error
    if (all(abs(e_i - e_j) < 1e-10)) {
      dm_mat[i, j] <- 1.0000  # p-value = 1 (cannot reject H0 of equal accuracy)
      next
    }

    dm_out <- tryCatch(
      forecast::dm.test(e_i, e_j, alternative = "two.sided", h = 1, power = 2),
      error = function(e) list(p.value = NA)
    )
    dm_mat[i, j] <- round(dm_out$p.value, 4)
  }
}
cat("DM p-value matrix (row vs. column; H0: equal accuracy; < 0.05 = significant):\n")
print(dm_mat)

# Detailed DM report for best vs. second-best (by RMSFE)
rmsfe_rank <- sort(point_tbl[, "RMSFE"])
top1_nm <- names(rmsfe_rank)[1]; top2_nm <- names(rmsfe_rank)[2]
e_top1  <- y_te_vec - as.numeric(forecasts_h[[top1_nm]]$mean)
e_top2  <- y_te_vec - as.numeric(forecasts_h[[top2_nm]]$mean)

if (all(abs(e_top1 - e_top2) < 1e-10)) {
  cat(sprintf("\nDM test: %s  vs.  %s\n", top1_nm, top2_nm))
  cat("Forecasts are identical; DM test cannot be computed (p-value = 1.0).\n")
} else {
  dm_top <- tryCatch(
    forecast::dm.test(e_top1, e_top2, alternative = "two.sided", h = 1, power = 2),
    error = function(e) NULL
  )
  cat(sprintf("\nDM test: %s  vs.  %s\n", top1_nm, top2_nm))
  if (!is.null(dm_top)) print(dm_top) else cat("DM test failed due to numerical issues.\n")
}


# =============================================================================
# 10. CONSOLIDATED MODEL RANKING
# =============================================================================
banner("10. CONSOLIDATED MODEL RANKING")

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

cat("FINAL MODEL RANKING (lower avg_rank = better across point + density):\n")
print(combine_tbl[order(combine_tbl$avg_rank), ] |>
        (\(d) { d[, 2:5] <- round(d[, 2:5], 4); d })())


# =============================================================================
# 11. PRACTICAL WORKFLOW SUMMARY
# =============================================================================
cat("
================================================================
  LECTURE 11 -- KEY TAKEAWAYS

  MODEL IDENTIFICATION:
  1. Plot ACF and PACF of the STATIONARY series.
     AR(p):    PACF cuts off at lag p; ACF decays.
     MA(q):    ACF cuts off at lag q; PACF decays.
     ARMA(p,q):Both decay gradually → use IC to select order.

  ESTIMATION:
  2. Yule-Walker = fast, closed-form, always stationary -- but
     less efficient than ML; use only for AR.
  3. CSS-ML (default in Arima()) = best for mixed ARMA.
  4. Always check residual diagnostics: Ljung-Box, ARCH-LM,
     histogram (normality), Q-Q plot.

  FORECASTING:
  5. RECURSIVE simulation (expanding window) gives a more honest
     evaluation of real-time forecasting ability than a single split.
  6. Always fan-chart density forecasts to communicate uncertainty.

  EVALUATION:
  7. POINT:   RMSFE (primary) + BIAS (sanity check) + MAFE (robust).
  8. DENSITY: CRPS (primary) + LogS.  Both are PROPER scoring rules.
  9. SIGNIFICANCE: use the Diebold-Mariano test before declaring a
     winner -- often differences are not statistically significant.
 10. BENCHMARK: for inflation, a simple AR(1) or AR(2) is hard to
     beat (Stock & Watson 2007).  Report relative improvement.
================================================================
")
