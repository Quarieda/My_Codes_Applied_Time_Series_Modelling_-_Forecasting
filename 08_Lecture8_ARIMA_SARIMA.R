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
# Lecture 2:  ARIMA AND SEASONAL ARIMA (SARIMA) FOR INFLATION
# -----------------------------------------------------------------------------
# Topics covered:
#   * Model identification (ACF, PACF, information criteria)
#   * Estimation and forecasting -- point, interval, and density forecasts
#   * Conditional / scenario forecasting
#   * Forecast evaluation:
#       - Point      : RMSFE, MSFE, MAFE, BIAS
#       - Density    : Log Predictive Score (LogS), Continuous Ranked
#                      Probability Score (CRPS)
#   * Model selection by forecast performance
#
# Data:    NonChaotic_Data.csv (monthly; stable, seasonal, no missing,
#          no breaks, no heavy tails)  -- per the brief.
#
# Recent-development context:
#   - Hyndman & Athanasopoulos (2021), "Forecasting: Principles and Practice"
#     (3rd ed.) -- the de-facto reference for the `forecast` package.
#   - Stock & Watson (2007) "Why Has US Inflation Become Harder to Forecast?"
#     JMCB -- shows that simple ARIMA-style benchmarks remain hard to beat.
#   - Faust & Wright (2013), Handbook of Economic Forecasting -- benchmark
#     comparison studies.
#   - Gneiting & Raftery (2007), "Strictly Proper Scoring Rules", JASA.
#     This is the foundational paper for CRPS / LogS.
#
# Required packages:
install.packages(c(
     "readr", "dplyr", "lubridate", "forecast", "tseries",
     "ggplot2", "scoringRules"
))
# =============================================================================

# -----------------------------------------------------------------------------
# 0. House-keeping & package loading
# -----------------------------------------------------------------------------
rm(list = ls())
options(scipen = 999)
set.seed(20251231L)                                          # reproducible MC sims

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
need_pkg("forecast"); need_pkg("tseries"); need_pkg("ggplot2")
HAVE_SCORINGRULES <- want_pkg("scoringRules")               # essential for density eval
if (!HAVE_SCORINGRULES) {
  message("scoringRules not available; CRPS/LogS will be computed manually.\n",
          "  Install via:  install.packages('scoringRules')")
}

# -----------------------------------------------------------------------------
# 1. LOAD AND INSPECT THE DATA
# -----------------------------------------------------------------------------
DATA_PATH <- file.path("data", "NonChaotic_Data.csv")
if (!file.exists(DATA_PATH))
  stop("Run 00_Data_Simulation.R first to generate NonChaotic_Data.csv")

df <- readr::read_csv(DATA_PATH, show_col_types = FALSE)
df$Date <- as.Date(df$Date)
cat("Data summary:\n"); print(summary(df))

start_yr <- as.integer(format(min(df$Date), "%Y"))
start_mo <- as.integer(format(min(df$Date), "%m"))
y <- ts(df$Inflation, start = c(start_yr, start_mo), frequency = 12)

# Quick exploratory plots: line plot, ACF, PACF, seasonal subseries
par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
plot(y, main = "Monthly inflation (NonChaotic_Data)",
     ylab = "Inflation (%)", col = "steelblue")
acf(y,  main = "ACF",  lag.max = 36)
pacf(y, main = "PACF", lag.max = 36)
forecast::ggseasonplot(y, year.labels = FALSE,
                       main = "Seasonal subseries") |>
  print()                                                    # ggplot is printed
par(mfrow = c(1, 1))

# -----------------------------------------------------------------------------
# 2. MODEL IDENTIFICATION
# -----------------------------------------------------------------------------
# Strategy:
#   (i)  Run a stationarity test to decide d (= order of regular differencing)
#  (ii)  Run a seasonal-stationarity test to decide D (seasonal differencing)
# (iii)  Compare a few candidate (p, d, q)(P, D, Q) specifications via AIC/BIC
# (iv)   Use auto.arima() as a cross-check.

# Decide d via the KPSS-driven `ndiffs()` (level stationary?)
d_est <- forecast::ndiffs(y,   test = "kpss", alpha = 0.05)
D_est <- forecast::nsdiffs(y,  test = "seas", alpha = 0.05)
cat(sprintf("\nndiffs (regular) = %d, nsdiffs (seasonal) = %d\n", d_est, D_est))

# Hand-picked candidates (the user can extend this grid)
candidates <- list(
  ARIMA_010   = c(0, d_est, 0),
  ARIMA_110   = c(1, d_est, 0),
  ARIMA_011   = c(0, d_est, 1),
  ARIMA_111   = c(1, d_est, 1),
  ARIMA_210   = c(2, d_est, 0),
  ARIMA_212   = c(2, d_est, 2)
)

# Function to fit an ARIMA model and return AIC/BIC. We use Arima() (the
# `forecast` wrapper around stats::arima) because it always returns AIC/BIC
# in a comparable form.
fit_one <- function(order, seas_order = c(0, 0, 0)) {
  forecast::Arima(y, order = order, seasonal = list(order = seas_order, period = 12),
                  method = "CSS-ML")
}

# Fit each candidate (non-seasonal) and store IC values
ic_tbl <- data.frame(model = character(0), AIC = numeric(0),
                     BIC = numeric(0), AICc = numeric(0))
for (nm in names(candidates)) {
  fit <- tryCatch(fit_one(candidates[[nm]]), error = function(e) NULL)
  if (!is.null(fit))
    ic_tbl <- rbind(ic_tbl,
                    data.frame(model = nm, AIC = AIC(fit),
                               BIC = BIC(fit), AICc = fit$aicc))
}

# Add a SARIMA candidate motivated by the seasonal MA(1) we built into the data
fit_sarima <- tryCatch(
  fit_one(order = c(1, d_est, 0), seas_order = c(0, D_est, 1)),
  error = function(e) NULL
)
if (!is.null(fit_sarima))
  ic_tbl <- rbind(ic_tbl,
                  data.frame(model = "SARIMA(1,0,0)(0,0,1)[12]",
                             AIC = AIC(fit_sarima), BIC = BIC(fit_sarima),
                             AICc = fit_sarima$aicc))

cat("\nInformation criteria for candidate models:\n")
print(ic_tbl[order(ic_tbl$BIC), ])

# auto.arima cross-check (allow seasonal terms)
auto_fit <- forecast::auto.arima(y, seasonal = TRUE, stepwise = FALSE,
                                 approximation = FALSE, ic = "bic")
cat("\nauto.arima selected model:\n"); print(auto_fit)
cat(sprintf("auto.arima AIC = %.2f, BIC = %.2f\n", AIC(auto_fit), BIC(auto_fit)))

# -----------------------------------------------------------------------------
# 3. TRAIN / TEST SPLIT  (last 24 months held out)
# -----------------------------------------------------------------------------
H_TEST <- 24                                                 # length of the test window
n      <- length(y)
y_tr   <- subset(y, end   = n - H_TEST)                      # training set
y_te   <- subset(y, start = n - H_TEST + 1)                  # holdout set
cat(sprintf("\nTrain: %d obs   Test: %d obs\n", length(y_tr), length(y_te)))

# Re-fit our top candidates on the training set
fit_a <- forecast::Arima(y_tr, order = c(1, 0, 0))
fit_b <- forecast::Arima(y_tr, order = c(1, 0, 1))
fit_c <- forecast::Arima(y_tr, order = c(2, 0, 2))
fit_d <- forecast::Arima(y_tr, order = c(1, 0, 0),
                         seasonal = list(order = c(0, 0, 1), period = 12))
fit_auto <- forecast::auto.arima(y_tr, seasonal = TRUE, stepwise = FALSE,
                                 approximation = FALSE, ic = "bic")

models <- list(`ARIMA(1,0,0)`         = fit_a,
               `ARIMA(1,0,1)`         = fit_b,
               `ARIMA(2,0,2)`         = fit_c,
               `SARIMA(1,0,0)(0,0,1)` = fit_d,
               `auto.arima`           = fit_auto)

# -----------------------------------------------------------------------------
# 4. POINT + INTERVAL FORECASTS (RECURSIVE / FIXED-ORIGIN)
# -----------------------------------------------------------------------------
# `forecast()` returns mean (point), lower/upper bounds at user-specified
# levels (interval), and a normal predictive distribution. Default 80% / 95%.
forecasts_h <- lapply(models, function(m) forecast::forecast(m, h = H_TEST,
                                                              level = c(80, 95)))

# Plot the auto.arima forecast for visualization
fc_auto <- forecasts_h[["auto.arima"]]
print(autoplot(fc_auto) +
        autolayer(y_te, series = "Actual") +
        labs(title = "auto.arima h-step forecast vs. actual",
             y = "Inflation (%)", x = NULL) +
        theme_minimal(base_size = 11))

# -----------------------------------------------------------------------------
# 5. DENSITY FORECASTS BY MONTE CARLO SIMULATION
# -----------------------------------------------------------------------------
# `forecast::Arima` produces a Gaussian predictive distribution with mean
# = $hat{y}_{t+h}$ and SD that grows with horizon h. To get a full
# *empirical* predictive density we simulate many future paths.
N_DRAWS <- 2000                                              # # of MC paths (raise to 5000 for production)
sim_paths <- function(fit, h, n_draws) {
  out <- replicate(n_draws,
                   simulate(fit, nsim = h, future = TRUE, bootstrap = FALSE))
  # `out` is h x n_draws when h > 1; ensure it's a matrix even when h = 1
  if (is.null(dim(out))) out <- matrix(out, nrow = h)
  out                                                        # h x N_DRAWS
}
dens_paths <- lapply(models, function(m) sim_paths(m, h = H_TEST,
                                                    n_draws = N_DRAWS))
str(dens_paths[[1]])

# -----------------------------------------------------------------------------
# 6. CONDITIONAL FORECAST / SCENARIO ANALYSIS
# -----------------------------------------------------------------------------
# A "conditional forecast" pins down some future values (or future innovations)
# and asks how the rest of the path evolves.  For ARIMA, a clean way is to
# inject a SHOCK SCENARIO into the innovation process.  We illustrate two:
#   Scenario A: a sequence of SUSTAINED POSITIVE shocks (an oil spike)
#   Scenario B: a one-off NEGATIVE shock at h = 6
shock_path_A <- rep(0.5, H_TEST)                             # +0.5 ppt each month
shock_path_B <- numeric(H_TEST); shock_path_B[6] <- -1.5     # one-off -1.5 at month 6

# Re-simulate from the auto.arima fit, adding the shock to each draw
sim_with_shock <- function(fit, h, n_draws, shock_vec) {
  base <- replicate(n_draws,
                    simulate(fit, nsim = h, future = TRUE, bootstrap = FALSE))
  if (is.null(dim(base))) base <- matrix(base, nrow = h)
  sweep(base, 1, shock_vec, FUN = "+")                       # add shock per horizon
}
cf_A <- sim_with_shock(fit_auto, h = H_TEST, n_draws = N_DRAWS, shock_path_A)
cf_B <- sim_with_shock(fit_auto, h = H_TEST, n_draws = N_DRAWS, shock_path_B)

# Compute the median + 80% credible interval for each scenario
quant_band <- function(M) {
  data.frame(med = apply(M, 1, median),
             lo  = apply(M, 1, quantile, probs = 0.10),
             hi  = apply(M, 1, quantile, probs = 0.90))
}
qA <- quant_band(cf_A); qB <- quant_band(cf_B)
qA$h <- 1:H_TEST; qB$h <- 1:H_TEST
qA$Scenario <- "A: +0.5 sustained shock"
qB$Scenario <- "B: -1.5 one-off shock at h = 6"

print(ggplot(rbind(qA, qB), aes(x = h, y = med, ymin = lo, ymax = hi,
                                fill = Scenario, colour = Scenario)) +
        geom_ribbon(alpha = 0.25, colour = NA) + geom_line(linewidth = 0.7) +
        labs(title = "Scenario / conditional forecasts (auto.arima)",
             y = "Inflation (%)", x = "Forecast horizon (months)") +
        theme_minimal(base_size = 11))

# -----------------------------------------------------------------------------
# 7. POINT-FORECAST EVALUATION (RMSFE, MSFE, MAFE, BIAS)
# -----------------------------------------------------------------------------
y_te_vec <- as.numeric(y_te)
point_eval <- function(fc_mean, y_actual) {
  err   <- y_actual - fc_mean
  c(MSFE = mean(err^2),
    RMSFE = sqrt(mean(err^2)),
    MAFE  = mean(abs(err)),
    BIAS  = mean(err),
    MAPE  = mean(abs(err / y_actual)) * 100)
}
point_tbl <- t(sapply(forecasts_h,
                      function(f) point_eval(as.numeric(f$mean), y_te_vec)))
cat("\nPoint-forecast evaluation (lower is better, except BIAS which should ~0):\n")
print(round(point_tbl, 4))

# -----------------------------------------------------------------------------
# 8. DENSITY-FORECAST EVALUATION (CRPS, LogS)
# -----------------------------------------------------------------------------
# The function `crps_sample(y, dat)` in scoringRules takes:
#   y   -- length-n vector of OBSERVED outcomes
#   dat -- n x m MATRIX of m simulated draws per observation
# We have rows = horizon, cols = MC draws, so the input is already (n x m).

dens_eval_manual <- function(y_obs, sim_mat) {
  # Sample CRPS via the energy-form formula:
  #   CRPS = E|Y - y| - 0.5 * E|Y - Y'|
  # Estimated from the sample by averaging over draws.
  m  <- ncol(sim_mat)
  n  <- length(y_obs)
  stopifnot(nrow(sim_mat) == n)
  crps <- numeric(n); logs <- numeric(n)
  for (i in seq_len(n)) {
    s    <- sim_mat[i, ]
    crps[i] <- mean(abs(s - y_obs[i])) -
               0.5 * mean(abs(outer(s, s, "-")))
    # Log score via Gaussian KDE (Silverman bandwidth)
    bw_i <- max(bw.nrd(s), 1e-6)
    logs[i] <- -log(mean(dnorm(y_obs[i], mean = s, sd = bw_i)))
  }
  list(CRPS = crps, LogS = logs)
}

dens_tbl <- data.frame(model = names(dens_paths),
                       mean_CRPS = NA_real_,
                       mean_LogS = NA_real_)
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
cat("\nDensity-forecast evaluation (lower is better):\n")
dens_tbl_sorted <- dens_tbl[order(dens_tbl$mean_CRPS), ]
dens_tbl_sorted$mean_CRPS <- round(dens_tbl_sorted$mean_CRPS, 4)
dens_tbl_sorted$mean_LogS <- round(dens_tbl_sorted$mean_LogS, 4)
print(dens_tbl_sorted)

# -----------------------------------------------------------------------------
# 9. MODEL SELECTION BY FORECAST PERFORMANCE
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
cat("\nFINAL MODEL RANKING (lower avg_rank = better):\n")
print(combine_tbl[order(combine_tbl$avg_rank), ])

# Diebold-Mariano test between the best two models for ROBUSTNESS
best_two_idx <- order(combine_tbl$avg_rank)[1:2]
best_two_nm  <- as.character(combine_tbl$model)[best_two_idx]
fc_best  <- as.numeric(forecasts_h[[best_two_nm[1]]]$mean)
fc_2nd   <- as.numeric(forecasts_h[[best_two_nm[2]]]$mean)
err_best <- y_te_vec - fc_best
err_2nd  <- y_te_vec - fc_2nd
dm <- forecast::dm.test(err_best, err_2nd, alternative = "two.sided",
                        h = 1, power = 2)
cat(sprintf("\nDiebold-Mariano test: %s vs %s\n", best_two_nm[1], best_two_nm[2]))
print(dm)

# -----------------------------------------------------------------------------
# 10. KEY TAKEAWAYS
# -----------------------------------------------------------------------------
cat("
================================================================
  LECTURE 2 -- KEY TAKEAWAYS
  1. Identify (p, d, q)(P, D, Q) by combining ACF/PACF, IC, and
     auto.arima cross-checks.
  2. Always evaluate on a true holdout sample.
  3. RMSFE / MSFE / MAFE / BIAS = standard POINT-forecast metrics.
  4. CRPS and LogS are PROPER scoring rules for density forecasts.
     Lower is better for both.
  5. Use the Diebold-Mariano test to assess significance of forecast
     accuracy differences.
  6. Beating an ARIMA benchmark for inflation is HARD (Stock & Watson 2007).
================================================================
")
