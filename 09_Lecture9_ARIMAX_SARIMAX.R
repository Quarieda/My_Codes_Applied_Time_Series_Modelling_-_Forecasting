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
# Lecture 3:  ARIMAX AND SARIMAX MODELS FOR INFLATION
# -----------------------------------------------------------------------------
# Topics covered:
#   * Adding exogenous regressors (oil price) to ARIMA/SARIMA
#   * Estimation
#   * Forecast comparison with simple ARIMA
#   * Point + interval + density + conditional/scenario forecasts
#   * Forecast evaluation (RMSFE / MSFE / BIAS / CRPS / LogS)
#   * Model selection via forecast performance
#
# Data:    NonChaotic_Data.csv (monthly inflation + oil price)
#          We use the LOG-CHANGE in oil price as the exogenous regressor X
#          because that is how oil typically affects inflation -- through
#          its growth rate, not its level (Hamilton 2003; Kilian 2009).
#
# Recent-development context:
#   - Kilian & Vigfusson (2017) on oil-price pass-through to inflation.
#   - Mishkin's (2007) survey on the role of energy prices in inflation.
#   - Garratt, Mitchell, Vahey (2014) on real-time density forecasts.
#
# Required packages:
#   install.packages(c(
#     "readr", "dplyr", "lubridate", "forecast", "tseries",
#     "ggplot2", "scoringRules"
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
need_pkg("forecast"); need_pkg("tseries"); need_pkg("ggplot2")
HAVE_SCORINGRULES <- want_pkg("scoringRules")

# -----------------------------------------------------------------------------
# 1. LOAD DATA
# -----------------------------------------------------------------------------
DATA_PATH <- file.path("data", "NonChaotic_Data.csv")
if (!file.exists(DATA_PATH))
  stop("Run 00_Data_Simulation.R first to generate NonChaotic_Data.csv")

df <- readr::read_csv(DATA_PATH, show_col_types = FALSE)
df$Date <- as.Date(df$Date)

start_yr <- as.integer(format(min(df$Date), "%Y"))
start_mo <- as.integer(format(min(df$Date), "%m"))
y    <- ts(df$Inflation,  start = c(start_yr, start_mo), frequency = 12)
xreg <- ts(df$Oil_LogChg, start = c(start_yr, start_mo), frequency = 12)

# Quick visualization
plot_df <- data.frame(Date = df$Date,
                      Inflation = as.numeric(y),
                      OilLogChg = as.numeric(xreg))
print(ggplot(plot_df, aes(x = Date)) +
        geom_line(aes(y = Inflation,    colour = "Inflation"))     +
        geom_line(aes(y = OilLogChg * 5, colour = "Oil log-change (x5)")) +
        scale_y_continuous(name = "Inflation (%)",
                           sec.axis = sec_axis(~ . / 5, name = "Oil log-change")) +
        scale_colour_manual(values = c(Inflation = "steelblue",
                                       `Oil log-change (x5)` = "darkorange"),
                            name = NULL) +
        labs(title = "Inflation and oil log-change (NonChaotic_Data)") +
        theme_minimal(base_size = 11))

# -----------------------------------------------------------------------------
# 2. PRE-MODELLING DIAGNOSTICS
# -----------------------------------------------------------------------------
cat("\n--- Stationarity of inflation ---\n")
print(suppressWarnings(tseries::adf.test(y)))
cat("\n--- Stationarity of oil log-change ---\n")
print(suppressWarnings(tseries::adf.test(xreg)))

ccf_obj <- ccf(as.numeric(xreg), as.numeric(y), lag.max = 12,
               main = "CCF: oil log-change leads inflation?", plot = FALSE)
cat("\nCross-correlation (oil log-change leads inflation):\n")
print(round(ccf_obj$acf[, , 1], 3))

# -----------------------------------------------------------------------------
# 3. TRAIN / TEST SPLIT
# -----------------------------------------------------------------------------
H_TEST <- 24
n      <- length(y)
y_tr   <- subset(y,    end   = n - H_TEST)
y_te   <- subset(y,    start = n - H_TEST + 1)
x_tr   <- subset(xreg, end   = n - H_TEST)
x_te   <- subset(xreg, start = n - H_TEST + 1)

cat(sprintf("\nTrain: %d obs  Test: %d obs\n", length(y_tr), length(y_te)))

# -----------------------------------------------------------------------------
# 4. FIT CANDIDATE MODELS
# -----------------------------------------------------------------------------
# (i) Pure ARIMA benchmark (no exogenous variable)
fit_arima <- forecast::auto.arima(y_tr, seasonal = TRUE, stepwise = TRUE,
                                  approximation = TRUE, ic = "bic",
                                  max.p = 3, max.q = 3, max.P = 1, max.Q = 1)
cat("\nBenchmark ARIMA (no X):\n"); print(fit_arima)

# (ii) ARIMAX -- contemporaneous oil log-change
fit_arimax <- forecast::auto.arima(y_tr, seasonal = TRUE, xreg = x_tr,
                                   stepwise = TRUE, approximation = TRUE,
                                   ic = "bic",
                                   max.p = 3, max.q = 3, max.P = 1, max.Q = 1)
cat("\nARIMAX with contemporaneous oil log-change:\n"); print(fit_arimax)

# (iii) ARIMAX with lagged oil (lags 0..3, motivated by Kilian-Vigfusson 2017)
build_lag_matrix <- function(x, lags) {
  M <- sapply(lags, function(k) c(rep(NA, k), x[seq_len(length(x) - k)]))
  colnames(M) <- paste0("oil_l", lags)
  M
}
xfull      <- as.numeric(c(x_tr, x_te))
xlags_full <- build_lag_matrix(xfull, lags = 0:3)
xlags_tr_all <- xlags_full[seq_len(length(x_tr)), , drop = FALSE]
xlags_te     <- xlags_full[(length(x_tr) + 1):length(xfull), , drop = FALSE]

trim_n        <- max(0:3) + 1                                 # 4 leading NAs to drop
y_tr_trim     <- subset(y_tr, start = trim_n)
xlags_tr_trim <- xlags_tr_all[trim_n:nrow(xlags_tr_all), , drop = FALSE]

fit_arimax_lag <- forecast::auto.arima(
  y_tr_trim, seasonal = TRUE, xreg = xlags_tr_trim,
  stepwise = TRUE, approximation = TRUE, ic = "bic",
  max.p = 3, max.q = 3, max.P = 1, max.Q = 1
)
cat("\nARIMAX with oil lags 0..3:\n"); print(fit_arimax_lag)

# (iv) Pure SARIMA(1,0,0)(0,0,1)[12] -- approximates the DGP
fit_sarima <- forecast::Arima(y_tr,
                              order    = c(1, 0, 0),
                              seasonal = list(order = c(0, 0, 1), period = 12))
cat("\nSARIMA(1,0,0)(0,0,1):\n"); print(fit_sarima)

ic_tbl <- data.frame(
  model = c("ARIMA (no X)", "ARIMAX (oil_t)", "ARIMAX (oil 0..3)",
            "SARIMA(1,0,0)(0,0,1)"),
  AIC   = c(AIC(fit_arima), AIC(fit_arimax), AIC(fit_arimax_lag), AIC(fit_sarima)),
  BIC   = c(BIC(fit_arima), BIC(fit_arimax), BIC(fit_arimax_lag), BIC(fit_sarima))
)
cat("\nIC ranking:\n"); print(ic_tbl[order(ic_tbl$BIC), ])

# -----------------------------------------------------------------------------
# 5. POINT + INTERVAL FORECASTS
# -----------------------------------------------------------------------------
fc_arima      <- forecast::forecast(fit_arima,      h = H_TEST, level = c(80, 95))
fc_arimax     <- forecast::forecast(fit_arimax,
                                    xreg = matrix(as.numeric(x_te), ncol = 1),
                                    level = c(80, 95))
fc_arimax_lag <- forecast::forecast(fit_arimax_lag, xreg = xlags_te,
                                    level = c(80, 95))
fc_sarima     <- forecast::forecast(fit_sarima,     h = H_TEST, level = c(80, 95))

forecasts_h <- list(`ARIMA (no X)`         = fc_arima,
                    `ARIMAX (oil_t)`       = fc_arimax,
                    `ARIMAX (oil 0..3)`    = fc_arimax_lag,
                    `SARIMA(1,0,0)(0,0,1)` = fc_sarima)

print(autoplot(fc_arimax) + autolayer(y_te, series = "Actual") +
        labs(title = "ARIMAX(oil_t) forecast vs actual",
             y = "Inflation (%)", x = NULL) +
        theme_minimal(base_size = 11))

# -----------------------------------------------------------------------------
# 6. DENSITY FORECASTS BY MONTE CARLO SIMULATION
# -----------------------------------------------------------------------------
N_DRAWS <- 5000

sim_paths_xreg <- function(fit, h, n_draws, xreg_future = NULL) {
  if (is.null(xreg_future)) {
    out <- replicate(n_draws,
                     simulate(fit, nsim = h, future = TRUE, bootstrap = FALSE))
  } else {
    out <- replicate(n_draws,
                     simulate(fit, nsim = h, future = TRUE, bootstrap = FALSE,
                              xreg = xreg_future))
  }
  if (is.null(dim(out))) out <- matrix(out, nrow = h)
  out
}

dens_paths <- list(
  `ARIMA (no X)`         = sim_paths_xreg(fit_arima,      H_TEST, N_DRAWS),
  `ARIMAX (oil_t)`       = sim_paths_xreg(fit_arimax,     H_TEST, N_DRAWS,
                                          xreg_future = matrix(as.numeric(x_te), ncol = 1)),
  `ARIMAX (oil 0..3)`    = sim_paths_xreg(fit_arimax_lag, H_TEST, N_DRAWS,
                                          xreg_future = xlags_te),
  `SARIMA(1,0,0)(0,0,1)` = sim_paths_xreg(fit_sarima,     H_TEST, N_DRAWS)
)

# -----------------------------------------------------------------------------
# 7. CONDITIONAL / SCENARIO FORECAST
# -----------------------------------------------------------------------------
# Conditioning on a scenario for the EXOGENOUS regressor is the natural way
# to do conditional forecasting in an ARIMAX/SARIMAX framework.
shock_oil_A <- as.numeric(x_te); shock_oil_A[1:6] <- shock_oil_A[1:6] + 0.10
shock_oil_B <- as.numeric(x_te); shock_oil_B[1:6] <- shock_oil_B[1:6] - 0.08

simA <- sim_paths_xreg(fit_arimax, H_TEST, N_DRAWS,
                       xreg_future = matrix(shock_oil_A, ncol = 1))
simB <- sim_paths_xreg(fit_arimax, H_TEST, N_DRAWS,
                       xreg_future = matrix(shock_oil_B, ncol = 1))
simC <- sim_paths_xreg(fit_arimax, H_TEST, N_DRAWS,
                       xreg_future = matrix(as.numeric(x_te), ncol = 1))

quant_band <- function(M, lo = 0.10, hi = 0.90) {
  data.frame(med = apply(M, 1, median),
             lo  = apply(M, 1, quantile, probs = lo),
             hi  = apply(M, 1, quantile, probs = hi))
}
qA <- quant_band(simA); qA$h <- 1:H_TEST; qA$Scenario <- "A: Oil +10% shock"
qB <- quant_band(simB); qB$h <- 1:H_TEST; qB$Scenario <- "B: Oil -8% slump"
qC <- quant_band(simC); qC$h <- 1:H_TEST; qC$Scenario <- "C: Baseline"

print(ggplot(rbind(qA, qB, qC), aes(x = h, y = med, ymin = lo, ymax = hi,
                                    fill = Scenario, colour = Scenario)) +
        geom_ribbon(alpha = 0.20, colour = NA) + geom_line(linewidth = 0.7) +
        labs(title = "Conditional / scenario inflation forecasts (ARIMAX)",
             y = "Inflation (%)", x = "Forecast horizon (months)") +
        theme_minimal(base_size = 11))

# -----------------------------------------------------------------------------
# 8. POINT-FORECAST EVALUATION
# -----------------------------------------------------------------------------
y_te_vec <- as.numeric(y_te)
point_eval <- function(fc_mean, y_actual) {
  err <- y_actual - fc_mean
  c(MSFE  = mean(err^2),
    RMSFE = sqrt(mean(err^2)),
    MAFE  = mean(abs(err)),
    BIAS  = mean(err),
    MAPE  = mean(abs(err / y_actual)) * 100)
}
point_tbl <- t(sapply(forecasts_h,
                      function(f) point_eval(as.numeric(f$mean), y_te_vec)))
cat("\nPoint-forecast evaluation:\n")
print(round(point_tbl, 4))

# -----------------------------------------------------------------------------
# 9. DENSITY-FORECAST EVALUATION (CRPS, LogS)
# -----------------------------------------------------------------------------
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

dens_tbl <- data.frame(model = names(dens_paths),
                       mean_CRPS = NA_real_, mean_LogS = NA_real_)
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
dens_tbl_sorted <- dens_tbl[order(dens_tbl$mean_CRPS), ]
dens_tbl_sorted$mean_CRPS <- round(dens_tbl_sorted$mean_CRPS, 4)
dens_tbl_sorted$mean_LogS <- round(dens_tbl_sorted$mean_LogS, 4)
cat("\nDensity-forecast evaluation:\n"); print(dens_tbl_sorted)

# -----------------------------------------------------------------------------
# 10. MODEL SELECTION + DM TEST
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

err_arima  <- y_te_vec - as.numeric(fc_arima$mean)
err_arimax <- y_te_vec - as.numeric(fc_arimax$mean)
dm <- forecast::dm.test(err_arima, err_arimax, alternative = "two.sided",
                        h = 1, power = 2)
cat("\nDiebold-Mariano: ARIMA (no X) vs ARIMAX (oil_t)\n"); print(dm)

# -----------------------------------------------------------------------------
# 11. KEY TAKEAWAYS
# -----------------------------------------------------------------------------
cat("
================================================================
  LECTURE 3 -- KEY TAKEAWAYS
  1. Oil enters inflation models as a LOG-CHANGE (Hamilton, Kilian).
  2. ARIMAX is a one-line addition: just supply 'xreg' to Arima().
  3. For multi-horizon ARIMAX forecasts you MUST provide a future
     path of xreg (this is the natural conditioning device).
  4. Compare ARIMAX vs ARIMA with the Diebold-Mariano test.
  5. The BIAS metric matters as much as RMSFE for inflation
     forecasts that feed into a Phillips-curve / Taylor-rule chain.
================================================================
")
