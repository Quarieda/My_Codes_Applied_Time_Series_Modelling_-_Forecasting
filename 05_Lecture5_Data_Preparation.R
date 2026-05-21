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
# Lecture 1:  DATA PREPARATION FOR INFLATION FORECASTING
# -----------------------------------------------------------------------------
# Topics covered:
#   * Importing, cleaning, and transforming inflation data
#   * Handling missing observations, outliers, structural breaks
#   * Seasonal adjustment (X-13ARIMA-SEATS or STL fallback)
#   * Standard data transformations -- inflation, real GDP, interest rate
#
#    Data:    Chaotic_Data.csv (monthly; with missing values, outliers, regime
#          switches, time trend, skewness and excess kurtosis)
#
# Recent-development context:
#   - Carriero, Clark, Marcellino & Mertens (REStat 2024) on COVID-style
#     outliers in BVARs with stochastic volatility -- demonstrates that the
#     way you treat outliers materially affects forecasts.
#   - Hauzenberger, Huber & Koop (2024), "Macroeconomic forecasting using
#     BVARs" (Handbook of Macroeconomic Forecasting) -- emphasises careful
#     preprocessing as a prerequisite to good forecasts.
#   - Lenza & Primiceri (2022) -- removing vs. down-weighting the COVID
#     period materially changes parameter estimates.
#
# Required packages (recommended -- install once if missing):
#   install.packages(c(
#     "readr", "dplyr", "lubridate", "zoo", "imputeTS", "tsoutliers",
#     "strucchange", "seasonal", "forecast", "tseries", "ggplot2", "gridExtra"
#   ))
install.packages(c(
     "readr", "dplyr", "lubridate", "zoo", "imputeTS", "tsoutliers",
     "strucchange", "seasonal", "forecast", "tseries", "ggplot2", "gridExtra"))
# =============================================================================

# -----------------------------------------------------------------------------
# 0. House-keeping & flexible package loading
# -----------------------------------------------------------------------------
rm(list = ls())                                             # clean workspace
options(scipen = 999)                                       # disable scientific notation

# `need_pkg` -- hard requirement: aborts with a clear message if absent.
# `want_pkg` -- soft requirement: returns TRUE/FALSE so we can fall back to
#               a base-R alternative when the specialised package is not
#               installed. This makes the script robust to a fresh
#               installation while still RECOMMENDING best practice.
need_pkg <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(sprintf(
      "Required package '%s' not installed. Run: install.packages('%s')", pkg, pkg))
  }
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}
want_pkg <- function(pkg) {
  ok <- requireNamespace(pkg, quietly = TRUE)
  if (ok) suppressPackageStartupMessages(library(pkg, character.only = TRUE))
  ok
}

# Hard requirements
need_pkg("readr")
need_pkg("dplyr")
need_pkg("lubridate")
need_pkg("zoo")
need_pkg("forecast")
need_pkg("tseries")
need_pkg("ggplot2")
need_pkg("strucchange")

# Soft requirements -- we use these if available, else we fall back
HAVE_IMPUTE   <- want_pkg("imputeTS")
HAVE_TSOUT    <- want_pkg("tsoutliers")
HAVE_SEASONAL <- want_pkg("seasonal")
HAVE_GRIDEX   <- want_pkg("gridExtra")

cat("Optional packages status:\n")
cat(sprintf("  imputeTS   : %s\n", HAVE_IMPUTE))
cat(sprintf("  tsoutliers : %s\n", HAVE_TSOUT))
cat(sprintf("  seasonal   : %s (X-13ARIMA-SEATS interface)\n", HAVE_SEASONAL))
cat(sprintf("  gridExtra  : %s\n", HAVE_GRIDEX))
cat("If FALSE, the script falls back to base-R alternatives;",
    " installing them is strongly recommended for production use.\n", sep = "")

# -----------------------------------------------------------------------------
# 1. IMPORT DATA
# -----------------------------------------------------------------------------
DATA_PATH <- file.path("data", "Chaotic_Data.csv")
if (!file.exists(DATA_PATH)) {
  stop(sprintf("File '%s' not found. Run 00_Data_Simulation.R first.", DATA_PATH))
}

raw <- readr::read_csv(DATA_PATH, show_col_types = FALSE)
cat("\nRaw data dimensions: ", paste(dim(raw), collapse = " x "), "\n", sep = "")
cat("First few rows:\n"); print(head(raw))

raw$Date <- as.Date(raw$Date)
start_year  <- as.integer(format(min(raw$Date), "%Y"))
start_month <- as.integer(format(min(raw$Date), "%m"))

y_ts <- ts(raw$Inflation, start = c(start_year, start_month), frequency = 12)
cat(sprintf("Series spans: %s to %s, frequency = %d\n",
            format(min(raw$Date)), format(max(raw$Date)), frequency(y_ts)))

# -----------------------------------------------------------------------------
# 2. EXPLORATORY DATA ANALYSIS
# -----------------------------------------------------------------------------
moments_summary <- function(x) {
    x <- x[!is.na(x)]
        c(n        = length(x),
                mean     = mean(x),
                            sd       = sd(x),
                                            median   = median(x),
                                                                min      = min(x),
                                                                                        max      = max(x),
                                                                                                                    skewness = mean((x - mean(x))^3) / (mean((x - mean(x))^2))^1.5,
                                                                                                                                                    ex_kurt  = mean((x - mean(x))^4) / (mean((x - mean(x))^2))^2 - 3)
                                                                                                                                                                                    }
                                                                                                                                                                                                                    cat("\nMoment summary of raw inflation:\n")
                                                                                                                                                                                                                                                    print(round(moments_summary(raw$Inflation), 3))
                                                                                                                                                                                                                                                    
                                                                                                                                                                                                                                                                                    p_raw <- ggplot(raw, aes(x = Date, y = Inflation)) +
                                                                                                                                                                                                                                                                                                                      geom_line(colour = "steelblue", linewidth = 0.5, na.rm = TRUE) +
                                                                                                                                                                                                                                                                                                                                                          geom_point(data = subset(raw, is.na(Inflation)),
                                                                                                                                                                                                                                                                                                                                                                                                           aes(y = mean(raw$Inflation, na.rm = TRUE)),
                                                                                                                                                                                                                                                                                                                                                                                                                                                                         colour = "red", shape = 4, size = 2) +
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         labs(title    = "Raw monthly inflation (red x = missing)",
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                subtitle = "Chaotic_Data: missing values, outliers, regime shifts",
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                              x = NULL, y = "Inflation (%)") +
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                              theme_minimal(base_size = 11)
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                              print(p_raw)
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                              
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                              # -----------------------------------------------------------------------------
# 3. HANDLING MISSING VALUES
# -----------------------------------------------------------------------------
miss_idx <- which(is.na(y_ts))
cat(sprintf("\nMissing observations: %d (%.1f%%)\n",
            length(miss_idx), 100 * length(miss_idx) / length(y_ts)))

# Linear interpolation (always available)
y_lin <- zoo::na.approx(y_ts, na.rm = FALSE)
y_lin <- zoo::na.locf(y_lin, na.rm = FALSE)                 # leading NAs
y_lin <- zoo::na.locf(y_lin, fromLast = TRUE, na.rm = FALSE)# trailing NAs

# Model-based imputation
if (HAVE_IMPUTE) {
  y_kal <- imputeTS::na_kalman(y_ts, model = "auto.arima")
  cat("Used imputeTS::na_kalman for state-space imputation.\n")
} else {
  # forecast::na.interp -- STL-based imputation, always available
  y_kal <- forecast::na.interp(y_ts)
  cat("imputeTS not available -- used forecast::na.interp (STL-based).\n")
}

y_clean <- y_kal
cat(sprintf("Number of NAs after imputation: %d\n", sum(is.na(y_clean))))

# -----------------------------------------------------------------------------
# 4. OUTLIER DETECTION & TREATMENT
# -----------------------------------------------------------------------------
# (a) Robust MAD-based flag
mad_z   <- (y_clean - median(y_clean)) / mad(y_clean, constant = 1.4826)
mad_out <- which(abs(mad_z) > 4)
cat(sprintf("\nMAD-flagged outliers (|z| > 4): %d positions\n", length(mad_out)))

# (b) Chen & Liu (1993) joint detection if available
y_outlier_adj <- y_clean
if (HAVE_TSOUT) {
  out_chenliu <- tryCatch(
      tsoutliers::tso(y     = y_clean,
                          types = c("AO", "LS", "TC", "IO"),
                                              maxit = 1, maxit.iloop = 4,
                                                                  cval  = 3.5),
                                                                      error = function(e) { message("tso() failed: ", e$message); NULL }
                                                                        )
                                                                          if (!is.null(out_chenliu)) {
                                                                              cat("\nChen & Liu outliers detected:\n"); print(out_chenliu$outliers)
                                                                                  y_outlier_adj <- out_chenliu$yadj
                                                                                    }
                                                                                    } else {
                                                                                      cat("tsoutliers not available -- using forecast::tsclean fallback.\n")
                                                                                        y_outlier_adj <- forecast::tsclean(y_clean)
                                                                                        }

                                                                                        adj_df <- data.frame(Date = raw$Date,
                                                                                                             Original = as.numeric(y_clean),
                                                                                                                                  Adjusted = as.numeric(y_outlier_adj))
                                                                                                                                  p_adj <- ggplot(adj_df, aes(x = Date)) +
                                                                                                                                    geom_line(aes(y = Original, colour = "Original"), linewidth = 0.5) +
                                                                                                                                      geom_line(aes(y = Adjusted, colour = "Outlier-adjusted"), linewidth = 0.5) +
                                                                                                                                        scale_colour_manual(values = c(Original = "grey60",
                                                                                                                                                                         `Outlier-adjusted` = "firebrick"),
                                                                                                                                                                                               name = NULL) +
                                                                                                                                                                                                 labs(title = "Effect of outlier adjustment on the inflation series",
                                                                                                                                                                                                        y = "Inflation (%)", x = NULL) +
                                                                                                                                                                                                          theme_minimal(base_size = 11)
                                                                                                                                                                                                          print(p_adj)

# -----------------------------------------------------------------------------
# 5. STRUCTURAL BREAK DETECTION
# -----------------------------------------------------------------------------
y_vec <- as.numeric(y_outlier_adj)
x_lag <- c(NA, y_vec[-length(y_vec)])
df_brk <- data.frame(y = y_vec, x = x_lag)
df_brk <- df_brk[stats::complete.cases(df_brk), ]

fs <- strucchange::Fstats(y ~ x, data = df_brk, from = 0.15)
cat("\nsup-F test for an unknown break point:\n")
print(strucchange::sctest(fs))

bp <- strucchange::breakpoints(y ~ x, data = df_brk, h = 0.10)
cat("\nBai-Perron breakpoints (BIC-optimal):\n")
print(summary(bp))

bp_idx <- bp$breakpoints
if (!any(is.na(bp_idx)) && length(bp_idx) > 0) {
  bp_dates <- raw$Date[bp_idx + 1]                          # +1 to align with index
    cat("\nDetected break dates:\n"); print(bp_dates)
    } else {
      cat("\nNo breakpoints selected by BIC.\n")
      }

# -----------------------------------------------------------------------------
# 6. SEASONAL ADJUSTMENT
# -----------------------------------------------------------------------------
y_sa <- NULL
if (HAVE_SEASONAL) {
  sa_result <- tryCatch(seasonal::seas(y_outlier_adj),
                        error = function(e) NULL)
  if (!is.null(sa_result)) {
    y_sa <- seasonal::final(sa_result)
    cat("\nX-13 seasonal adjustment completed.\n")
  }
}
if (is.null(y_sa)) {
  stl_dec <- stl(y_outlier_adj, s.window = "periodic", robust = TRUE)
  y_sa    <- stl_dec$time.series[, "trend"] + stl_dec$time.series[, "remainder"]
  cat("\nUsed STL decomposition (X-13 unavailable or failed).\n")
}

sa_df <- data.frame(Date = raw$Date,
                    Original = as.numeric(y_outlier_adj),
                    SA       = as.numeric(y_sa))
p_sa <- ggplot(sa_df, aes(x = Date)) +
  geom_line(aes(y = Original, colour = "Original"), linewidth = 0.4) +
  geom_line(aes(y = SA,       colour = "Seasonally adjusted"), linewidth = 0.5) +
  scale_colour_manual(values = c(Original = "grey60",
                                 `Seasonally adjusted` = "darkgreen"),
                      name = NULL) +
  labs(title = "Original vs. seasonally adjusted inflation",
       y = "Inflation (%)", x = NULL) +
  theme_minimal(base_size = 11)
print(p_sa)

# -----------------------------------------------------------------------------
# 7. STANDARD DATA TRANSFORMATIONS (FRED-MD style)
# -----------------------------------------------------------------------------
# Codes (McCracken & Ng 2016):
#   1 = level                       4 = log
#   2 = first difference            5 = log first difference (* 100)
#   3 = second difference           6 = log second difference (* 100)
#   7 = (x_t/x_{t-1}) - 1
# For INFLATION    -> code 1 (already in growth-rate units).
# For REAL GDP     -> code 5 (annualised log-growth rate).
# For INTEREST RATE-> code 1 (level), or 2 if highly persistent.
apply_transformation <- function(x, code) {
  switch(as.character(code),
    "1" = x,
    "2" = c(NA, diff(x)),
    "3" = c(NA, NA, diff(x, differences = 2)),
    "4" = log(x),
    "5" = c(NA, diff(log(x)) * 100),
    "6" = c(NA, NA, diff(log(x), differences = 2) * 100),
    "7" = c(NA, (x[-1] / x[-length(x)]) - 1),
    stop("Unknown transformation code: ", code))
}

infl_lvl   <- apply_transformation(as.numeric(y_sa), code = 1)
infl_diff  <- apply_transformation(as.numeric(y_sa), code = 2)
# Demonstrate code 5 on a positive level series (shift inflation by +100; this
# is purely illustrative of the transformation, not real practice).
infl_loggr <- apply_transformation(as.numeric(y_sa) + 100, code = 5)

trans_df <- data.frame(Date = raw$Date,
                       Level = infl_lvl,
                       Diff  = infl_diff,
                       LogGr = infl_loggr)
cat("\nFirst 12 rows of transformations:\n"); print(head(trans_df, 12))

# -----------------------------------------------------------------------------
# 8. STATIONARITY TESTS
# -----------------------------------------------------------------------------
cat("\n--- Stationarity tests on level ---\n")
adf_lvl  <- suppressWarnings(tseries::adf.test(na.omit(y_sa)))
kpss_lvl <- suppressWarnings(tseries::kpss.test(na.omit(y_sa), null = "Level"))
print(adf_lvl); print(kpss_lvl)

cat("\n--- Stationarity tests on first difference ---\n")
adf_dif  <- suppressWarnings(tseries::adf.test(na.omit(diff(y_sa))))
kpss_dif <- suppressWarnings(tseries::kpss.test(na.omit(diff(y_sa)), null = "Level"))
print(adf_dif); print(kpss_dif)

# -----------------------------------------------------------------------------
# 9. EXPORT THE CLEANED DATA
# -----------------------------------------------------------------------------
clean_df <- data.frame(
  Date          = raw$Date,
  Inflation_Raw = raw$Inflation,
  Inflation_Imp = as.numeric(y_clean),
  Inflation_Adj = as.numeric(y_outlier_adj),
  Inflation_SA  = as.numeric(y_sa),
  Regime        = raw$Regime
)
out_path <- file.path("data", "Chaotic_Data_Cleaned.csv")
write.csv(clean_df, file = out_path, row.names = FALSE)
cat(sprintf("\nCleaned data saved to: %s\n", out_path))

# -----------------------------------------------------------------------------
# 10. KEY TAKEAWAYS
# -----------------------------------------------------------------------------
cat("
================================================================
  LECTURE 1 -- KEY TAKEAWAYS
  1. Always plot the data first.
  2. Impute missing values with a model-based method (Kalman/STL).
  3. Detect AND treat outliers (Chen & Liu 1993 in tsoutliers).
  4. Test for structural breaks BEFORE choosing a model.
  5. Seasonally adjust monthly/quarterly data with X-13ARIMA-SEATS
     (or STL as a robust open-source alternative).
  6. Apply the FRED-MD transformation appropriate to each variable
     (inflation -> level; GDP -> log-growth; rates -> level).
  7. Verify stationarity with both ADF and KPSS tests.
================================================================
")
