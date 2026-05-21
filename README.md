# Inflation Forecasting Training: Modern Time Series Econometrics

## Overview

This comprehensive R training package provides **production-ready implementations** of six state-of-the-art inflation forecasting models, covering the spectrum from classical to cutting-edge econometric approaches. Designed for central bank researchers, macroeconometricians, and policy analysts.

**Author:** Training Facilitator  
**Date:** May 2026  
**R Version:** 4.6.0  
**Software:** Positron IDE

---

## 📚 Models Implemented

### 1. **FC-VAR-CV** — Fixed Coefficient VAR with Constant Variance
- **Benchmark model** based on Sims (1980)
- OLS and Bayesian estimation with Minnesota prior
- Fast computation, interpretable parameters
- **Best for:** Stable economic periods, baseline comparisons

### 2. **TVP-VAR-CV** — Time-Varying Parameter VAR with Constant Variance
- Parameters evolve via random walk (Kalman filter estimation)
- Captures structural breaks and regime changes
- Constant error variance
- **Best for:** Gradual policy changes, evolving dynamics

### 3. **TVP-VAR-SV-1** — TVP-VAR with Random Walk Stochastic Volatility
- Time-varying parameters **AND** time-varying volatility
- Log-volatility follows random walk
- Full Bayesian inference via MCMC (bsvars package)
- **Best for:** Great Moderation, COVID-19 uncertainty shifts

### 4. **TVP-VAR-SV-2** — TVP-VAR with AR(1) Stochastic Volatility
- Mean-reverting stochastic volatility (stationary AR(1) process)
- Better for temporary volatility spikes
- Realistic post-shock dynamics
- **Best for:** Transitory inflation shocks, energy price volatility

### 5. **TVP-VAR-SVt** — TVP-VAR with SV and Fat-Tailed Errors
- Student-t distributed innovations (estimated degrees of freedom)
- Robust to outliers and extreme events
- Superior density forecasts during crises
- **Best for:** Crisis forecasting, supply chain disruptions, pandemics

### 6. **TVP-VAR-GARCH** — TVP-VAR with GARCH Conditional Heteroskedasticity
- GARCH(1,1) volatility clustering
- Deterministic volatility (given past shocks)
- Fast estimation via recursive least squares + univariate GARCH
- **Best for:** Financial market linkages, inflation-asset price dynamics

---

## 🎯 Key Features

### For Training Participants
- ✅ **Line-by-line commented code** — Every operation explained
- ✅ **Self-contained scripts** — Run independently or sequentially
- ✅ **Minimal facilitator support** — Code is self-documenting
- ✅ **Publication-quality output** — Professional plots and tables
- ✅ **Reproducible** — Fixed random seeds, session info saved

### Technical Highlights
- ✅ **Point forecasts** — RMSFE, MAE, BIAS, MAPE
- ✅ **Interval forecasts** — Confidence/credible intervals
- ✅ **Density forecasts** — Full predictive distribution
- ✅ **Comprehensive evaluation** — LPS, CRPS, Diebold-Mariano tests
- ✅ **Model comparison** — Statistical tests and ranking
- ✅ **Fan charts** — Uncertainty visualization
- ✅ **MCMC diagnostics** — Convergence checks, effective sample size

---

## 📁 File Structure

```
inflation_forecasting_training/
│
├── 00_utilities_and_setup.R         # Package management, helper functions
├── 00_MASTER_RUN_ALL.R              # Run all models sequentially
│
├── 01_FC_VAR_CV.R                   # Model 1: Fixed Coefficient VAR
├── 02_TVP_VAR_CV.R                  # Model 2: Time-Varying Parameter VAR
├── 03_TVP_VAR_SV1.R                 # Model 3: TVP-VAR + Random Walk SV
├── 04_TVP_VAR_SV2.R                 # Model 4: TVP-VAR + AR(1) SV
├── 05_TVP_VAR_SVt.R                 # Model 5: TVP-VAR + SV + Fat Tails
├── 06_TVP_VAR_GARCH.R               # Model 6: TVP-VAR + GARCH
│
├── 07_model_comparison.R            # Comprehensive model evaluation
│
├── README.md                        # This file
└── inflation_forecasting_overview.md  # Theoretical background
```

---

## 🚀 Quick Start

### Option 1: Run Everything
```r
# In RStudio or Positron
source("00_MASTER_RUN_ALL.R")
```
This will:
1. Load all packages (automatically installing if needed)
2. Run all six models sequentially
3. Generate comprehensive comparison
4. Save all results and plots
5. Export CSV tables

**Estimated time:** 15-30 minutes (depending on your machine)

### Option 2: Run Individual Models
```r
# Load utilities first
source("00_utilities_and_setup.R")

# Then run any model
source("01_FC_VAR_CV.R")        # Fast: ~1 minute
source("03_TVP_VAR_SV1.R")      # Slower: ~5-10 minutes (MCMC)
```

### Option 3: Run Specific Sections
```r
# Customize execution in master script
RUN_MODEL_1_FC_VAR_CV <- TRUE
RUN_MODEL_2_TVP_VAR_CV <- FALSE  # Skip this model
RUN_MODEL_3_TVP_VAR_SV1 <- TRUE
# ... etc
source("00_MASTER_RUN_ALL.R")
```

---

## 📊 Output Files

### Model Results (RDS files)
```r
# Load any model result
results <- readRDS("results_01_FC_VAR_CV.rds")

# Extract components
forecasts <- results$forecasts$point          # Point forecasts (xts object)
forecast_draws <- results$forecasts$draws     # Density forecast draws
metrics <- results$metrics$point              # Point forecast metrics
density_metrics <- results$metrics$density    # Density metrics (LPS, CRPS)
plots <- results$plots$fan_chart              # ggplot object

# Display plot
print(plots)
```

### Comparison Summary
```r
# Load comprehensive comparison
summary <- readRDS("model_comparison_summary.rds")

# View rankings
print(summary$rankings)

# Best model recommendations
summary$best_overall                          # Best overall
summary$recommendations$policy_communication  # For policy use
summary$recommendations$crisis_periods        # For crisis forecasting
```

### CSV Tables (for Excel/reporting)
- `point_forecast_metrics.csv` — RMSFE, MAE, BIAS for all models
- `density_forecast_metrics.csv` — LPS, CRPS for all models
- `model_rankings.csv` — Ranked performance table

---

## 📦 Package Requirements

### Essential Packages (auto-installed)
```r
tidyverse, forecast, vars, scoringRules, parallel, zoo, xts, lubridate,
bsvars, stochvol, mvtnorm, Matrix, coda, MCMCpack, ggplot2, gridExtra,
scales, RColorBrewer, dlm, KFAS, FKF, rugarch, rmgarch
```

### Optional Packages (enhanced functionality)
```r
bayesianVARs, BVAR, GIGrvg
```

All packages managed via `need_pkg()` and `want_pkg()` functions.

---

## 🎓 Usage in Training

### For Participants
1. **Run scripts sequentially** — Start with utilities, then Model 1, 2, etc.
2. **Read comments carefully** — Every line is explained
3. **Examine outputs** — Check plots, metrics, diagnostics
4. **Experiment** — Change parameters, lag orders, sample sizes

### For Facilitators
1. **Customize data** — Replace `generate_macro_data()` with actual data
2. **Adjust MCMC** — Reduce iterations for quick demos, increase for precision
3. **Focus areas** — Skip models if time-constrained
4. **Discussion points** — Use comparison tables to discuss model selection

### Code Navigation
```r
# Each script has clear section markers:
# ========================================
# SECTION 1: DATA PREPARATION
# ========================================

# Line-level comments explain operations:
fcst_point[step, ] <- t(beta_final) %*% X_fcst  # Forecast using final TVP parameters
```

---

## 🔬 Methodological Notes

### Data Generation
Scripts use synthetic data by default:
```r
Y_data <- generate_macro_data(
  n_obs = 120,              # 30 years quarterly
  n_vars = 3,               # Inflation, Output Gap, Interest Rate
  include_breaks = TRUE,    # Structural breaks
  sv_type = "sv"            # Stochastic volatility
)
```

**For real data:**
```r
# Load your data
Y_data <- read.csv("your_data.csv")
Y_data <- xts(Y_data[, -1], order.by = as.Date(Y_data[, 1]))

# Then proceed with train-test split
split <- create_train_test(Y_data, test_size = 12)
```

### Forecast Evaluation Metrics

**Point Forecasts:**
- **MSFE** — Mean Squared Forecast Error
- **RMSFE** — Root MSFE (same units as data)
- **MAE** — Mean Absolute Error (robust to outliers)
- **BIAS** — Mean forecast error (positive = over-forecasting)
- **MAPE** — Mean Absolute Percentage Error

**Density Forecasts:**
- **LPS** — Log Predictive Score (higher is better)
- **CRPS** — Continuous Ranked Probability Score (lower is better)

**Statistical Tests:**
- **Diebold-Mariano** — Test if two forecasts differ significantly

### MCMC Convergence
Models 3-5 use MCMC. Check diagnostics:
```r
# Trace plots (visual check)
plot(posterior$para[, "sigma"])

# Effective sample size (should be > 1000)
coda::effectiveSize(posterior$para)

# Geweke diagnostic (should be < 2)
coda::geweke.diag(posterior$para)
```

---

## 📖 References

### Core Papers
1. **Sims (1980)** — "Macroeconomics and Reality", *Econometrica*
2. **Primiceri (2005)** — "Time Varying Structural VARs", *REStud*
3. **Koop & Korobilis (2010)** — "Bayesian Multivariate Time Series Methods"
4. **Clark (2011)** — "Real-Time Density Forecasts with Stochastic Volatility"
5. **Chan & Eisenstat (2018)** — "Bayesian Model Comparison for TVP-VARs"
6. **Chiu et al. (2017)** — "Stochastic Volatility with ARMA Innovations"

### R Package Documentation
- `bsvars`: https://cran.r-project.org/package=bsvars
- `stochvol`: https://cran.r-project.org/package=stochvol
- `vars`: https://cran.r-project.org/package=vars
- `scoringRules`: https://cran.r-project.org/package=scoringRules

### Textbooks
- **Koop & Korobilis (2010)**: *Bayesian Multivariate Time Series Methods for Empirical Macroeconomics*
- **Chan (2017)**: *Notes on State-Space Models*
- **Kim & Nelson (1999)**: *State-Space Models with Regime Switching*

---

## 🛠️ Troubleshooting

### Package Installation Issues
```r
# If a package fails to install
install.packages("PACKAGE_NAME", dependencies = TRUE)

# If still failing, try different repository
install.packages("PACKAGE_NAME", repos = "https://cloud.r-project.org/")

# For Bioconductor packages
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install("PACKAGE_NAME")
```

### Memory Issues (Large MCMC)
```r
# Reduce MCMC iterations
n_burn <- 1000   # Instead of 5000
n_post <- 2000   # Instead of 10000

# Or run models sequentially and clean up
rm(list = ls())
gc()
source("03_TVP_VAR_SV1.R")
```

### Slow Computation
```r
# Enable parallel processing (already configured)
n_cores <- parallel::detectCores() - 1

# Reduce forecast horizon
h <- 4  # Instead of 12

# Use smaller dataset
Y_data <- generate_macro_data(n_obs = 80)  # Instead of 120
```

---

## 📧 Support & Feedback

For questions or feedback on this training package, please contact your training facilitator.

**Training Context:**
- Central Bank of Nigeria — Monetary Policy Department
- WAIFEM Graduate Programme
- Inflation Forecasting and Monetary Policy Analysis

---

## 📄 License

This training material is provided for **educational purposes**. 

- ✅ Use in training, teaching, research
- ✅ Modify for your institution's needs
- ✅ Share with colleagues (attribution appreciated)

---

## ✨ Acknowledgments

This training package synthesizes best practices from:
- Federal Reserve Bank of Minneapolis (Sims)
- Federal Reserve Bank of Cleveland (Clark, Koop)
- Reserve Bank of Australia (Koop, Korobilis)
- European Central Bank (Primiceri)
- Modern BVAR package developers (bsvars, bayesianVARs teams)

---

## 🎯 Learning Outcomes

After completing this training, participants will be able to:

1. ✅ Estimate and forecast with classical and Bayesian VARs
2. ✅ Implement time-varying parameter models via Kalman filter
3. ✅ Understand stochastic volatility and its estimation
4. ✅ Handle fat-tailed distributions for crisis forecasting
5. ✅ Evaluate density forecasts using modern scoring rules
6. ✅ Select models based on statistical criteria
7. ✅ Interpret and communicate forecast uncertainty
8. ✅ Produce publication-quality forecast visualizations

---

**Happy Forecasting! 📈📊**

*For the most accurate inflation forecasts, combine multiple model specifications and monitor real-time performance.*
