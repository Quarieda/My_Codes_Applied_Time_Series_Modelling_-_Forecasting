# QUICK START GUIDE
## Inflation Forecasting Training - R Scripts

### ⚡ 5-Minute Setup

**Step 1: Open RStudio/Positron**
```r
# Set working directory to where you extracted these files
setwd("path/to/inflation_forecasting_training")
```

**Step 2: Run Everything**
```r
source("00_MASTER_RUN_ALL.R")
```

That's it! The script will:
- Install all required packages automatically
- Run all 6 models
- Generate comparison tables
- Create visualization plots
- Save all results

---

### 📋 If You're Short on Time

Run just the essential models:

```r
# Load utilities first (required)
source("00_utilities_and_setup.R")

# Benchmark model (fast - 1 minute)
source("01_FC_VAR_CV.R")

# Best performing model (moderate - 5 minutes)
source("03_TVP_VAR_SV1.R")

# Model comparison
source("07_model_comparison.R")
```

---

### 🎨 Customization Examples

#### Use Your Own Data
```r
# Replace the data generation line in any script:

# OLD:
Y_data <- generate_macro_data(n_obs = 120, n_vars = 3)

# NEW:
library(readxl)
Y_data <- read_excel("your_inflation_data.xlsx")
Y_data <- xts(Y_data[, -1], order.by = as.Date(Y_data[, 1]))
```

#### Adjust Forecast Horizon
```r
# In any model script, find:
h <- 12  # 12 quarters

# Change to:
h <- 8   # 8 quarters (2 years)
```

#### Speed Up MCMC Models
```r
# In Models 3, 4, or 5, reduce iterations:

# OLD:
n_burn <- 5000
n_post <- 10000

# NEW (faster):
n_burn <- 1000
n_post <- 2000
```

---

### 📊 Viewing Results

After running models:

```r
# Load any model result
results <- readRDS("results_03_TVP_VAR_SV1.rds")

# View forecast plot
print(results$plots$fan_chart)

# Check forecast accuracy
print(results$metrics$point)
print(results$metrics$density)

# Extract forecasts for Excel
write.csv(results$forecasts$point, "forecasts.csv")
```

---

### 🐛 Common Issues

**Issue:** Package won't install
```r
# Try manual installation
install.packages("PACKAGE_NAME", dependencies = TRUE, 
                 repos = "https://cloud.r-project.org/")
```

**Issue:** Out of memory during MCMC
```r
# Reduce sample size
Y_data <- generate_macro_data(n_obs = 80)  # Instead of 120

# Or reduce MCMC iterations (see above)
```

**Issue:** Script takes too long
```r
# Skip heavy models in master script:
RUN_MODEL_3_TVP_VAR_SV1 <- FALSE  # Skip MCMC models
RUN_MODEL_4_TVP_VAR_SV2 <- FALSE
RUN_MODEL_5_TVP_VAR_SVt <- FALSE
```

---

### 📈 Understanding Output

**Point Forecast Metrics (Lower is Better):**
- RMSFE: Root Mean Square Forecast Error
- MAE: Mean Absolute Error
- BIAS: Average forecast error (should be near 0)

**Density Forecast Metrics:**
- LPS: Log Predictive Score (HIGHER is better)
- CRPS: Continuous Ranked Probability Score (LOWER is better)

**Model Rankings:**
```r
summary <- readRDS("model_comparison_summary.rds")
print(summary$rankings)  # Shows which models perform best
```

---

### 🎯 For Training Presentations

Best visualizations to show:

```r
# 1. Fan chart (uncertainty bands)
results$plots$fan_chart

# 2. Model comparison
comparison <- readRDS("model_comparison_summary.rds")
comparison$plots$rmsfe_comparison

# 3. Time-varying coefficients (if using TVP models)
results$plots$tvp_evolution
```

---

### 💾 Saving for Later

All results are auto-saved as `.rds` files. To reload:

```r
# Next session:
results_model3 <- readRDS("results_03_TVP_VAR_SV1.rds")
comparison <- readRDS("model_comparison_summary.rds")

# Continue working with results
new_forecast <- predict_next_quarter(results_model3)
```

---

### 📞 Need Help?

1. Check README.md for detailed documentation
2. Each script has extensive comments explaining every line
3. Compare your output to expected metrics in model_comparison_summary.rds

---

**Remember:** The code is designed to be self-explanatory. Read the comments carefully - they explain every operation!

**For real forecasting:** Always use multiple models and ensemble forecasts for robust predictions.
