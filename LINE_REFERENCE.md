# SVAR Enhancements - Line Reference Guide

## File: 17_Lecture17_SVAR.R

### Original Content Structure
```
Lines 1-99:      Header, packages, contact info
Lines 100-132:   Lecture description and requirements
Lines 134-175:   Housekeeping & data loading
Lines 177-221:   Train/test split & lag selection
Lines 224-296:   Reduced-form VAR estimation & Cholesky IRFs
Lines 312-375:   5a. Generalized Impulse Responses (GIRs)
Lines 378-438:   5b. Blanchard-Quah (long-run) identification
```

---

## NEW ENHANCEMENT SECTIONS (Lines 440-656)

### Section 5c: Sign Restrictions Identification
**Lines: 440-530 (91 lines)**

```r
440  # =============================================================================
441  # 5c. SIGN RESTRICTIONS IDENTIFICATION
442  # =============================================================================
     [Documentation: lines 443-450]
     
453  check_sign_restrictions <- function(B_mat, F_mat, J_mat, k, p_lag, irf_h = 8)
454-470  [Function body: validation logic for policy shock constraints]

472-493  [Main execution: 100 random rotations tested]
495-499  [Validation summary output]

501-513  [Conditional block: If valid candidates exist]
515-530  [Visualization: Cholesky vs Sign-Restricted comparison plot]
```

**Key Functions:**
- `check_sign_restrictions(B_mat, F_mat, J_mat, k, p_lag, irf_h = 8)` — Lines 453-470
  - Input: Structural matrix B, companion matrix F, selector J
  - Output: Logical vector (4 constraints tested)
  - Used to screen candidate rotations

**Key Variables:**
- `B_sign_cands` — List of valid B matrices (line 476)
- `sign_results` — 100×4 matrix of constraint satisfaction (line 477)
- `B_sign_avg` — Average of valid candidates (line 503)
- `irfs_sign` — IRFs under sign restrictions (line 507)
- `n_valid` — Count of rotations satisfying constraints (line 495)

**Outputs Produced:**
1. Console message: "Valid rotations: X / 100 (Y%)"
2. Table of constraint satisfaction summary
3. ggplot2 object: Comparative IRF chart
4. Objects: B_sign_avg, irfs_sign (stored in environment)

---

### Section 5d: Historical Shock Decomposition
**Lines: 532-613 (82 lines)**

```r
532  # =============================================================================
533  # 5d. HISTORICAL SHOCK DECOMPOSITION
534  # =============================================================================
     [Documentation: lines 535-540]

542  compute_historical_decomposition <- function(fit, B_struct, F_mat, J_mat, k, p_lag, var_idx)
543-569  [Function body: computes shock contributions over time]

571-576  [Main execution: Apply to Cholesky and Sign-Restricted]

578-585  [Data wrangling: Convert to long format for ggplot2]

587-594  [Visualization 1: Stacked area (Cholesky)]
596-602  [Visualization 2: Stacked area (Sign-Restricted)]

604-613  [Summary statistics: Mean ± SD by shock]
```

**Key Functions:**
- `compute_historical_decomposition(fit, B_struct, F_mat, J_mat, k, p_lag, var_idx)` — Lines 542-569
  - Input: Fitted model, structural matrix B, companion F, variable index
  - Output: T_eff × k matrix of contributions
  - Recovers structural shocks and computes cumulative effects

**Key Variables:**
- `inf_idx_num` — Variable index for Inflation (line 572, = 1)
- `contrib_hist_chol` — Historical decomposition, Cholesky (line 573)
- `contrib_hist_sign` — Historical decomposition, Sign-Restricted (line 575)
- `time_idx` — Time period labels (line 579)
- `hist_decomp_df` — Long-format data frame (line 580)
- `decomp_summary` — Summary statistics table (line 605)

**Outputs Produced:**
1. Two stacked area charts (one per identification method)
2. Summary table: 3 rows × 5 columns (shock, mean, sd per method)
3. Objects: contrib_hist_chol, contrib_hist_sign, hist_decomp_df, decomp_summary

---

### Section 5e: Comparative Identification Visualizations
**Lines: 615-656 (42 lines)**

```r
615  # =============================================================================
616  # 5e. COMPARATIVE IDENTIFICATION VISUALIZATIONS
617  # =============================================================================
     [Documentation: lines 618-619]

620-628  [Data aggregation: Combine 3 methods into single data frame]

630-637  [Visualization: Grouped bar chart comparing methods]

639-643  [Summary text output: Method pros/cons]

645-656  [Results storage: identification_results list]
```

**Key Data Structures:**
- `methods_lr` — Data frame for visualization (lines 621-628)
  - Rows: 27 (3 methods × 3 response vars × 3 shock vars)
  - Columns: response, shock, effect (cumulative IRF), method
  
- `identification_results` — Comprehensive results list (lines 646-656)
  - Elements: B_chol, B_bq, B_sign, irfs_chol, irfs_bq, irfs_sign, irfs_gir, contrib_chol, contrib_sign

**Outputs Produced:**
1. ggplot2 object: Grouped bar chart (9 facets)
2. Console output: Method comparison text
3. List object: identification_results with 9 elements
4. Variables available for downstream analysis: irfs_sign, irfs_gir, etc.

---

## Continuation of Original Code

### Section 6: Forecast Error Variance Decomposition (FEVD)
**Lines: 658-687 (original lines 440-469, now renumbered)**

```r
658  # No changes to FEVD section
659-687  [FEVD calculation and visualization - UNCHANGED]
```

### Sections 7-10: Forecasting & Evaluation
**Lines: 688-932 (original lines 470-714, now renumbered)**

```r
688-740  [Section 7: Point + Interval + Density Forecasts]
741-793  [Section 8: Conditional Forecasts]
794-897  [Section 9: Forecast Evaluation]
912-932  [Section 10: Key Takeaways]
```

---

## Quick Navigation

| Topic | Lines | Section |
|-------|-------|---------|
| Reduced-form VAR | 224-296 | 4 |
| GIRs | 312-375 | 5a |
| Blanchard-Quah | 378-438 | 5b |
| **Sign Restrictions** | **440-530** | **5c [NEW]** |
| **Historical Decomposition** | **532-613** | **5d [NEW]** |
| **Comparative Viz** | **615-656** | **5e [NEW]** |
| FEVD | 658-687 | 6 |
| Forecasting | 688-740 | 7 |
| Conditional Forecasts | 741-793 | 8 |
| Evaluation | 794-897 | 9 |
| Takeaways | 912-932 | 10 |

---

## Function Call Dependencies

```
compute_irfs()  [line 274]
    ↑
    └─ Called by check_sign_restrictions() [line 455]
    └─ Called by historical decomposition [line 573-576]

build_companion() [line 248]
    ↑
    └─ Called at line 287 (F_chol)
    └─ Used throughout new sections

compute_girs() [line 320]
    ↑
    └─ Called at line 357
    └─ Results stored and used in comparative viz
```

---

## Variable Scope & Availability

### From Original Code (Available to new sections)
```r
fit_chol        # Fitted VAR model object
B_chol          # Cholesky structural matrix (3×3)
B_bq            # Blanchard-Quah structural matrix (3×3)
F_chol          # Companion matrix
J               # Selector matrix
col_order       # Variable names: c("Output_Growth", "Inflation", "Policy_Rate")
irf_horizons    # c(0:20)
girs_chol       # Generalized IRFs
irfs            # Cholesky IRFs
irfs_bq         # BQ IRFs
```

### Created by New Sections (Available downstream)
```r
# Section 5c
B_sign_avg              # Average sign-restricted B matrix (3×3)
irfs_sign               # Sign-restricted IRFs (21×3×3)
sign_results            # Validation matrix (100×4)

# Section 5d
contrib_hist_chol      # Contributions matrix (T_eff×3)
contrib_hist_sign      # Contributions matrix (T_eff×3)
decomp_summary         # Summary table (3×5)

# Section 5e
identification_results # Comprehensive list of results
methods_lr             # Data frame for comparison
```

---

## Testing/Validation Commands

```r
# Verify 5c outputs
class(B_sign_avg)           # Should be "matrix"
dim(B_sign_avg)             # Should be 3 3
dim(irfs_sign)              # Should be 21 3 3
n_valid                     # Should be integer, 0-100

# Verify 5d outputs
class(contrib_hist_chol)    # Should be "matrix"
dim(contrib_hist_chol)      # Should be c(T_eff, 3)
head(decomp_summary)        # Check summary table

# Verify 5e outputs
class(identification_results) # Should be "list"
length(identification_results) # Should be 9
names(identification_results)  # Check all 9 components
```

---

## Integration Points for User Customization

### In Section 5c (Sign Restrictions)
- **Line 474:** `n_rotations <- 100` — Change number of candidate rotations
- **Line 478-479:** Constraint names — Modify for different restrictions
- **Line 507:** Horizon for constraint checking — Default 0:8, can be modified

### In Section 5d (Historical Decomposition)
- **Line 572:** `inf_idx_num <- 1` — Change to 2 or 3 for other variables
- **Line 551:** `n_steps <- 20` — Adjust how far back to look (affects computation)
- **Lines 593-594, 601-602:** Color palette — Change from "Set2" to other palettes

### In Section 5e (Comparative Viz)
- **Line 637:** Color palette — Change "Set1" to match other plots
- **Line 636:** Text angle — Modify axis.text.x angle

---

## Performance Profiling (Estimated)

| Section | Lines | Operations | Time |
|---------|-------|-----------|------|
| 5c | 91 | 100 × (IRF calc + validation) | ~5 sec |
| 5d | 82 | 2 × (T_eff × 20 × matrix ops) | ~3 sec |
| 5e | 42 | Data aggregation + 1 plot | ~2 sec |
| **Total** | **217** | | **~10 sec** |

---

**File Status: Ready for Production**
**Lines Added: 217 (440-530, 532-613, 615-656)**
**Lines Modified: 0**
**Lines Preserved: 715**
