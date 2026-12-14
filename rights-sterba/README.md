# rsquare_mlm(): R-square decomposition for multilevel models

`rsquare_mlm()` decomposes the model-implied variance of a level-1 outcome in a two- or three-level Blimp model fit with the latent variable specification. It reports the proportions due to fixed slopes, random intercept variation, random slope variation, and level-1 residual variation, relative to the total variance and to the variance at each level (Rights & Sterba, 2019). It follows rblimp's conventions and uses rblimp's internal helpers.

## Use

Until the function is in rblimp, load it inside rblimp's namespace so it can use the package's internal helpers:

```r
library(rblimp)

rsq_env <- new.env(parent = asNamespace('rblimp'))
sys.source('rsquare_mlm.R', envir = rsq_env)
rsquare_mlm <- rsq_env$rsquare_mlm
registerS3method('print', 'blimp_rsquare', rsq_env$print.blimp_rsquare)

# fit the model with saved imputations, then
rsquare_mlm(model, 'empower')
```

The model must be fit with `nimps` (e.g., `nimps = 20`), because the predictor covariance matrices come from the imputed data sets. The function's roxygen documentation in `rsquare_mlm.R` describes the supported models, the models it rejects and why, and how each row is computed.

## Files

| File | Contents |
|---|---|
| `rsquare_mlm.R` | The function, its internal helpers, and the print method, with roxygen documentation. |
| `test-rsquare_mlm.R` | Regression tests on mock models. Run from this folder with `testthat::test_file('test-rsquare_mlm.R')`. |
| `demo.R` | Fits a two-level random slope model to the `worksat` data and calls `rsquare_mlm()`, `distribution_plots()`, and `diagnostic_plots()`. Uses the regular Blimp build. |
| `validation.R` | Fits each model with Blimp's older mixed-model syntax and the latent specification and compares the decompositions. Run from this folder. |
| `REVIEW.md` | Summary of the two code reviews, design decisions, validation results, and limitations. |

## Status

Checked against Blimp's older mixed-model syntax, row by row: two-level models with one and two random slopes (including an uncentered slope predictor), a two-level equation with a predictor centered at another variable's random intercept, and a three-level growth model. Heterogeneous within-cluster variance matches Blimp's `Variance Mean` exactly. The `options = 'hev'` model currently needs the regular Blimp build.

## References

Rights, J. D., & Sterba, S. K. (2019). Quantifying explained variance in multilevel models: An integrative framework for defining R-squared measures. *Psychological Methods, 24*(3), 309–338.

Snijders, T. A. B., & Bosker, R. J. (2012). *Multilevel analysis: An introduction to basic and advanced multilevel modeling* (2nd ed.). Sage.
