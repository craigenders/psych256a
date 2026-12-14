# Review summary

Claude wrote `rsquare_mlm()`, and GPT reviewed it in two rounds. Claude fixed each finding and added a regression test for it. After that, the function was checked against Blimp. This document summarizes the findings, the fixes, the design decisions, and the limitations that remain.

## Round one

| Finding | Resolution |
|---|---|
| Nominal predictors were evaluated as all zeros. | Imputations are now read with rblimp's `imputation_frames()`, which returns the numeric codes sent to Blimp. Dummy codes such as `x.2` are evaluated as `x == 2`. |
| The level tables were labeled within/between, but they allocate terms by the predictor's level. | Kept by design (see below). The documentation says so, and the output lists level-1 predictors that are not centered within clusters. |
| Loadings in variance models were ignored. | The function no longer models the variance equation. When the residual variance varies across clusters (`options = 'hev'` or `var()`), it uses Blimp's `<y> Variance Mean` draws. |
| A second random intercept at a level was dropped. | Stops with an error. |
| Discrete and transformed outcomes were accepted. | Count, dropout, and transformed outcomes (e.g., `ln(y)`) stop with an error. Binary and ordinal outcomes were later supported on the latent response scale (see validation below). |
| Lags of the outcome that enter through definition variables were missed. | Definition variables are expanded recursively, and every predictor that can reach the equation is checked. |
| Modeled level-2 variables were treated as second level-1 outcomes. | A modeled variable counts as a level-1 outcome only if it varies within clusters. |
| Random effects with estimated loadings were treated as observed predictors. | A random effect loading must be fixed at 1, or the function stops. |
| Cluster IDs and predictor terms were not validated. | Errors for missing, one-to-one, or non-nested IDs, and for empty, infinite, or non-numeric terms. |
| The draw loop was slow. | Draws are processed in blocks by imputation, so 50,000 draws now take about 1 s instead of 5 s. |

## Round two

GPT confirmed the round-one fixes and raised seven more items, all of them fixed.

- Parentheses could hide a random effect from the loading check (`(x*b1)`), and parenthesized products failed (`(x*z)*b1`). Term factors now come from R's parser.
- The centering note gave false positives and false negatives. A term now counts as centered when it is centered by construction (`CENTER: groupmean`, `x - latent`, `x - x.mean[cluster]`, or a definition variable built that way), or when its cluster means are equal in every imputation, as with a balanced time variable.
- Nesting is checked in every imputation, not just the first.
- A level with zero variance produced a table of NAs. That table is now omitted.
- A transformed label passed through the `outcome` argument is rejected.
- The output footer now says that imputations are only approximately paired with iterations.

## Design decisions

- **Decomposition.** The total table follows Snijders and Bosker (2012, eqs. 7.9 to 7.10). The random intercept piece includes the intercept–slope covariances at the predictor means, and the random slope piece is tr(T₁₁Σ). This grouping matches the rows of Blimp's older mixed-model syntax.
- **Level tables.** Each term counts at the level where its predictor is measured (Rights & Sterba, 2019). Uncentered level-1 predictors keep their full variance at level 1, and the output lists them in a note.
- **Single outcome.** Models with more than one level-1 outcome (mediation, VAR) are rejected. Correlations between random effects across equations violate the assumption that random effects are independent of the predictors.

## Validation against Blimp

| Model | Older syntax | Function |
|---|---|---|
| Two random slopes, uncentered `male` (predictors / intercepts / slopes / residual) | .270 / .051 / .114 / .558 | .270 / .049 / .112 / .562 |
| Centered `jobsat` equation | .168 / .094 / .087 / .647 | .168 / .097 / .085 / .645 |
| Three-level growth (predictors / L2 intercepts / L2 slopes / L3 intercepts / L3 slopes / residual) | .272 / .179 / .007 / .074 / .013 / .450 | .271 / .179 / .007 / .075 / .013 / .450 |
| Heterogeneous variance, level-1 residual | 1.6307 (`Variance Mean`) | 1.6307 |

| Binary probit `turnover` (coefficients / intercepts / residual) | .185 / .022 / .788 | .185 / .022 / .788 |
| Seven-category probit `jobsat`, random slope (coefficients / intercepts / slopes / residual) | .259 / .042 / .034 / .660 | .259 / .047 / .031 / .657 |
| Binary logistic `turnover` (coefficients / intercepts / residual) | .039 / .019 / .941 | .165 / .021 / .809 |

The function rejected the mediation model, as intended.

**Logistic discrepancy.** For the binary logistic model, the intercept and residual rows agree, but Blimp's older syntax reports a coefficients row about one fifth of the function's. The function's value agrees with the probit fit of the same model: logit coefficients are about 1.6 to 1.8 times probit coefficients, which puts the fixed-part variance near .6 to .75 on the logit scale, and the function gives .67. Blimp's row implies about .14. This points to the R-square calculation for logistic outcomes in Blimp's older syntax, which should be checked.

## Limitations

- Predictor moments come from the saved imputations. Each imputation is paired with an equal block of iterations, which is an approximation. It affects the intervals more than the medians.
- The decomposition assumes that random effects are independent of the predictors. The function's checks catch the known ways a model can violate this, but not every possible latent-variable path.
- Grand-mean centering uses each imputed data set's mean rather than Blimp's estimated mean.
- Level variances exclude covariances between terms at different levels, so they need not sum exactly to the total.
- Multicategorical nominal outcomes are not supported. Blimp does not allow category-specific random effects in the latent specification, so its mixed-model syntax is the way to get those decompositions.
- Possible additions to rblimp: a `diag_grandmean_vars()` helper, and access to definition variables from the fitted object.
