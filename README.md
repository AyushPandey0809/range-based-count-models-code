# Range-based estimators for negative binomial regression

R code for the range (window) estimators of NB2 regression.

The estimators keep the NB2 model, log E[y | x] = x'β with Var(y | x) = μ + αμ², but replace the log-probability of each observed count with the log-probability of a window around it:

$$\hat\theta = \arg\max_\theta \sum_i \log P_\theta(y_i - w_i \le Y \le y_i + w_i), \qquad w_i = \max\left(R, \lfloor p y_i / 100 \rfloor\right),$$

with the lower bound truncated at 0.


| Estimator             | Window               | Setting                                                                                     |
| --------------------- | -------------------- | ------------------------------------------------------------------------------------------- |
| NB2                   | R = 0, p = 0         | maximum likelihood                                                                          |
| fR (fixed range)      | ±R                   | exact likelihood of an NB count observed with additive uniform counting error on {−R, …, R} |
| pB (percentage based) | ±p% of y             | proportional counting error                                                                 |
| uRp (union)           | the wider of the two | a fixed error at low counts, a proportional one at high counts                              |


Each window probability is a difference of two NB distribution functions, evaluated on the log scale, so a fit costs about the same as NB2 whatever the window width. The gradient in β is analytic, and standard errors come from the sandwich formula (the window objective is not a likelihood, so inverse-Hessian standard errors are not valid in general).

## Using the estimators

Requires R ≥ 4.4 and no other packages.

```r
source("R/estimators.R")
source("R/inference.R")
source("R/fit_range.R")

fit <- fit_range(y ~ x1 + x2, data = d, R = 20)          # fR, window +-20
fit <- fit_range(y ~ x1 + x2, data = d, p = 20)          # pB, window +-20% of y
fit <- fit_range(y ~ x1 + x2, data = d, R = 20, p = 20)  # uRp
fit                                       # coefficients, alpha, sandwich and model-based SEs
coef_table(fit)                           # the same table as a data frame
predict_range(fit, newdata)               # predicted mean counts
```

`fit_range()` returns `beta`, `disp` (α), `vcov_sandwich`, `vcov_model`, `converged` and `dists()`, a function that gives the NB2 predictive distribution (mean, log-pmf, CDF, quantiles) for a new design matrix.

`examples/fit_example.R` simulates NB2 counts with ±20 counting error and compares NB2 with fR20, pB20 and uRp20/20 (it uses `MASS` to check the NB2 fit):

```
Rscript examples/fit_example.R
```

Choosing the window: if the size of the counting error is roughly known, for example from the counting protocol, set R to its half-width. A window much wider than the error can predict worse than NB2. Otherwise, choose the window by cross-validation, grouped by site when sites are counted more than once.

Without the formula interface, `fit_window(y, X1, R, p, start)` fits the same models from a design matrix `X1` whose first column is the intercept, named `Intercept`. Starting values come from `poisson_start(y, X1)`.

## Data

The pedestrian count data used in the paper were provided by the North Carolina Department of Transportation and are not distributed with this repository. The code here does not need them.

## Repository layout


| Path                     | Contents                                                                       |
| ------------------------ | ------------------------------------------------------------------------------ |
| `R/estimators.R`         | Window objective and its gradient, `fit_window()`, NB2 predictive distribution |
| `R/inference.R`          | Sandwich covariance and coefficient tables                                     |
| `R/fit_range.R`          | Formula interface: `fit_range()`, `predict_range()`                            |
| `examples/fit_example.R` | A short worked example                                                         |


## License

MIT, see [LICENSE](LICENSE).