# semiselect

Semiparametric estimation of sample-selection models in R.

semiselect estimates the slope coefficients of a linear outcome equation when
the outcome is observed only for a selected sample. It does not assume that
the errors are jointly normal. Estimation has two steps:

1. Estimate the probability of selection.
2. Remove the selection correction, which is an unknown function of that
   probability, and estimate the slopes.

Any first step can be combined with any second step:

| First step | Second step |
|---|---|
| `"forest"`: random forest | `"robinson"`: Robinson-type partialling out |
| `"kernel"`: kernel regression | `"pairwise"`: pairwise differences |
| `"probit"`: probit | `"series"`: series approximation |

Two combinations have their own functions:

* `rrf()`: forest and Robinson, the estimator of Cook and Siddiqui (2020). The
  random forest is suited to selection equations with many variables.
* `ahn_powell()`: kernel and pairwise, the estimator of Ahn and Powell (1993).

## Installation

```r
# install.packages("remotes")
remotes::install_github("JonathanCook2/semiselect")
```

## Example

```r
library(semiselect)

# Simulated data; the true slope on x is one
d <- sim_selection(n = 500, h = "quadratic", seed = 1)

# Cook and Siddiqui (2020), with bootstrap standard errors
fit <- rrf(s ~ x + z, y ~ x, data = d, B = 200, seed = 1)
summary(fit)

# Ahn and Powell (1993), with analytic standard errors
summary(ahn_powell(s ~ x + z, y ~ x, data = d))

# Newey (2009): probit and series
summary(ssel(s ~ x + z, y ~ x, data = d, first = "probit",
             second = "series", inference = "analytic"))
```

The first formula is the selection equation and the second is the outcome
equation. To change the settings of a step, pass the result of its settings
function, for example `first = forest_first(num.trees = 2000)`.

## Standard errors

The default is a bootstrap that repeats both steps; use `cores` to run it in
parallel. Analytic standard errors (`inference = "analytic"`) are available for
kernel and pairwise, probit and pairwise, and probit and series. Asking for them
with any other combination is an error. See `?ssel` for details.

## References

Ahn, H. and Powell, J. L. (1993). Semiparametric estimation of censored
selection models with a nonparametric selection mechanism. *Journal of
Econometrics*, 58(1–2), 3–29. <https://doi.org/10.1016/0304-4076(93)90111-H>

Cook, J. A. and Siddiqui, S. (2020). Random forests and selected samples.
*Bulletin of Economic Research*, 72(3), 272–287.
<https://doi.org/10.1111/boer.12222>

Newey, W. K. (2009). Two-step series estimation of sample selection models.
*The Econometrics Journal*, 12(s1), S217–S229.
<https://doi.org/10.1111/j.1368-423X.2008.00263.x>
