# semiselect 0.1.0

* First release.
* `ssel()` estimates sample-selection models in two steps. The first step can
  be a random forest, kernel regression or probit; the second can be
  Robinson-type partialling out, pairwise differences or a series
  approximation.
* `rrf()` is a shortcut for the estimator of Cook and Siddiqui (2020), and
  `ahn_powell()` for the estimator of Ahn and Powell (1993).
* Standard errors come from a bootstrap that repeats both steps or, for three
  combinations of steps, from published asymptotic variances.
