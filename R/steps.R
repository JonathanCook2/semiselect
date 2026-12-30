# Specifications and implementations of the two estimation steps.

# ---------------------------------------------------------------------------
# First step: probability of selection
# ---------------------------------------------------------------------------

#' First-step options: random forest
#'
#' Settings for estimating the probability of selection with the honest
#' (double-sample) regression forest of Wager and Athey (2018), as used by
#' Cook and Siddiqui (2020). The forest is fit with [grf::regression_forest()]
#' to the 0/1 selection indicator, and its out-of-bag predictions are used, so
#' an observation's own selection status never enters its own estimated
#' probability.
#'
#' The defaults follow Cook and Siddiqui (2020): subsamples of half the data,
#' a minimum node size of one, and one randomly chosen variable tried at each
#' split. Splits are chosen by mean squared error with no balance constraint
#' (`alpha = 0`).
#'
#' @param num.trees Number of trees.
#' @param sample.fraction Fraction of the data drawn, without replacement, to
#'   grow each tree. Half of the draw chooses the splits and the other half
#'   supplies the leaf estimates.
#' @param min.node.size Target minimum number of observations in a leaf.
#' @param mtry Number of variables tried at each split. Values larger than
#'   the number of selection variables are reduced to that number.
#' @param alpha Maximum imbalance of a split, passed to
#'   [grf::regression_forest()]. The default of zero imposes no constraint.
#'
#' @return An object of class `ssel_first` for the `first` argument of
#'   [ssel()].
#' @references
#' Cook, J. A. and Siddiqui, S. (2020). Random forests and selected samples.
#' *Bulletin of Economic Research*, 72(3), 272--287. \doi{10.1111/boer.12222}
#'
#' Wager, S. and Athey, S. (2018). Estimation and inference of heterogeneous
#' treatment effects using random forests. *Journal of the American
#' Statistical Association*, 113(523), 1228--1242.
#' \doi{10.1080/01621459.2017.1319839}
#' @seealso [probit_first()], [ssel()]
#' @examples
#' forest_first(num.trees = 500, mtry = 2)
#' @export
forest_first <- function(num.trees = 1000, sample.fraction = 0.5,
                         min.node.size = 1, mtry = 1, alpha = 0) {
  check_forest_args(num.trees, sample.fraction, min.node.size, mtry, alpha)
  structure(list(method = "forest", num.trees = num.trees,
                 sample.fraction = sample.fraction,
                 min.node.size = min.node.size, mtry = mtry, alpha = alpha),
            class = "ssel_first")
}

#' First-step options: probit
#'
#' Estimates the probability of selection by a probit regression of the
#' selection indicator on the selection variables. This imposes a linear
#' index in the selection equation and serves as the parametric baseline.
#'
#' @return An object of class `ssel_first` for the `first` argument of
#'   [ssel()].
#' @seealso [forest_first()], [kernel_first()], [ssel()]
#' @examples
#' probit_first()
#' @export
probit_first <- function() {
  structure(list(method = "probit"), class = "ssel_first")
}

# ---------------------------------------------------------------------------
# Second step: removing the selection correction
# ---------------------------------------------------------------------------

#' Second-step options: Robinson-type partialling out
#'
#' Removes the selection correction as in Robinson (1988) and Cook and
#' Siddiqui (2020). The outcome and each regressor are regressed on the
#' estimated probability of selection, \eqn{\hat P}, within the selected
#' sample, and the slope coefficients are obtained by least squares (without
#' an intercept) of \eqn{y - \hat E(y \mid \hat P)} on
#' \eqn{x - \hat E(x \mid \hat P)}. The conditional expectations are
#' out-of-bag predictions from honest regression forests.
#'
#' @inheritParams forest_first
#' @param num.trees Number of trees in each forest.
#'
#' @return An object of class `ssel_second` for the `second` argument of
#'   [ssel()].
#' @references
#' Cook, J. A. and Siddiqui, S. (2020). Random forests and selected samples.
#' *Bulletin of Economic Research*, 72(3), 272--287. \doi{10.1111/boer.12222}
#'
#' Robinson, P. M. (1988). Root-N-consistent semiparametric regression.
#' *Econometrica*, 56(4), 931--954. \doi{10.2307/1912705}
#' @seealso [series_second()], [ssel()]
#' @examples
#' robinson_second(num.trees = 500)
#' @export
robinson_second <- function(num.trees = 1000, sample.fraction = 0.5,
                            min.node.size = 1, alpha = 0) {
  check_forest_args(num.trees, sample.fraction, min.node.size, 1, alpha)
  structure(list(method = "robinson", inner = "forest",
                 num.trees = num.trees, sample.fraction = sample.fraction,
                 min.node.size = min.node.size, alpha = alpha),
            class = "ssel_second")
}

#' Second-step options: series approximation
#'
#' Approximates the selection correction by a polynomial in the estimated
#' probability of selection, as in Das, Newey and Vella (2003) and, with a
#' probit first step, as in Newey (2009), whose variance estimator is
#' available with `inference = "analytic"` (see [ssel()]). Within the selected
#' sample, the outcome is regressed by least squares on the regressors, an
#' intercept and orthogonal polynomial terms in \eqn{\hat P}; the coefficients
#' on the regressors are returned. The intercept is not identified separately
#' from the correction and is not reported.
#'
#' @param degree Degree of the polynomial, or `"cv"` to choose it by
#'   leave-one-out cross-validation over `1:max.degree`.
#' @param max.degree Largest degree considered when `degree = "cv"`.
#'
#' @return An object of class `ssel_second` for the `second` argument of
#'   [ssel()].
#' @references
#' Das, M., Newey, W. K. and Vella, F. (2003). Nonparametric estimation of
#' sample selection models. *The Review of Economic Studies*, 70(1), 33--58.
#' \doi{10.1111/1467-937X.00236}
#'
#' Newey, W. K. (2009). Two-step series estimation of sample selection
#' models. *The Econometrics Journal*, 12(s1), S217--S229.
#' \doi{10.1111/j.1368-423X.2008.00263.x}
#' @seealso [robinson_second()], [ssel()]
#' @examples
#' series_second(degree = 3)
#' series_second()  # degree chosen by cross-validation
#' @export
series_second <- function(degree = "cv", max.degree = 6) {
  if (!(identical(degree, "cv") ||
        (is.numeric(degree) && length(degree) == 1 && degree >= 1 &&
         degree == round(degree)))) {
    stop("`degree` must be a positive integer or \"cv\".", call. = FALSE)
  }
  if (!(is.numeric(max.degree) && length(max.degree) == 1 &&
        max.degree >= 1 && max.degree == round(max.degree))) {
    stop("`max.degree` must be a positive integer.", call. = FALSE)
  }
  structure(list(method = "series", degree = degree, max.degree = max.degree),
            class = "ssel_second")
}

# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

check_forest_args <- function(num.trees, sample.fraction, min.node.size,
                              mtry, alpha) {
  is_count <- function(v) is.numeric(v) && length(v) == 1 && !is.na(v) &&
    v >= 1 && v == round(v)
  if (!is_count(num.trees)) stop("`num.trees` must be a positive integer.",
                                 call. = FALSE)
  if (!(is.numeric(sample.fraction) && length(sample.fraction) == 1 &&
        sample.fraction > 0 && sample.fraction < 1)) {
    stop("`sample.fraction` must be strictly between 0 and 1.", call. = FALSE)
  }
  if (!is_count(min.node.size)) {
    stop("`min.node.size` must be a positive integer.", call. = FALSE)
  }
  if (!is_count(mtry)) stop("`mtry` must be a positive integer.", call. = FALSE)
  if (!(is.numeric(alpha) && length(alpha) == 1 && alpha >= 0 &&
        alpha < 0.25)) {
    stop("`alpha` must be in [0, 0.25).", call. = FALSE)
  }
  invisible(TRUE)
}

# Resolve a step given as a string or as a specification object.
resolve_first <- function(first) {
  if (inherits(first, "ssel_first")) return(first)
  if (is.character(first) && length(first) == 1) {
    return(switch(first,
      forest = forest_first(),
      kernel = kernel_first(),
      probit = probit_first(),
      stop("Unknown first step \"", first,
           "\". Use \"forest\", \"kernel\" or \"probit\".", call. = FALSE)))
  }
  stop("`first` must be \"forest\", \"kernel\", \"probit\", or the result ",
       "of forest_first(), kernel_first() or probit_first().", call. = FALSE)
}

resolve_second <- function(second) {
  if (inherits(second, "ssel_second")) return(second)
  if (is.character(second) && length(second) == 1) {
    return(switch(second,
      robinson = robinson_second(),
      pairwise = pairwise_second(),
      series = series_second(),
      stop("Unknown second step \"", second,
           "\". Use \"robinson\", \"pairwise\" or \"series\".",
           call. = FALSE)))
  }
  stop("`second` must be \"robinson\", \"pairwise\", \"series\", or the ",
       "result of robinson_second(), pairwise_second() or series_second().",
       call. = FALSE)
}

# Out-of-bag predictions from an honest regression forest. `clusters` groups
# rows that are copies of one observation (bootstrap), so that subsampling
# and the out-of-bag test treat them as a unit.
oob_forest <- function(X, Y, spec, mtry, clusters, num.threads) {
  args <- list(X = X, Y = Y, num.trees = spec$num.trees,
               sample.fraction = spec$sample.fraction,
               min.node.size = spec$min.node.size, mtry = mtry,
               honesty = TRUE, honesty.fraction = 0.5, alpha = spec$alpha,
               ci.group.size = 1, num.threads = num.threads)
  if (!is.null(clusters)) args$clusters <- clusters
  fit <- do.call(grf::regression_forest, args)
  pred <- stats::predict(fit)$predictions
  if (anyNA(pred)) {
    stop("Some observations received no out-of-bag prediction; ",
         "increase `num.trees`.", call. = FALSE)
  }
  pred
}

# First step: estimated probability of selection for every row of Z.
# Returns list(P = <vector>, info = <list>, details = <list>); `info` holds
# what an analytic variance needs.
first_step <- function(spec, Z, s, clusters, num.threads) {
  switch(spec$method,
    forest = {
      list(P = oob_forest(Z, s, spec, mtry = min(spec$mtry, ncol(Z)),
                          clusters = clusters, num.threads = num.threads),
           info = list(), details = list())
    },
    probit = {
      fit <- suppressWarnings(stats::glm.fit(cbind(1, Z), s,
               family = stats::binomial(link = "probit")))
      if (!fit$converged) {
        warning("The probit first step did not converge.", call. = FALSE)
      }
      W <- cbind(1, Z)
      if (any(!is.finite(fit$coefficients))) {
        stop("The probit first step has collinear selection variables.",
             call. = FALSE)
      }
      list(P = fit$fitted.values,
           info = list(W = W, index = fit$linear.predictors),
           details = list())
    },
    kernel = kernel_first_fit(spec, Z, s, clusters))
}

# Second step: slope coefficients given P-hat for the selected sample.
# P_all is P-hat for the full sample (used for bandwidth rules); IV is the
# instrument matrix for the selected sample (pairwise step only).
second_step <- function(spec, P, X, y, clusters, num.threads, P_all = P,
                        IV = NULL) {
  switch(spec$method,
    pairwise = pairwise_fit(spec, P, X, y, P_all, IV),
    robinson = {
      PX <- matrix(P, ncol = 1)
      ry <- y - oob_forest(PX, y, spec, 1, clusters, num.threads)
      RX <- X
      for (j in seq_len(ncol(X))) {
        RX[, j] <- X[, j] - oob_forest(PX, X[, j], spec, 1, clusters,
                                       num.threads)
      }
      qrx <- qr(RX)
      if (qrx$rank < ncol(RX)) {
        stop("The partialled-out regressors are collinear.", call. = FALSE)
      }
      list(coef = qr.coef(qrx, ry), details = list(), info = list())
    },
    series = {
      degree <- spec$degree
      if (identical(degree, "cv")) {
        degree <- choose_degree(P, X, y, spec$max.degree)
      }
      fit <- series_fit(P, X, y, degree)
      list(coef = fit$coef, details = list(degree = degree),
           info = list(P = P, X = X, y = y, degree = degree))
    })
}

series_design <- function(P, X, degree) {
  nuniq <- length(unique(P))
  if (degree >= nuniq) {
    stop("Polynomial degree ", degree, " needs more than ", nuniq,
         " distinct values of the estimated probability.", call. = FALSE)
  }
  cbind(X, 1, stats::poly(P, degree = degree))
}

series_fit <- function(P, X, y, degree) {
  D <- series_design(P, X, degree)
  qrd <- qr(D)
  if (qrd$rank < ncol(D)) {
    stop("The regressors are collinear with the series terms in the ",
         "estimated probability.", call. = FALSE)
  }
  list(coef = qr.coef(qrd, y)[seq_len(ncol(X))], qr = qrd,
       resid = qr.resid(qrd, y))
}

# Leave-one-out cross-validation over polynomial degrees (PRESS statistic).
choose_degree <- function(P, X, y, max.degree) {
  max.degree <- min(max.degree, length(unique(P)) - 1)
  press <- rep(Inf, max.degree)
  for (d in seq_len(max.degree)) {
    fit <- tryCatch(series_fit(P, X, y, d), error = function(e) NULL)
    if (is.null(fit)) next
    h <- rowSums(qr.Q(fit$qr)^2)
    if (any(h > 1 - 1e-8)) next
    press[d] <- mean((fit$resid / (1 - h))^2)
  }
  if (all(!is.finite(press))) {
    stop("Cross-validation could not fit any polynomial degree.",
         call. = FALSE)
  }
  which.min(press)
}
