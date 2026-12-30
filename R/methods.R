step_label <- function(first, second) {
  f <- switch(first$method, forest = "random forest",
              kernel = if (identical(first$scaling, "sd")) {
                "kernel regression (variables scaled by sd)"
              } else {
                "kernel regression (whitened variables)"
              },
              probit = "probit")
  s <- switch(second$method,
              robinson = "Robinson-type partialling out (random forests)",
              pairwise = "pairwise differences (Ahn-Powell)",
              series = "series in estimated probability")
  c(first = f, second = s)
}

print_details <- function(details, digits) {
  if (!is.null(details$bandwidth_first)) {
    cat("  First-step bandwidth:", format(details$bandwidth_first,
                                          digits = digits), "\n")
  }
  if (!is.null(details$bandwidth_second)) {
    cat("  Pairwise bandwidth:", format(details$bandwidth_second,
                                        digits = digits), "\n")
  }
  if (!is.null(details$degree)) {
    cat("  Polynomial degree:", details$degree, "\n")
  }
}

#' @export
print.ssel <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  lab <- step_label(x$first, x$second)
  cat("Semiparametric sample-selection model\n")
  cat("  First step (selection probability):", lab[["first"]], "\n")
  cat("  Second step (selection correction):", lab[["second"]], "\n")
  print_details(x$details, digits)
  cat("  Observations:", x$nobs_full, "total,", x$nobs_selected,
      "selected\n\nCoefficients:\n")
  print(format(x$coefficients, digits = digits), quote = FALSE)
  invisible(x)
}

#' Summarize a fitted sample-selection model
#'
#' @param object,x A fitted model from [ssel()] or [rrf()], or its summary.
#' @param digits Number of significant digits to print.
#' @param ... Not used.
#' @return `summary()` returns an object of class `summary.ssel` containing
#'   the coefficient table; `print()` returns its argument invisibly.
#' @export
summary.ssel <- function(object, ...) {
  est <- object$coefficients
  if (is.null(object$vcov)) {
    tab <- cbind(Estimate = est)
  } else {
    se <- sqrt(diag(object$vcov))
    z <- est / se
    tab <- cbind(Estimate = est, `Std. Error` = se, `z value` = z,
                 `Pr(>|z|)` = 2 * stats::pnorm(-abs(z)))
  }
  structure(list(call = object$call, table = tab, object = object),
            class = "summary.ssel")
}

#' @rdname summary.ssel
#' @export
print.summary.ssel <- function(x, digits = max(3L, getOption("digits") - 3L),
                               ...) {
  o <- x$object
  lab <- step_label(o$first, o$second)
  cat("Call:\n")
  print(x$call)
  cat("\nFirst step (selection probability):", lab[["first"]], "\n")
  cat("Second step (selection correction):", lab[["second"]], "\n")
  print_details(o$details, digits)
  cat("Observations:", o$nobs_full, "total,", o$nobs_selected, "selected\n")
  if (o$inference == "bootstrap") {
    cat("Standard errors: bootstrap,", o$B - o$n_failed, "replications")
    if (o$n_failed > 0) cat(" (", o$n_failed, " failed)", sep = "")
    cat("\n")
  } else if (o$inference == "analytic") {
    cat("Standard errors: analytic (", analytic_entry(o$first, o$second)$ref,
        ")\n", sep = "")
  } else {
    cat("Standard errors: not computed (inference = \"none\")\n")
  }
  cat("\nOutcome equation (", o$yname, "):\n", sep = "")
  if (ncol(x$table) == 4) {
    stats::printCoefmat(x$table, digits = digits, has.Pvalue = TRUE,
                        P.values = TRUE)
  } else {
    print(x$table, digits = digits)
  }
  cat("The intercept is not identified and is not reported.\n")
  invisible(x)
}

#' @export
vcov.ssel <- function(object, ...) {
  if (is.null(object$vcov)) {
    stop("No variance estimate: the model was fit with inference = \"none\".",
         call. = FALSE)
  }
  object$vcov
}

#' Confidence intervals for a sample-selection model
#'
#' @param object A fitted model from [ssel()], [rrf()] or [ahn_powell()]
#'   with standard errors. Percentile intervals need
#'   `inference = "bootstrap"`.
#' @param parm Coefficients to report, by name or position. Default all.
#' @param level Confidence level.
#' @param type `"normal"` (estimate plus or minus a normal quantile times the
#'   standard error) or `"percentile"` (quantiles of the bootstrap
#'   draws).
#' @param ... Not used.
#' @return A matrix with one row per coefficient and columns for the lower
#'   and upper limits.
#' @export
confint.ssel <- function(object, parm, level = 0.95,
                         type = c("normal", "percentile"), ...) {
  type <- match.arg(type)
  if (is.null(object$vcov)) {
    stop("Confidence intervals need standard errors; the model was fit ",
         "with inference = \"none\".", call. = FALSE)
  }
  if (type == "percentile" && is.null(object$boot)) {
    stop("Percentile intervals need inference = \"bootstrap\".",
         call. = FALSE)
  }
  est <- object$coefficients
  if (missing(parm)) parm <- names(est)
  if (is.numeric(parm)) parm <- names(est)[parm]
  a <- (1 - level) / 2
  pct <- paste(format(100 * c(a, 1 - a), trim = TRUE, scientific = FALSE,
                      digits = 3), "%")
  if (type == "normal") {
    se <- sqrt(diag(object$vcov))[parm]
    q <- stats::qnorm(1 - a)
    ci <- cbind(est[parm] - q * se, est[parm] + q * se)
  } else {
    draws <- object$boot[stats::complete.cases(object$boot), parm,
                         drop = FALSE]
    ci <- t(apply(draws, 2, stats::quantile, probs = c(a, 1 - a),
                  names = FALSE))
  }
  dimnames(ci) <- list(parm, pct)
  ci
}

#' @export
nobs.ssel <- function(object, ...) object$nobs_selected

#' Estimated probabilities of selection
#'
#' @param object A fitted model from [ssel()] or [rrf()].
#' @param ... Not used.
#' @return A named vector of estimated selection probabilities for every
#'   observation used in the first step. For forests these are out-of-bag
#'   predictions. Names are the row names of the data.
#' @export
fitted.ssel <- function(object, ...) object$fitted_selection
