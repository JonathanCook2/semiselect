#' Semiparametric estimation of a sample-selection model
#'
#' Estimates the slope coefficients of a linear outcome equation that is
#' observed only for a selected sample,
#' \deqn{y_i^* = x_i'\beta + \varepsilon_i, \qquad y_i = y_i^*
#'   \textrm{ observed only if } s_i = 1,}
#' without assuming joint normality of the errors. The selection correction
#' \eqn{E(\varepsilon_i \mid z_i, s_i = 1)} is assumed to depend on the
#' selection variables \eqn{z_i} only through the probability of selection
#' \eqn{P_i = \Pr(s_i = 1 \mid z_i)}.
#'
#' Estimation has two steps:
#'
#' 1. `first`: estimate \eqn{P_i} by random forest ([forest_first()]),
#'    kernel regression ([kernel_first()]) or probit ([probit_first()]).
#' 2. `second`: remove the selection correction, by Robinson-type
#'    partialling out ([robinson_second()]), by pairwise differences
#'    ([pairwise_second()]), or by a series approximation in \eqn{\hat P_i}
#'    ([series_second()]).
#'
#' The combination `first = "forest"`, `second = "robinson"` is the estimator
#' of Cook and Siddiqui (2020), available as [rrf()]; `first = "kernel"`,
#' `second = "pairwise"` is the estimator of Ahn and Powell (1993), available
#' as [ahn_powell()]. Every combination can be estimated, but not every
#' combination has published asymptotic theory.
#'
#' @section Intercept: Only the slope coefficients are identified; the
#'   intercept of the outcome equation cannot be separated from the selection
#'   correction and is not reported.
#'
#' @section Inference: With `inference = "bootstrap"`, the whole sample
#'   (selected and unselected observations) is resampled with replacement and
#'   both steps are repeated in every replication, so the standard errors
#'   account for estimation of \eqn{P_i}. Copies of the same observation are
#'   treated as one unit by the forests and kernel regressions. A
#'   cross-validated kernel bandwidth is chosen once, on the full sample, and
#'   reused in every replication unless `kernel_first(reselect = TRUE)`.
#'
#'   With `inference = "analytic"`, standard errors come from a published
#'   asymptotic variance that accounts for estimation of the first step.
#'   This is available for three combinations; requesting it for any other
#'   is an error.
#'   * `first = "kernel"`, `second = "pairwise"`: the estimator of Ahn and
#'     Powell (1993, Corollary 3.1 and eqs. 4.1--4.4). Ahn and Powell do not
#'     prove that it is consistent, and their theory assumes higher-order
#'     kernels and trimming, which are not used here (nor in their own
#'     application). In simulations it tends to be conservative in moderate
#'     samples: the term for first-step estimation involves the derivative of
#'     the pairwise kernel, which is noisy when the pairwise bandwidth is
#'     small.
#'   * `first = "probit"`, `second = "pairwise"`: Powell (1987, Theorem 5.1
#'     and Corollary 5.1) derives the asymptotic variance but gives no
#'     estimator of it. The package uses the plug-in estimator built in the
#'     same way as Ahn and Powell's, with the probit influence function in
#'     place of the kernel first step. The same caveats apply.
#'   * `first = "probit"`, `second = "series"`: the estimator of Newey (2009,
#'     eqs. 3.6--3.7), shown there to be consistent. It is a
#'     heteroskedasticity-robust variance for the second-step regression plus
#'     a term for estimation of the probit coefficients. The polynomial
#'     degree is treated as fixed, even when it is chosen by
#'     cross-validation.
#'
#'   With `inference = "none"`, only point estimates are returned.
#'
#' @param selection A two-sided formula for the selection equation, with the
#'   0/1 (or logical) selection indicator on the left, e.g.
#'   `works ~ age + educ + kids`.
#' @param outcome A two-sided formula for the outcome equation, e.g.
#'   `lwage ~ educ + exper`. The outcome may be `NA` for unselected
#'   observations.
#' @param data An optional data frame containing the variables in the
#'   formulas. Variables not found in `data`, or all variables if `data` is
#'   omitted, are taken from the environment in which the formulas were
#'   created, as in [lm()]. They must all have the same length.
#' @param first First step: `"forest"`, `"kernel"`, `"probit"`, or the
#'   result of [forest_first()], [kernel_first()] or [probit_first()].
#' @param second Second step: `"robinson"`, `"pairwise"`, `"series"`, or the
#'   result of [robinson_second()], [pairwise_second()] or [series_second()].
#' @param inference `"bootstrap"` (default), `"analytic"`, or `"none"`.
#' @param B Number of bootstrap replications.
#' @param seed Optional integer passed to [set.seed()] before estimation,
#'   for reproducible results.
#' @param cores Number of bootstrap replications run in parallel, each in
#'   its own R process (via \pkg{parallel}). Every replication has its own
#'   random-number seed, drawn in advance, so results do not depend on
#'   `cores`. Running replications in parallel is typically about twice as
#'   fast as relying on the forests' own multithreading alone.
#' @param num.threads Number of threads used by each forest. The default,
#'   `NULL`, lets \pkg{grf} use all available cores, divided among the
#'   parallel bootstrap processes when `cores > 1`.
#' @param verbose If `TRUE`, report bootstrap progress.
#'
#' @return An object of class `ssel`, with methods for [print()],
#'   [summary()], [coef()], [vcov()], [confint()], [nobs()] and [fitted()].
#'   Its components include `coefficients`, `vcov` (`NULL` when
#'   `inference = "none"`), `boot` (the bootstrap draws), `n_failed` (failed
#'   replications), `fitted_selection` (\eqn{\hat P_i} for the full sample),
#'   `nobs_full`, `nobs_selected`, the step specifications `first` and
#'   `second`, and `details` (for example the chosen polynomial degree).
#'
#' @references
#' Ahn, H. and Powell, J. L. (1993). Semiparametric estimation of censored
#' selection models with a nonparametric selection mechanism. *Journal of
#' Econometrics*, 58(1--2), 3--29. \doi{10.1016/0304-4076(93)90111-H}
#'
#' Cook, J. A. and Siddiqui, S. (2020). Random forests and selected samples.
#' *Bulletin of Economic Research*, 72(3), 272--287. \doi{10.1111/boer.12222}
#'
#' Das, M., Newey, W. K. and Vella, F. (2003). Nonparametric estimation of
#' sample selection models. *The Review of Economic Studies*, 70(1), 33--58.
#' \doi{10.1111/1467-937X.00236}
#'
#' Newey, W. K. (2009). Two-step series estimation of sample selection
#' models. *The Econometrics Journal*, 12(s1), S217--S229.
#' \doi{10.1111/j.1368-423X.2008.00263.x}
#'
#' Powell, J. L. (1987). Semiparametric estimation of bivariate latent
#' variable models. Working Paper 8704, Social Systems Research Institute,
#' University of Wisconsin-Madison.
#'
#' Robinson, P. M. (1988). Root-N-consistent semiparametric regression.
#' *Econometrica*, 56(4), 931--954. \doi{10.2307/1912705}
#'
#' @seealso [rrf()], [ahn_powell()], [sim_selection()]
#' @examples
#' d <- sim_selection(n = 300, h = "quadratic", seed = 1)
#'
#' # Cook and Siddiqui (2020): random forest + Robinson (small forests here
#' # to keep the example fast)
#' fit <- ssel(s ~ x + z, y ~ x, data = d,
#'             first = forest_first(num.trees = 200),
#'             second = robinson_second(num.trees = 200),
#'             inference = "none", seed = 1, num.threads = 2)
#' coef(fit)
#'
#' # Newey (2009): probit + series
#' fit2 <- ssel(s ~ x + z, y ~ x, data = d, first = "probit",
#'              second = "series", B = 50, seed = 1)
#' summary(fit2)
#' @export
ssel <- function(selection, outcome, data = NULL, first = "forest",
                 second = "robinson",
                 inference = c("bootstrap", "analytic", "none"), B = 500,
                 seed = NULL, cores = 1L, num.threads = NULL,
                 verbose = FALSE) {
  cl <- match.call()
  first <- resolve_first(first)
  second <- resolve_second(second)
  inference <- match.arg(inference)
  if (inference == "bootstrap" &&
      !(is.numeric(B) && length(B) == 1 && B >= 2 && B == round(B))) {
    stop("`B` must be an integer of at least 2.", call. = FALSE)
  }
  if (inference == "analytic") check_analytic(first, second)
  if (!is.null(num.threads) &&
      !(is.numeric(num.threads) && length(num.threads) == 1 &&
        num.threads >= 1)) {
    stop("`num.threads` must be NULL or a positive integer.", call. = FALSE)
  }
  if (!(is.numeric(cores) && length(cores) == 1 && cores >= 1 &&
        cores == round(cores))) {
    stop("`cores` must be a positive integer.", call. = FALSE)
  }
  if (!is.null(seed)) set.seed(seed)

  dat <- prepare_data(selection, outcome, data,
                      instruments = second$instruments)

  est <- fit_once(dat, idx = NULL, first, second, num.threads)

  boot <- NULL
  n_failed <- 0L
  V <- NULL
  if (inference == "bootstrap") {
    boot <- run_bootstrap(dat, est, first, second, B, cores, num.threads,
                          verbose)
    colnames(boot) <- names(est$coef)
    ok <- stats::complete.cases(boot)
    n_failed <- sum(!ok)
    if (sum(ok) < 2) {
      stop("Fewer than two bootstrap replications succeeded.", call. = FALSE)
    }
    if (n_failed > 0) {
      warning(n_failed, " of ", B, " bootstrap replications failed and ",
              "were dropped.", call. = FALSE)
    }
    V <- stats::cov(boot[ok, , drop = FALSE])
  } else if (inference == "analytic") {
    V <- analytic_vcov(first, second, est, dat)
  }

  fitted_selection <- est$P
  names(fitted_selection) <- dat$rows_full

  structure(list(
    coefficients = est$coef,
    vcov = V,
    boot = boot,
    n_failed = n_failed,
    B = if (inference == "bootstrap") B else NULL,
    inference = inference,
    first = first,
    second = second,
    details = est$details,
    fitted_selection = fitted_selection,
    nobs_full = nrow(dat$Z),
    nobs_selected = nrow(dat$X),
    yname = dat$yname,
    sname = dat$sname,
    call = cl), class = "ssel")
}

#' Robinson-type estimation using random forests (RRF)
#'
#' Shortcut for the estimator of Cook and Siddiqui (2020): [ssel()] with a
#' random-forest first step and a Robinson-type second step whose
#' conditional expectations are also estimated by random forests. The forest
#' settings apply to every forest.
#'
#' @inheritParams ssel
#' @inheritParams forest_first
#' @param ... Further arguments passed to [ssel()], such as `inference`,
#'   `B`, `seed`, `cores`, `num.threads` or `verbose`.
#'
#' @return An object of class `ssel`; see [ssel()].
#' @references
#' Cook, J. A. and Siddiqui, S. (2020). Random forests and selected samples.
#' *Bulletin of Economic Research*, 72(3), 272--287. \doi{10.1111/boer.12222}
#' @examples
#' d <- sim_selection(n = 300, h = "interaction", seed = 2)
#' fit <- rrf(s ~ x + z, y ~ x, data = d, num.trees = 200,
#'            inference = "none", seed = 1, num.threads = 2)
#' coef(fit)
#' @export
rrf <- function(selection, outcome, data = NULL, num.trees = 1000,
                sample.fraction = 0.5, min.node.size = 1, mtry = 1,
                alpha = 0, ...) {
  fit <- ssel(selection, outcome, data,
              first = forest_first(num.trees = num.trees,
                                   sample.fraction = sample.fraction,
                                   min.node.size = min.node.size,
                                   mtry = mtry, alpha = alpha),
              second = robinson_second(num.trees = num.trees,
                                       sample.fraction = sample.fraction,
                                       min.node.size = min.node.size,
                                       alpha = alpha),
              ...)
  fit$call <- match.call()
  fit
}

#' Ahn-Powell estimator
#'
#' Shortcut for the estimator of Ahn and Powell (1993): [ssel()] with a
#' kernel-regression first step ([kernel_first()]) and a pairwise-difference
#' second step ([pairwise_second()]). Standard errors default to the
#' analytic estimator of Ahn and Powell (1993); see the Inference section of
#' [ssel()].
#'
#' @inheritParams ssel
#' @inheritParams pairwise_second
#' @param bandwidth.first Bandwidth of the first-step kernel regression; see
#'   [kernel_first()].
#' @param scaling.first Standardization of the selection variables in the
#'   first step, `"whiten"` or `"sd"`; see [kernel_first()].
#' @param bandwidth Bandwidth of the pairwise weights; see
#'   [pairwise_second()].
#' @param inference `"analytic"` (default), `"bootstrap"`, or `"none"`.
#' @param ... Further arguments passed to [ssel()], such as `B`, `seed` or
#'   `cores`.
#'
#' @return An object of class `ssel`; see [ssel()].
#' @references
#' Ahn, H. and Powell, J. L. (1993). Semiparametric estimation of censored
#' selection models with a nonparametric selection mechanism. *Journal of
#' Econometrics*, 58(1--2), 3--29. \doi{10.1016/0304-4076(93)90111-H}
#' @examples
#' d <- sim_selection(n = 300, h = "quadratic", seed = 3)
#' fit <- ahn_powell(s ~ x + z, y ~ x, data = d)
#' summary(fit)
#' @export
ahn_powell <- function(selection, outcome, data = NULL,
                       bandwidth.first = "cv",
                       scaling.first = c("whiten", "sd"),
                       bandwidth = "ap", instruments = NULL,
                       inference = c("analytic", "bootstrap", "none"), ...) {
  inference <- match.arg(inference)
  scaling.first <- match.arg(scaling.first)
  fit <- ssel(selection, outcome, data,
              first = kernel_first(bandwidth = bandwidth.first,
                                   scaling = scaling.first),
              second = pairwise_second(bandwidth = bandwidth,
                                       instruments = instruments),
              inference = inference, ...)
  fit$call <- match.call()
  fit
}

# ---------------------------------------------------------------------------
# Internal
# ---------------------------------------------------------------------------

# Combinations with a published analytic variance: first and second step,
# and the function computing it from (first info, second info, s, P_full,
# selpos, beta).
analytic_table <- list(
  list(first = "kernel", second = "pairwise", fun = "ap_vcov",
       ref = "Ahn and Powell (1993)"),
  list(first = "probit", second = "pairwise", fun = "powell_vcov",
       ref = "Powell (1987)"),
  list(first = "probit", second = "series", fun = "newey_vcov",
       ref = "Newey (2009)")
)

analytic_entry <- function(first, second) {
  for (e in analytic_table) {
    if (e$first == first$method && e$second == second$method) return(e)
  }
  NULL
}

analytic_vcov <- function(first, second, est, dat) {
  e <- analytic_entry(first, second)
  V <- do.call(e$fun, list(est$first_info, est$second_info, dat$s, est$P,
                           est$selpos, est$coef))
  if (any(!is.finite(V)) || any(diag(V) <= 0)) {
    stop("The analytic variance could not be computed (it is not finite ",
         "or not positive). Try inference = \"bootstrap\".", call. = FALSE)
  }
  V
}

check_analytic <- function(first, second) {
  if (is.null(analytic_entry(first, second))) {
    stop("inference = \"analytic\" is not available for first = \"",
         first$method, "\", second = \"", second$method,
         "\": no published variance estimator is implemented for this ",
         "combination. Use inference = \"bootstrap\".", call. = FALSE)
  }
  invisible(TRUE)
}

prepare_data <- function(selection, outcome, data, instruments = NULL) {
  if (!inherits(selection, "formula") || length(selection) != 3) {
    stop("`selection` must be a two-sided formula, e.g. s ~ z1 + z2.",
         call. = FALSE)
  }
  if (!inherits(outcome, "formula") || length(outcome) != 3) {
    stop("`outcome` must be a two-sided formula, e.g. y ~ x1 + x2.",
         call. = FALSE)
  }
  if (!is.null(data) && !is.data.frame(data)) {
    stop("`data` must be a data frame (or omitted, to use variables from ",
         "the calling environment).", call. = FALSE)
  }

  # Variables are taken from `data` or, if it is NULL or lacks them, from the
  # environment of the formula, as in lm().
  frame <- function(f, what) {
    tryCatch(
      stats::model.frame(f, data, na.action = stats::na.pass),
      error = function(e) {
        miss <- all.vars(f)
        miss <- miss[!vapply(miss, function(v) {
          (!is.null(data) && v %in% names(data)) ||
            exists(v, envir = environment(f))
        }, logical(1))]
        if (length(miss) > 0) {
          stop("Variable(s) in the ", what, " not found: ",
               paste(miss, collapse = ", "),
               if (is.null(data)) ". Supply `data` or create them first."
               else " (neither in `data` nor in the calling environment).",
               call. = FALSE)
        }
        if (grepl("lengths differ", conditionMessage(e))) {
          stop("The variables in the ", what, " must all have the same ",
               "length: ", conditionMessage(e), call. = FALSE)
        }
        stop("Could not evaluate the ", what, ": ", conditionMessage(e),
             call. = FALSE)
      })
  }
  design <- function(f, what) {
    mf <- frame(f, what)
    resp <- stats::model.response(mf)
    mm <- stats::model.matrix(attr(mf, "terms"), mf)
    mm <- mm[, colnames(mm) != "(Intercept)", drop = FALSE]
    list(resp = resp, mm = mm)
  }
  sd <- design(selection, "selection equation")
  od <- design(outcome, "outcome equation")
  n <- if (is.null(data)) nrow(sd$mm) else nrow(data)
  if (nrow(sd$mm) != n || nrow(od$mm) != n) {
    stop("The variables in the selection and outcome equations must all ",
         "have the same length (", nrow(sd$mm), " and ", nrow(od$mm),
         " rows found).", call. = FALSE)
  }
  if (ncol(sd$mm) == 0) {
    stop("The selection equation needs at least one variable.",
         call. = FALSE)
  }
  if (ncol(od$mm) == 0) {
    stop("The outcome equation needs at least one regressor.", call. = FALSE)
  }

  s <- sd$resp
  if (is.logical(s)) s <- as.numeric(s)
  if (!is.numeric(s) || !all(s[!is.na(s)] %in% c(0, 1))) {
    stop("The selection indicator must be 0/1 or logical.", call. = FALSE)
  }
  y <- od$resp
  if (!is.numeric(y)) stop("The outcome must be numeric.", call. = FALSE)

  IV <- NULL
  if (!is.null(instruments)) {
    mfi <- frame(instruments, "instruments")
    IV <- stats::model.matrix(attr(mfi, "terms"), mfi)
    if (nrow(IV) != n) {
      stop("The instruments must have the same length as the other ",
           "variables (", n, " rows).", call. = FALSE)
    }
  }

  full <- !is.na(s) & stats::complete.cases(sd$mm)
  sel <- full & s == 1 & !is.na(y) & stats::complete.cases(od$mm)
  if (!is.null(IV)) sel <- sel & stats::complete.cases(IV)
  sel[is.na(sel)] <- FALSE

  Z <- sd$mm[full, , drop = FALSE]
  s_full <- s[full]
  if (length(unique(s_full)) < 2) {
    stop("The selection indicator does not vary.", call. = FALSE)
  }
  X <- od$mm[sel, , drop = FALSE]
  if (nrow(X) <= ncol(X) + 1) {
    stop("Too few selected observations with a nonmissing outcome.",
         call. = FALSE)
  }
  # outrow[i]: row of X/y for full-sample row i, NA if not in outcome sample
  outrow <- rep(NA_integer_, sum(full))
  outrow[sel[full]] <- seq_len(sum(sel))

  rn <- if (is.null(data)) NULL else rownames(data)
  if (is.null(rn)) rn <- as.character(seq_len(n))
  list(Z = Z, s = s_full, X = X, y = y[sel], outrow = outrow,
       IV = if (is.null(IV)) NULL else IV[sel, , drop = FALSE],
       rows_full = rn[full],
       yname = deparse(outcome[[2]]), sname = deparse(selection[[2]]))
}

# One estimate. idx = NULL uses the data as is; otherwise idx is a vector of
# full-sample rows (a bootstrap resample), and rows drawn more than once are
# grouped as clusters in the forests.
fit_once <- function(dat, idx, first, second, num.threads) {
  if (is.null(idx)) {
    Z <- dat$Z
    s <- dat$s
    orow <- dat$outrow
    clusters <- NULL
  } else {
    Z <- dat$Z[idx, , drop = FALSE]
    s <- dat$s[idx]
    orow <- dat$outrow[idx]
    clusters <- idx
  }
  fs <- first_step(first, Z, s, clusters, num.threads)
  P <- fs$P
  selpos <- which(!is.na(orow))
  X <- dat$X[orow[selpos], , drop = FALSE]
  y <- dat$y[orow[selpos]]
  IV <- if (is.null(dat$IV)) NULL else dat$IV[orow[selpos], , drop = FALSE]
  cl_sel <- if (is.null(clusters)) NULL else clusters[selpos]
  out <- second_step(second, P[selpos], X, y, cl_sel, num.threads,
                     P_all = P, IV = IV)
  names(out$coef) <- colnames(dat$X)
  list(coef = out$coef, P = P, selpos = selpos,
       details = c(fs$details, out$details),
       first_info = fs$info, second_info = out$info)
}

# ---------------------------------------------------------------------------
# Internal: bootstrap
# ---------------------------------------------------------------------------

# First-step specification used inside bootstrap replications: a
# cross-validated kernel bandwidth is fixed at its full-sample value unless
# the user asked to re-select it.
boot_first <- function(first, details) {
  if (identical(first$method, "kernel") && identical(first$bandwidth, "cv") &&
      !isTRUE(first$reselect)) {
    first$bandwidth <- details$bandwidth_first
  }
  first
}

# One bootstrap replication; returns the coefficients or NAs on failure.
boot_rep <- function(b, dat, idxs, seeds, first, second, num.threads, k) {
  set.seed(seeds[b])
  res <- tryCatch(fit_once(dat, idxs[[b]], first, second, num.threads),
                  error = function(e) NULL)
  if (is.null(res)) rep(NA_real_, k) else res$coef
}

# Runs the B replications, sequentially or in parallel. Resamples and
# per-replication seeds are drawn in advance from the current stream, so the
# results do not depend on `cores`; the caller's random-number state is
# left as it would be after drawing them.
run_bootstrap <- function(dat, est, first, second, B, cores, num.threads,
                          verbose) {
  n <- nrow(dat$Z)
  k <- length(est$coef)
  idxs <- lapply(seq_len(B), function(b) sample.int(n, n, replace = TRUE))
  seeds <- sample.int(.Machine$integer.max, B)
  rng <- get(".Random.seed", envir = globalenv())
  on.exit(assign(".Random.seed", rng, envir = globalenv()), add = TRUE)
  first_b <- boot_first(first, est$details)
  cores <- min(as.integer(cores), B)

  if (cores == 1L) {
    out <- matrix(NA_real_, B, k)
    for (b in seq_len(B)) {
      out[b, ] <- boot_rep(b, dat, idxs, seeds, first_b, second,
                           num.threads, k)
      if (verbose && (b %% 50 == 0 || b == B)) {
        message("Bootstrap replication ", b, " of ", B)
      }
    }
    return(out)
  }

  if (is.null(num.threads)) {
    num.threads <- max(1L, parallel::detectCores() %/% cores)
  }
  if (verbose) {
    message("Running ", B, " bootstrap replications on ", cores, " cores")
  }
  run <- function(b) {
    boot_rep(b, dat, idxs, seeds, first_b, second, num.threads, k)
  }
  res <- if (.Platform$OS.type == "windows") {
    cl <- parallel::makeCluster(cores)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterCall(cl, function(p) invisible(.libPaths(p)),
                          .libPaths())
    ok <- tryCatch({
      parallel::clusterCall(cl, loadNamespace, "semiselect")
      TRUE
    }, error = function(e) FALSE)
    if (!ok) {
      stop("The parallel worker processes could not load semiselect; ",
           "install the package, or use cores = 1.", call. = FALSE)
    }
    parallel::parLapply(cl, seq_len(B), boot_rep, dat = dat, idxs = idxs,
                        seeds = seeds, first = first_b, second = second,
                        num.threads = num.threads, k = k)
  } else {
    parallel::mclapply(seq_len(B), run, mc.cores = cores)
  }
  bad <- vapply(res, function(r) !is.numeric(r) || length(r) != k,
                logical(1))
  res[bad] <- list(rep(NA_real_, k))
  do.call(rbind, res)
}
