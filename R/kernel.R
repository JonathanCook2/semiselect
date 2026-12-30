# Kernel first step and Ahn-Powell pairwise second step.

#' First-step options: kernel regression
#'
#' Estimates the probability of selection by Nadaraya-Watson kernel
#' regression of the selection indicator on the selection variables, as in
#' Ahn and Powell (1993). The selection variables are first standardized and
#' a Gaussian product kernel with a single bandwidth is applied. By default
#' they are linearly transformed to have an identity sample covariance matrix
#' (Ahn and Powell, 1993, Section 5); with `scaling = "sd"` each variable is
#' instead centered and divided by its standard deviation, which leaves the
#' correlations between them intact. When the selection variables are
#' strongly correlated, whitening stretches the directions in which they
#' rarely differ, and `scaling = "sd"` can estimate the probabilities more
#' accurately. Predictions are leave-one-out: an observation's own selection
#' status does not enter its own estimated probability, matching the
#' out-of-bag predictions of the forest first step.
#'
#' With `bandwidth = "cv"` the bandwidth minimizes the leave-one-out squared
#' prediction error over a grid of multiples (\eqn{2^{-3}} to \eqn{2^{2}}) of
#' Scott's rule \eqn{n^{-1/(q+4)}}, where \eqn{q} is the number of selection
#' variables. With `bandwidth = "scott"` Scott's rule is used directly, as in
#' Cook and Siddiqui (2020, Section 4.2).
#'
#' Kernel regression deteriorates as the number of continuous selection
#' variables grows; see Cook and Siddiqui (2020).
#'
#' @param bandwidth `"cv"`, `"scott"`, or a positive number giving the
#'   bandwidth on the scale of the standardized selection variables.
#' @param scaling `"whiten"` (identity sample covariance, the default) or
#'   `"sd"` (unit variances only).
#' @param reselect With `bandwidth = "cv"` and bootstrap inference: if
#'   `FALSE` (the default), the bandwidth chosen on the full sample is reused
#'   in every bootstrap replication, which is several times faster; if
#'   `TRUE`, it is chosen again by cross-validation in each replication, so
#'   the standard errors also reflect the variability of the bandwidth
#'   choice.
#'
#' @return An object of class `ssel_first` for the `first` argument of
#'   [ssel()].
#' @references
#' Ahn, H. and Powell, J. L. (1993). Semiparametric estimation of censored
#' selection models with a nonparametric selection mechanism. *Journal of
#' Econometrics*, 58(1--2), 3--29. \doi{10.1016/0304-4076(93)90111-H}
#'
#' Cook, J. A. and Siddiqui, S. (2020). Random forests and selected samples.
#' *Bulletin of Economic Research*, 72(3), 272--287. \doi{10.1111/boer.12222}
#' @seealso [forest_first()], [probit_first()], [ssel()]
#' @examples
#' kernel_first()
#' kernel_first(bandwidth = "scott", scaling = "sd")
#' @export
kernel_first <- function(bandwidth = "cv", scaling = c("whiten", "sd"),
                         reselect = FALSE) {
  scaling <- match.arg(scaling)
  if (!(isTRUE(reselect) || isFALSE(reselect))) {
    stop("`reselect` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!(identical(bandwidth, "cv") || identical(bandwidth, "scott") ||
        (is.numeric(bandwidth) && length(bandwidth) == 1 &&
         is.finite(bandwidth) && bandwidth > 0))) {
    stop("`bandwidth` must be \"cv\", \"scott\" or a positive number.",
         call. = FALSE)
  }
  structure(list(method = "kernel", bandwidth = bandwidth, scaling = scaling,
                 reselect = reselect),
            class = "ssel_first")
}

#' Second-step options: Ahn-Powell pairwise differences
#'
#' Removes the selection correction by the pairwise-difference estimator of
#' Powell (1987) and Ahn and Powell (1993). For pairs of selected
#' observations with similar estimated probabilities of selection, the
#' selection corrections nearly cancel. The slope coefficients solve the
#' weighted instrumental-variables problem
#' \deqn{\hat\beta = \Big[\sum_{i \ne j} \hat\omega_{ij}
#'   (z_i - z_j)(x_i - x_j)'\Big]^{-1}
#'   \sum_{i \ne j} \hat\omega_{ij} (z_i - z_j)(y_i - y_j),}
#' with weights \eqn{\hat\omega_{ij} = h^{-1} k((\hat P_i - \hat P_j)/h)}
#' from a Gaussian kernel \eqn{k}. The computation is proportional to the
#' square of the number of selected observations.
#'
#' @param bandwidth `"ap"` for one tenth of the sample standard deviation of
#'   the estimated probabilities, the choice of Ahn and Powell (1993,
#'   Section 5), or a positive number.
#' @param instruments `NULL` to use the regressors themselves as instruments,
#'   or a one-sided formula, e.g. `~ age + educ + kids`. The instruments are
#'   then the fitted values from a least-squares regression of each
#'   regressor on these variables and an intercept within the selected
#'   sample (Ahn and Powell, 1993, eq. 4.5). They should be functions of the
#'   selection variables.
#'
#' @return An object of class `ssel_second` for the `second` argument of
#'   [ssel()].
#' @references
#' Ahn, H. and Powell, J. L. (1993). Semiparametric estimation of censored
#' selection models with a nonparametric selection mechanism. *Journal of
#' Econometrics*, 58(1--2), 3--29. \doi{10.1016/0304-4076(93)90111-H}
#'
#' Powell, J. L. (1987). Semiparametric estimation of bivariate latent
#' variable models. Working Paper 8704, Social Systems Research Institute,
#' University of Wisconsin-Madison.
#' @seealso [robinson_second()], [series_second()], [ahn_powell()], [ssel()]
#' @examples
#' pairwise_second()
#' pairwise_second(bandwidth = 0.02, instruments = ~ z1 + z2)
#' @export
pairwise_second <- function(bandwidth = "ap", instruments = NULL) {
  if (!(identical(bandwidth, "ap") ||
        (is.numeric(bandwidth) && length(bandwidth) == 1 &&
         is.finite(bandwidth) && bandwidth > 0))) {
    stop("`bandwidth` must be \"ap\" or a positive number.", call. = FALSE)
  }
  if (!is.null(instruments) &&
      !(inherits(instruments, "formula") && length(instruments) == 2)) {
    stop("`instruments` must be NULL or a one-sided formula, e.g. ~ z1 + z2.",
         call. = FALSE)
  }
  structure(list(method = "pairwise", bandwidth = bandwidth,
                 instruments = instruments),
            class = "ssel_second")
}

# ---------------------------------------------------------------------------
# Internal: kernel regression
# ---------------------------------------------------------------------------

# Rows per block so that a block of an n-column matrix holds about 2e6 cells.
block_rows <- function(n) max(1L, as.integer(floor(2e6 / n)))

# Centre Z and transform it to have identity sample covariance
# (scaling = "whiten") or unit variances (scaling = "sd").
whiten <- function(Z, scaling = "whiten") {
  Zc <- sweep(Z, 2, colMeans(Z))
  if (identical(scaling, "sd")) {
    sds <- sqrt(colSums(Zc^2) / (nrow(Z) - 1))
    if (any(!is.finite(sds) | sds <= 0)) {
      stop("A selection variable is constant, so it cannot be standardized ",
           "for kernel regression.", call. = FALSE)
    }
    return(sweep(Zc, 2, sds, "/"))
  }
  S <- crossprod(Zc) / (nrow(Z) - 1)
  R <- tryCatch(chol(S), error = function(e) NULL)
  if (is.null(R)) {
    stop("The selection variables are collinear or constant, so they ",
         "cannot be standardized for kernel regression.", call. = FALSE)
  }
  Zc %*% backsolve(R, diag(ncol(Z)))
}

# Gaussian kernel weights between block rows `rows` of W and all rows of W,
# excluding each row itself and, under the bootstrap, its copies. Each row
# is shifted by its smallest distance, which leaves ratios unchanged and
# avoids underflow.
kernel_dist <- function(W, nW2, rows, clusters) {
  D2 <- outer(nW2[rows], nW2, "+") - 2 * tcrossprod(W[rows, , drop = FALSE], W)
  D2[D2 < 0] <- 0
  if (is.null(clusters)) {
    D2[cbind(seq_along(rows), rows)] <- Inf
  } else {
    D2[outer(clusters[rows], clusters, "==")] <- Inf
  }
  m <- D2[cbind(seq_along(rows), max.col(-D2, ties.method = "first"))]
  if (any(!is.finite(m))) {
    stop("An observation has no other observation to average over.",
         call. = FALSE)
  }
  (D2 - m) / 2
}

kernel_block <- function(W, nW2, rows, h, clusters) {
  exp(-kernel_dist(W, nW2, rows, clusters) / h^2)
}

# Leave-one-out Nadaraya-Watson predictions of s for each bandwidth in hs.
# When successive bandwidths (sorted from largest) differ by a factor of
# sqrt(2), as on the cross-validation grid, each kernel matrix is the
# elementwise square of the previous one, which avoids recomputing exp().
nw_loo <- function(W, s, hs, clusters) {
  n <- nrow(W)
  nW2 <- rowSums(W^2)
  out <- matrix(NA_real_, n, length(hs))
  ord <- order(hs, decreasing = TRUE)
  ratio <- if (length(hs) > 1) diff(log(hs[ord]^2)) else numeric(0)
  square <- abs(ratio + log(2)) < 1e-10
  S1 <- cbind(s, 1)
  bs <- block_rows(n)
  for (start in seq(1L, n, by = bs)) {
    rows <- start:min(n, start + bs - 1L)
    D <- kernel_dist(W, nW2, rows, clusters)
    K <- NULL
    for (j in seq_along(ord)) {
      K <- if (j > 1 && square[j - 1]) K * K else exp(-D / hs[ord[j]]^2)
      num <- K %*% S1
      out[rows, ord[j]] <- num[, 1] / num[, 2]
    }
  }
  out
}

kernel_first_fit <- function(spec, Z, s, clusters) {
  W <- whiten(Z, spec$scaling)
  n <- nrow(W)
  h0 <- n^(-1 / (ncol(W) + 4))
  hs <- if (is.numeric(spec$bandwidth)) {
    spec$bandwidth
  } else if (identical(spec$bandwidth, "scott")) {
    h0
  } else {
    h0 * 2^seq(-3, 2, by = 0.5)
  }
  pred <- nw_loo(W, s, hs, clusters)
  k <- 1L
  if (identical(spec$bandwidth, "cv")) {
    err <- colMeans((s - pred)^2)
    k <- which.min(err)
    if (k %in% c(1L, length(hs)) && is.null(clusters)) {
      warning("The cross-validated bandwidth is at the edge of the search ",
              "grid; consider setting it directly.", call. = FALSE)
    }
  }
  if (anyNA(pred[, k])) {
    stop("Kernel regression failed for some observations; try a larger ",
         "bandwidth.", call. = FALSE)
  }
  list(P = pred[, k],
       info = list(W = W, h = hs[k], clusters = clusters),
       details = list(bandwidth_first = hs[k]))
}

# t(L) %*% A, where L holds the row-normalized leave-one-out kernel weights
# of the first step, computed block by block.
kernel_crossprod <- function(W, h, clusters, A) {
  n <- nrow(W)
  nW2 <- rowSums(W^2)
  out <- matrix(0, n, ncol(A))
  bs <- block_rows(n)
  for (start in seq(1L, n, by = bs)) {
    rows <- start:min(n, start + bs - 1L)
    K <- kernel_block(W, nW2, rows, h, clusters)
    L <- K / rowSums(K)
    out <- out + crossprod(L, A[rows, , drop = FALSE])
  }
  out
}

# ---------------------------------------------------------------------------
# Internal: pairwise-difference second step
# ---------------------------------------------------------------------------

# For block rows `rows`, sum over j of w_ij (v_i - v_j)(z_i - z_j), one row
# per i. With v a matrix (columns of x or y) this also builds the moments.
pair_moment <- function(Wt, rows, v, Z) {
  rs <- rowSums(Wt)
  vb <- v[rows]
  Zb <- Z[rows, , drop = FALSE]
  (rs * vb) * Zb - vb * (Wt %*% Z) - Zb * drop(Wt %*% v) + Wt %*% (v * Z)
}

pair_weights <- function(P, rows, h, derivative = FALSE) {
  dP <- outer(P[rows], P, "-") / h
  phi <- stats::dnorm(dP)
  Wt <- phi / h
  Wt[cbind(seq_along(rows), rows)] <- 0
  if (!derivative) return(list(W = Wt))
  list(W = Wt, G = -dP * phi / h^2)
}

pairwise_fit <- function(spec, P, X, y, P_all, IV) {
  h <- if (identical(spec$bandwidth, "ap")) 0.1 * stats::sd(P_all) else
    spec$bandwidth
  if (!is.finite(h) || h <= 0) {
    stop("The estimated probabilities of selection do not vary, so the ",
         "pairwise bandwidth cannot be set.", call. = FALSE)
  }
  p <- ncol(X)
  if (is.null(IV)) {
    Zi <- X
  } else {
    qiv <- qr(IV)
    if (qiv$rank < p + 1) {
      stop("The instruments must include at least as many variables as ",
           "there are regressors.", call. = FALSE)
    }
    Zi <- qr.fitted(qiv, X)
    colnames(Zi) <- colnames(X)
  }
  n <- length(P)
  S <- matrix(0, p, p)
  Sy <- numeric(p)
  bs <- block_rows(n)
  for (start in seq(1L, n, by = bs)) {
    rows <- start:min(n, start + bs - 1L)
    Wt <- pair_weights(P, rows, h)$W
    rs <- rowSums(Wt)
    Zb <- Zi[rows, , drop = FALSE]
    S <- S + crossprod(Zb, rs * X[rows, , drop = FALSE]) -
      crossprod(Zb, Wt %*% X)
    Sy <- Sy + drop(crossprod(Zb, rs * y[rows]) - crossprod(Zb, Wt %*% y))
  }
  qs <- qr(S)
  if (qs$rank < p) {
    stop("The pairwise moment matrix is singular; the regressors may not ",
         "vary among observations with similar selection probabilities.",
         call. = FALSE)
  }
  list(coef = qr.coef(qs, Sy),
       details = list(bandwidth_second = h),
       info = list(S = S, P = P, X = X, y = y, Z = Zi, h = h))
}

# Analytic variance of the Ahn-Powell estimator (Ahn and Powell 1993,
# Corollary 3.1 and eqs. 4.1-4.4), written with unnormalized sums:
#   V = S^{-1} (sum_i Q_i Q_i') S^{-1}',
#   S   = sum_{i,j} w_ij (z_i - z_j)(x_i - x_j)' / 2,
#   Q_i = psi_i + zeta_i e_i,
#   psi_i  = sum_j w_ij (v_i - v_j)(z_i - z_j),          v = y - x'b
#   zeta_i = sum_j L_ji a_j,  a_j = sum_l dw_jl/dP_j (v_j - v_l)(z_j - z_l),
#   e_i = s_i - P_i, L = first-step kernel weights.
# The normalizing constants of the U-statistics cancel.
ap_vcov <- function(first_info, second_info, s, P_full, selpos, beta) {
  si <- second_info
  P <- si$P
  Z <- si$Z
  v <- drop(si$y - si$X %*% beta)
  n <- length(P)
  p <- ncol(Z)
  Psi <- matrix(0, n, p)
  A <- matrix(0, n, p)
  bs <- block_rows(n)
  for (start in seq(1L, n, by = bs)) {
    rows <- start:min(n, start + bs - 1L)
    wg <- pair_weights(P, rows, si$h, derivative = TRUE)
    Psi[rows, ] <- pair_moment(wg$W, rows, v, Z)
    A[rows, ] <- pair_moment(wg$G, rows, v, Z)
  }
  N <- length(P_full)
  A_full <- matrix(0, N, p)
  A_full[selpos, ] <- A
  zeta <- kernel_crossprod(first_info$W, first_info$h, first_info$clusters,
                           A_full)
  Q <- zeta * (s - P_full)
  Q[selpos, ] <- Q[selpos, ] + Psi
  Sinv <- solve(si$S)
  V <- Sinv %*% crossprod(Q) %*% t(Sinv)
  dimnames(V) <- list(colnames(si$X), colnames(si$X))
  V
}
