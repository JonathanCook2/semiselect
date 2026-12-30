# Analytic variances for combinations with a probit first step.
#
# Both account for estimation of the probit coefficients alpha through
# P_i = Phi(w_i' alpha), w_i = (1, z_i'). With unnormalized sums, the probit
# estimator is asymptotically linear, alpha-hat - alpha = sum_i psi_alpha_i,
#   psi_alpha_i = V_alpha w_i (s_i - Phi_i) phi_i / (Phi_i (1 - Phi_i)),
#   V_alpha = [sum_i phi_i^2 / (Phi_i (1 - Phi_i)) w_i w_i']^{-1},
# where V_alpha is the usual (expected-information) probit variance.

probit_parts <- function(first_info, s) {
  W <- first_info$W
  idx <- first_info$index
  Phi <- stats::pnorm(idx)
  phi <- stats::dnorm(idx)
  q <- Phi * (1 - Phi)
  Valpha <- solve(crossprod(W * sqrt(phi^2 / q)))
  infl <- (W * ((s - Phi) * phi / q)) %*% Valpha
  list(W = W, phi = phi, Valpha = Valpha, infl = infl)
}

# Probit first step + pairwise second step: plug-in estimate of the
# asymptotic variance in Powell (1987, Theorem 5.1 and Corollary 5.1), built
# in the same way as the Ahn and Powell (1993) estimator in ap_vcov():
#   V = S^{-1} (sum_i Q_i Q_i') S^{-1}',
#   Q_i = psi_i + Omega psi_alpha_i,
#   Omega = sum_{j selected} a_j phi_j w_j',
# with psi_i and a_j as in ap_vcov() (a_j is the derivative of the pairwise
# moment with respect to P_j). Powell gives the asymptotic variance but no
# estimator of it.
powell_vcov <- function(first_info, second_info, s, P_full, selpos, beta) {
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
  pp <- probit_parts(first_info, s)
  Omega <- crossprod(A, pp$phi[selpos] * pp$W[selpos, , drop = FALSE])
  Q <- pp$infl %*% t(Omega)
  Q[selpos, ] <- Q[selpos, ] + Psi
  Sinv <- solve(si$S)
  V <- Sinv %*% crossprod(Q) %*% t(Sinv)
  dimnames(V) <- list(colnames(si$X), colnames(si$X))
  V
}

# Probit first step + series second step: the variance estimator of Newey
# (2009, eqs. 3.6-3.7), written with unnormalized sums:
#   V = A^{-1} [sum_i e_i^2 u_i u_i' + G V_alpha G'] A^{-1},
#   u_i = residual from regressing x_i on the series terms (selected sample),
#   A = sum_i u_i u_i', e_i = second-step residual,
#   G = sum_i u_i h'(P_i) phi_i w_i',
# where h(P) is the fitted selection correction and h' its derivative.
newey_vcov <- function(first_info, second_info, s, P_full, selpos, beta) {
  si <- second_info
  P <- si$P
  X <- si$X
  B <- cbind(1, stats::poly(P, degree = si$degree))
  qb <- qr(B)
  U <- qr.resid(qb, X)
  e <- drop(qr.resid(qb, si$y - X %*% beta))
  # fitted correction h(P) = series part of the fit; its derivative in P
  gam <- qr.coef(qb, si$y - X %*% beta)
  basis <- stats::poly(P, degree = si$degree)
  eps <- 1e-6 * max(1, diff(range(P)))
  dB <- (stats::predict(basis, P + eps) - stats::predict(basis, P - eps)) /
    (2 * eps)
  dh <- drop(dB %*% gam[-1])
  pp <- probit_parts(first_info, s)
  G <- crossprod(U, dh * pp$phi[selpos] * pp$W[selpos, , drop = FALSE])
  Ainv <- solve(crossprod(U))
  mid <- crossprod(U * e) + G %*% pp$Valpha %*% t(G)
  V <- Ainv %*% mid %*% Ainv
  dimnames(V) <- list(colnames(X), colnames(X))
  V
}
