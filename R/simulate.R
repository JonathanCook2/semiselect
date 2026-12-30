#' Simulate data from a sample-selection model
#'
#' Draws data from the design of the Monte Carlo study in Cook and Siddiqui
#' (2020, Section 4.1) with bivariate normal errors. The outcome equation is
#' \eqn{y^* = x + \varepsilon}, so the true slope is one, and the outcome is
#' observed only when \eqn{s = 1\{h(x, z) + u > 0\}}.
#'
#' The selection function is \eqn{h = \alpha + 0.25x + 0.25z} (`"linear"`),
#' \eqn{\alpha + 0.25x + 0.05zx} (`"interaction"`), or
#' \eqn{\alpha + 0.25x + 0.05x^2} (`"quadratic"`), with \eqn{x} and \eqn{z}
#' independent uniform on \eqn{[-5, 5]}. The constant \eqn{\alpha} centers
#' \eqn{h} at its sample mean so that about half the sample is selected.
#' \eqn{u} is standard normal, \eqn{\varepsilon} has variance `sigma2`, and
#' their correlation is `rho`.
#'
#' @param n Number of observations.
#' @param h Selection function: `"linear"`, `"interaction"` or `"quadratic"`.
#' @param rho Correlation between the selection and outcome errors.
#' @param sigma2 Variance of the outcome error.
#' @param seed Optional integer passed to [set.seed()].
#' @return A data frame with columns `y` (`NA` when not selected), `x`, `z`
#'   and `s`.
#' @references
#' Cook, J. A. and Siddiqui, S. (2020). Random forests and selected samples.
#' *Bulletin of Economic Research*, 72(3), 272--287. \doi{10.1111/boer.12222}
#' @examples
#' d <- sim_selection(n = 200, h = "quadratic", rho = 0.9, seed = 1)
#' mean(d$s)
#' @export
sim_selection <- function(n = 200, h = c("linear", "interaction", "quadratic"),
                          rho = 0.5, sigma2 = 10, seed = NULL) {
  h <- match.arg(h)
  if (!is.null(seed)) set.seed(seed)
  x <- stats::runif(n, -5, 5)
  z <- stats::runif(n, -5, 5)
  u <- stats::rnorm(n)
  e <- rho * u + sqrt(1 - rho^2) * stats::rnorm(n)
  eps <- sqrt(sigma2) * e
  hv <- switch(h,
               linear = 0.25 * x + 0.25 * z,
               interaction = 0.25 * x + 0.05 * z * x,
               quadratic = 0.25 * x + 0.05 * x^2)
  s <- as.integer(hv - mean(hv) + u > 0)
  y <- ifelse(s == 1, x + eps, NA_real_)
  data.frame(y = y, x = x, z = z, s = s)
}
