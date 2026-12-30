test_that("kernel first step gives leave-one-out probabilities", {
  d <- sim_selection(n = 400, h = "quadratic", seed = 21)
  fit <- ssel(s ~ x + z, y ~ x, data = d, first = "kernel",
              second = series_second(degree = 2), inference = "none")
  P <- fitted(fit)
  expect_length(P, 400)
  expect_true(all(P >= 0 & P <= 1))
  expect_true(fit$details$bandwidth_first > 0)
  # the probabilities should track the true selection probability
  hv <- 0.25 * d$x + 0.05 * d$x^2
  expect_gt(stats::cor(P, stats::pnorm(hv - mean(hv))), 0.8)
})

test_that("kernel bandwidth options are respected", {
  d <- sim_selection(n = 200, seed = 22)
  f1 <- ssel(s ~ x + z, y ~ x, data = d,
             first = kernel_first(bandwidth = 0.5), second = "pairwise",
             inference = "none")
  expect_equal(f1$details$bandwidth_first, 0.5)
  f2 <- ssel(s ~ x + z, y ~ x, data = d,
             first = kernel_first(bandwidth = "scott"), second = "pairwise",
             inference = "none")
  expect_equal(f2$details$bandwidth_first, 200^(-1 / 6))
  expect_error(kernel_first(bandwidth = -1), "positive number")
})

test_that("sd scaling matches a direct leave-one-out kernel regression", {
  d <- sim_selection(n = 150, h = "interaction", seed = 24)
  fit <- ssel(s ~ x + z, y ~ x, data = d,
              first = kernel_first(bandwidth = 0.4, scaling = "sd"),
              second = series_second(degree = 2), inference = "none")
  W <- scale(cbind(d$x, d$z))
  K <- exp(-as.matrix(dist(W))^2 / (2 * 0.4^2))
  diag(K) <- 0
  expect_equal(unname(fitted(fit)), unname(drop(K %*% d$s) / rowSums(K)),
               tolerance = 1e-10)
  expect_output(print(fit), "scaled by sd")
  # with one selection variable the two scalings coincide
  f1 <- ssel(s ~ x, y ~ x, data = d, first = kernel_first(0.4, "sd"),
             second = series_second(degree = 2), inference = "none")
  f2 <- ssel(s ~ x, y ~ x, data = d, first = kernel_first(0.4, "whiten"),
             second = series_second(degree = 2), inference = "none")
  expect_equal(fitted(f1), fitted(f2))
  expect_error(kernel_first(scaling = "pca"), "should be one of")
})

test_that("Ahn-Powell recovers the slope with analytic standard errors", {
  d <- sim_selection(n = 800, h = "quadratic", rho = 0.5, seed = 23)
  fit <- ahn_powell(s ~ x + z, y ~ x, data = d)
  expect_equal(fit$inference, "analytic")
  expect_lt(abs(coef(fit)[["x"]] - 1), 0.3)
  se <- sqrt(vcov(fit)[1, 1])
  expect_gt(se, 0.01)
  expect_lt(se, 1)
  expect_output(print(summary(fit)), "Ahn and Powell")
  expect_equal(dim(confint(fit)), c(1L, 2L))
  expect_error(confint(fit, type = "percentile"), "bootstrap")
})

test_that("analytic and bootstrap standard errors are of similar size", {
  d <- sim_selection(n = 400, h = "quadratic", seed = 24)
  fa <- ahn_powell(s ~ x + z, y ~ x, data = d,
                   bandwidth.first = "scott")
  fb <- ahn_powell(s ~ x + z, y ~ x, data = d, bandwidth.first = "scott",
                   inference = "bootstrap", B = 40, seed = 1)
  ratio <- sqrt(vcov(fa)[1, 1] / vcov(fb)[1, 1])
  expect_gt(ratio, 0.5)
  expect_lt(ratio, 2)
})

test_that("pairwise bandwidth and instruments work", {
  d <- sim_selection(n = 300, h = "interaction", seed = 25)
  f1 <- ssel(s ~ x + z, y ~ x, data = d, first = "probit",
             second = pairwise_second(bandwidth = 0.05), inference = "none")
  expect_equal(f1$details$bandwidth_second, 0.05)
  f2 <- ssel(s ~ x + z, y ~ x, data = d, first = "probit",
             second = "pairwise", inference = "none")
  expect_equal(f2$details$bandwidth_second, 0.1 * stats::sd(fitted(f2)))
  # instruments that span x reproduce the uninstrumented estimate
  f3 <- ssel(s ~ x + z, y ~ x, data = d, first = "probit",
             second = pairwise_second(instruments = ~ x + z),
             inference = "none")
  expect_equal(coef(f3), coef(f2))
  expect_error(pairwise_second(instruments = y ~ x), "one-sided")
  expect_error(ssel(s ~ x + z, y ~ x, data = d, first = "probit",
                    second = pairwise_second(instruments = ~ 1),
                    inference = "none"),
               "at least as many")
})

test_that("bootstrap works with the kernel and pairwise steps", {
  d <- sim_selection(n = 150, seed = 26)
  fit <- ssel(s ~ x + z, y ~ x, data = d, first = "kernel",
              second = "pairwise", B = 5, seed = 2)
  expect_equal(fit$n_failed, 0L)
  expect_true(all(is.finite(fit$boot)))
})

test_that("analytic inference is refused for combinations without theory", {
  d <- sim_selection(n = 100, seed = 27)
  expect_error(ssel(s ~ x + z, y ~ x, data = d, first = "forest",
                    second = "pairwise", inference = "analytic"),
               "not available")
  expect_error(ssel(s ~ x + z, y ~ x, data = d, first = "kernel",
                    second = "robinson", inference = "analytic"),
               "not available")
})

test_that("analytic variances with a probit first step", {
  d <- sim_selection(n = 600, h = "linear", rho = 0.5, seed = 31)
  fs <- ssel(s ~ x + z, y ~ x, data = d, first = "probit",
             second = series_second(degree = 3), inference = "analytic")
  fp <- ssel(s ~ x + z, y ~ x, data = d, first = "probit",
             second = "pairwise", inference = "analytic")
  for (f in list(fs, fp)) {
    se <- sqrt(vcov(f)[1, 1])
    expect_gt(se, 0.02)
    expect_lt(se, 1)
    expect_lt(abs(coef(f)[["x"]] - 1), 0.4)
  }
  expect_output(print(summary(fs)), "Newey (2009)", fixed = TRUE)
  expect_output(print(summary(fp)), "Powell (1987)", fixed = TRUE)
  # the stored variance equals a direct call to newey_vcov()
  ns <- asNamespace("semiselect")
  dat <- ns$prepare_data(s ~ x + z, y ~ x, d)
  est <- ns$fit_once(dat, NULL, probit_first(), series_second(degree = 3), 1)
  fi0 <- est$first_info
  V <- ns$newey_vcov(fi0, est$second_info, dat$s, est$P, est$selpos, est$coef)
  expect_equal(V, vcov(fs))
})
