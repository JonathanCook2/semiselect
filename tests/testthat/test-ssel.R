# Small forests and two threads keep the tests fast and within CRAN limits.
ff <- forest_first(num.trees = 200)
rs <- robinson_second(num.trees = 200)

test_that("forest + Robinson recovers the slope", {
  d <- sim_selection(n = 1000, h = "quadratic", rho = 0.5, seed = 10)
  fit <- ssel(s ~ x + z, y ~ x, data = d, first = ff, second = rs,
              inference = "none", seed = 1, num.threads = 2)
  expect_s3_class(fit, "ssel")
  expect_named(coef(fit), "x")
  expect_lt(abs(coef(fit)[["x"]] - 1), 0.3)
})

test_that("probit + series recovers the slope with a linear index", {
  d <- sim_selection(n = 2000, h = "linear", rho = 0.5, seed = 11)
  fit <- ssel(s ~ x + z, y ~ x, data = d, first = "probit",
              second = series_second(degree = 3), inference = "none")
  expect_lt(abs(coef(fit)[["x"]] - 1), 0.2)
  expect_equal(fit$details$degree, 3)
})

test_that("cross-validation chooses a degree within range", {
  d <- sim_selection(n = 500, h = "linear", seed = 12)
  fit <- ssel(s ~ x + z, y ~ x, data = d, first = "probit",
              second = series_second(max.degree = 4), inference = "none")
  expect_true(fit$details$degree %in% 1:4)
})

test_that("results are reproducible with a seed", {
  d <- sim_selection(n = 300, h = "interaction", seed = 13)
  f1 <- rrf(s ~ x + z, y ~ x, data = d, num.trees = 100,
            inference = "none", seed = 5, num.threads = 2)
  f2 <- rrf(s ~ x + z, y ~ x, data = d, num.trees = 100,
            inference = "none", seed = 5, num.threads = 2)
  expect_identical(coef(f1), coef(f2))
})

test_that("bootstrap gives standard errors and intervals", {
  d <- sim_selection(n = 300, h = "linear", seed = 14)
  fit <- ssel(s ~ x + z, y ~ x, data = d, first = "probit",
              second = series_second(degree = 2), B = 20, seed = 3)
  expect_equal(dim(vcov(fit)), c(1L, 1L))
  expect_true(vcov(fit)[1, 1] > 0)
  expect_equal(dim(confint(fit)), c(1L, 2L))
  expect_equal(dim(confint(fit, type = "percentile")), c(1L, 2L))
  expect_output(print(summary(fit)), "bootstrap")
})

test_that("bootstrap works with forests (clustered copies)", {
  d <- sim_selection(n = 200, h = "quadratic", seed = 15)
  fit <- ssel(s ~ x + z, y ~ x, data = d,
              first = forest_first(num.trees = 50),
              second = robinson_second(num.trees = 50),
              B = 3, seed = 4, num.threads = 2)
  expect_equal(fit$n_failed, 0L)
  expect_true(all(is.finite(fit$boot)))
})

test_that("analytic inference is refused where unavailable", {
  # forest + series has no published variance
  d <- sim_selection(n = 200, seed = 16)
  expect_error(
    ssel(s ~ x + z, y ~ x, data = d, first = "forest", second = "series",
         inference = "analytic"),
    "not available for first = \"forest\", second = \"series\""
  )
})

test_that("missing outcomes and logical indicators are handled", {
  d <- sim_selection(n = 400, h = "linear", seed = 17)
  d$s <- as.logical(d$s)
  d$y[which(d$s)[1:5]] <- NA # selected but outcome missing
  fit <- ssel(s ~ x + z, y ~ x, data = d, first = "probit",
              second = series_second(degree = 2), inference = "none")
  expect_equal(nobs(fit), sum(d$s) - 5)
  expect_equal(fit$nobs_full, 400)
  expect_length(fitted(fit), 400)
  expect_true(all(fitted(fit) >= 0 & fitted(fit) <= 1))
})

test_that("bad inputs give informative errors", {
  d <- sim_selection(n = 100, seed = 18)
  d$s2 <- d$s * 2
  expect_error(ssel(s2 ~ x + z, y ~ x, data = d, inference = "none"),
               "0/1 or logical")
  expect_error(ssel(s ~ x + z, y ~ x, data = d, first = "lasso"),
               "Unknown first step")
  expect_error(forest_first(sample.fraction = 1), "strictly between")
  expect_error(series_second(degree = 0), "positive integer")
  d$s3 <- 1
  expect_error(ssel(s3 ~ x + z, y ~ x, data = d, inference = "none"),
               "does not vary")
})

test_that("variables can come from the environment instead of `data`", {
  d <- sim_selection(n = 300, h = "linear", seed = 19)
  s <- d$s; x <- d$x; z <- d$z; y <- d$y
  f1 <- ssel(s ~ x + z, y ~ x, first = "probit",
             second = series_second(degree = 2), inference = "none")
  f2 <- ssel(s ~ x + z, y ~ x, data = d, first = "probit",
             second = series_second(degree = 2), inference = "none")
  expect_equal(coef(f1), coef(f2))
  # also when the variables live inside a function
  g <- function(dd) {
    ss <- dd$s; xx <- dd$x; zz <- dd$z; yy <- dd$y
    ahn_powell(ss ~ xx + zz, yy ~ xx, inference = "none")
  }
  expect_equal(unname(coef(g(d))),
               unname(coef(ahn_powell(s ~ x + z, y ~ x, data = d,
                                      inference = "none"))))
  expect_error(ssel(s ~ x + not_there, y ~ x, inference = "none"),
               "not found: not_there")
  x_short <- x[-1]
  expect_error(ssel(s ~ x + z, y ~ x_short, inference = "none"),
               "same length")
  expect_error(ssel(s ~ x + z, y ~ x, data = as.matrix(d), inference = "none"),
               "must be a data frame")
})

test_that("bootstrap results do not depend on the number of cores", {
  # Worker processes load the installed package, so this runs under
  # R CMD check but not with devtools::load_all().
  skip_if(exists(".__DEVTOOLS__", envir = asNamespace("semiselect")))
  skip_on_cran()
  d <- sim_selection(n = 200, h = "quadratic", seed = 20)
  args <- list(s ~ x + z, y ~ x, data = d,
               first = forest_first(num.trees = 50),
               second = robinson_second(num.trees = 50),
               B = 6, seed = 5, num.threads = 1)
  f1 <- do.call(ssel, c(args, cores = 1))
  f2 <- do.call(ssel, c(args, cores = 2))
  expect_identical(f1$boot, f2$boot)
})

test_that("a cross-validated kernel bandwidth is reused in the bootstrap", {
  d <- sim_selection(n = 200, h = "linear", seed = 21)
  fit <- ssel(s ~ x + z, y ~ x, data = d, first = "kernel",
              second = "pairwise", B = 5, seed = 2)
  ns <- asNamespace("semiselect")
  b1 <- ns$boot_first(kernel_first(), fit$details)
  expect_equal(b1$bandwidth, fit$details$bandwidth_first)
  b2 <- ns$boot_first(kernel_first(reselect = TRUE), fit$details)
  expect_identical(b2$bandwidth, "cv")
  fit2 <- ssel(s ~ x + z, y ~ x, data = d,
               first = kernel_first(reselect = TRUE),
               second = "pairwise", B = 5, seed = 2)
  expect_identical(coef(fit), coef(fit2))
  expect_false(identical(fit$boot, fit2$boot))
  expect_error(kernel_first(reselect = NA), "TRUE or FALSE")
  expect_error(ssel(s ~ x + z, y ~ x, data = d, cores = 0), "positive integer")
})
