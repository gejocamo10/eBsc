test_that("nonparametric eBsc with fixed q returns a coherent fit", {
  if (exists("BasiseBsc", envir = .GlobalEnv, inherits = FALSE)) {
    rm("BasiseBsc", envir = .GlobalEnv)
  }

  mock_rmvt <- function(n, sigma, df, type, ...) {
    matrix(0, nrow = n, ncol = nrow(sigma))
  }

  set.seed(123)
  y <- sin(seq(0, pi, length.out = 12)) + rnorm(12, 0, 0.05)

  fit <- with_mocked_bindings({
    eBsc(
      y,
      q = 2,
      method = "N",
      tol.lambda = 0.05,
      tol.rho = 0.05,
      max.iter = 8
    )
  }, rmvt = mock_rmvt, .package = "mvtnorm")

  expect_equal(length(fit$data), length(y))
  expect_equal(length(fit$f.hat), length(y))
  expect_equal(fit$q.hat, 2)
  expect_true(is.matrix(fit$cb.hat))
  expect_equal(ncol(fit$cb.hat), 2)
  expect_false(anyNA(fit$lambda.hat))
  expect_equal(as.numeric(fit$res), as.numeric(fit$data - fit$f.hat))
  expect_true(exists("BasiseBsc", envir = .GlobalEnv, inherits = FALSE))
  basis <- get("BasiseBsc", envir = .GlobalEnv)
  expect_true(is.list(basis))
  expect_gte(length(basis), 2)
})

test_that("deterministic eBsc produces finite estimates", {
  mock_rmvt <- function(n, sigma, df, type, ...) {
    matrix(0, nrow = n, ncol = nrow(sigma))
  }

  set.seed(456)
  y <- cos(seq(0, pi, length.out = 10)) + rnorm(10, 0, 0.05)

  fit <- with_mocked_bindings({
    eBsc(
      y,
      q = 3,
      method = "D",
      tol.lambda = 0.05,
      tol.rho = 0.05,
      max.iter = 5
    )
  }, rmvt = mock_rmvt, .package = "mvtnorm")

  expect_equal(fit$q.hat, 3)
  expect_true(is.numeric(fit$lambda.hat))
  expect_gt(fit$lambda.hat, 0)
  expect_true(is.numeric(fit$sigma2.hat))
  expect_gt(fit$sigma2.hat, 0)
  expect_equal(length(fit$R.hat), length(y))
  expect_false(anyNA(fit$cb.hat))
})

test_that("automatic q selection completes without singularities", {
  if (exists("BasiseBsc", envir = .GlobalEnv, inherits = FALSE)) {
    rm("BasiseBsc", envir = .GlobalEnv)
  }

  mock_rmvt <- function(n, sigma, df, type, ...) {
    matrix(0, nrow = n, ncol = nrow(sigma))
  }

  set.seed(789)
  y <- sin(seq(0, pi, length.out = 18)) + rnorm(18, 0, 0.05)

  fit <- with_mocked_bindings({
    eBsc(
      y,
      method = "N",
      tol.lambda = 0.05,
      tol.rho = 0.05,
      max.iter = 6
    )
  }, rmvt = mock_rmvt, .package = "mvtnorm")

  expect_true(fit$q.hat %in% 0:6)
  expect_true(is.list(fit$out))
  expect_equal(length(fit$out), 6)
})

test_that("parametric mode delivers finite summaries", {
  mock_rmvt <- function(n, sigma, df, type, ...) {
    matrix(0, nrow = n, ncol = nrow(sigma))
  }

  set.seed(222)
  y <- sin(seq(0, pi, length.out = 12)) + rnorm(12, 0, 0.05)

  fit <- with_mocked_bindings({
    eBsc(
      y,
      q = 2,
      method = "P",
      ARpMAq = c(1, 0)
    )
  }, rmvt = mock_rmvt, .package = "mvtnorm")

  expect_equal(length(fit$R.hat), length(y))
  expect_true(is.numeric(fit$lambda.hat))
  expect_true(is.numeric(fit$sigma2.hat))
  expect_false(anyNA(fit$cb.hat))
})

test_that("get_lambda falls back to default when uniroot fails", {
  zero_range <- c(0, 0)
  coefs <- rep(0, 5)
  eigens <- rep(1, 5)
  rhos <- rep(1, 5)
  neBsc <- 5
  q <- 2

  expect_message(
    lambda <- eBsc:::get_lambda(zero_range, coefs, eigens, rhos, neBsc, q),
    "non-optimal"
  )
  expect_equal(lambda, 5)
})

test_that("nonparametric eBsc reproduces smooth signal under AR(1) noise", {
  if (exists("BasiseBsc", envir = .GlobalEnv, inherits = FALSE)) {
    rm("BasiseBsc", envir = .GlobalEnv)
  }

  set.seed(202501)
  n <- 60
  t <- seq(0, 1, length.out = n)
  f_true <- sin(2 * pi * t)
  eps <- as.numeric(arima.sim(list(ar = 0.6), n = n)) / 4
  y <- f_true + eps

  fit <- eBsc(
    y,
    q = 2,
    method = "N",
    tol.lambda = 0.05,
    tol.rho = 0.05,
    max.iter = 12
  )

  expect_equal(fit$q.hat, 2)
  expect_lt(mean((fit$f.hat - f_true)^2), 0.05)
  coverage <- mean(f_true >= fit$cb.hat[, 1] & f_true <= fit$cb.hat[, 2])
  expect_gte(coverage, 0.85)
  expect_gt(fit$R.hat[2], 0)
  expect_true(all(is.finite(fit$cb.hat)))
  expect_true(all(fit$cb.hat[, 1] <= fit$f.hat & fit$f.hat <= fit$cb.hat[, 2]))
  expect_true(fit$iterations > 0)
  expect_lte(fit$iterations, 12)
  Rmat <- toeplitz(fit$R.hat)
  expect_true(isSymmetric(Rmat))
  expect_gte(min(eigen(Rmat, only.values = TRUE)$values), -1e-6)
  expect_equal(fit$R.hat[1], 1, tolerance = 1e-6)
  expect_lte(max(abs(fit$R.hat)), 1 + 1e-6)
})

test_that("parametric eBsc with AR(1) structure yields stable estimates", {
  if (exists("BasiseBsc", envir = .GlobalEnv, inherits = FALSE)) {
    rm("BasiseBsc", envir = .GlobalEnv)
  }

  set.seed(202502)
  n <- 50
  t <- seq(0, 1, length.out = n)
  f_true <- sin(2 * pi * t)
  eps <- as.numeric(arima.sim(list(ar = 0.4), n = n)) / 5
  y <- f_true + eps

  fit <- eBsc(
    y,
    q = 2,
    method = "P",
    ARpMAq = c(1, 0)
  )

  expect_equal(fit$q.hat, 2)
  expect_gt(fit$lambda.hat, 0)
  expect_gt(fit$sigma2.hat, 0)
  expect_false(anyNA(fit$cb.hat))
  expect_gt(fit$R.hat[2], 0)
  expect_true(all(is.finite(fit$cb.hat)))
  expect_true(all(fit$cb.hat[, 1] <= fit$f.hat & fit$f.hat <= fit$cb.hat[, 2]))
  expect_true(fit$iterations >= 1)
  Rmat <- toeplitz(fit$R.hat)
  expect_true(isSymmetric(Rmat))
  expect_gte(min(eigen(Rmat, only.values = TRUE)$values), -1e-6)
  expect_equal(fit$R.hat[1], 1, tolerance = 1e-6)
  expect_gt(abs(fit$R.hat[2]), abs(fit$R.hat[3]))
})

test_that("S3 helpers run without side effects", {
  if (exists("BasiseBsc", envir = .GlobalEnv, inherits = FALSE)) {
    rm("BasiseBsc", envir = .GlobalEnv)
  }

  set.seed(303)
  y <- sin(seq(0, pi, length.out = 20)) + rnorm(20, 0, 0.02)
  fit <- with_mocked_bindings({
    eBsc(
      y,
      q = 2,
      method = "N",
      tol.lambda = 0.05,
      tol.rho = 0.05,
      max.iter = 6
    )
  }, rmvt = function(n, sigma, df, type, ...) matrix(0, nrow = n, ncol = nrow(sigma)), .package = "mvtnorm")

  expect_output(summary(fit), "lambda.hat", fixed = TRUE)
  expect_silent(plot(fit))
})
