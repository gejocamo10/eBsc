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

test_that("get_lambda falls back to default when uniroot fails", {
  zero_range <- c(0, 0)
  coefs <- rep(0, 5)
  eigens <- rep(1, 5)
  rhos <- rep(1, 5)
  neBsc <- 5
  q <- 2

  expect_message(
    lambda <- get_lambda(zero_range, coefs, eigens, rhos, neBsc, q),
    "non-optimal"
  )
  expect_equal(lambda, 5)
})
