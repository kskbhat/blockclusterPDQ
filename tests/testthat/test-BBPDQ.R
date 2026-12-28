test_that("BBPDQ returns posterior draws and assignment probabilities", {
  sim <- sim_easy()
  set.seed(1)
  fit <- BBPDQ(sim$data, 2, 3, ndraws = 300, nchains = 2, nstart = 2)
  expect_s3_class(fit, c("BBPDQ", "BPDQ"))
  expect_equal(dim(fit$draws$mu), c(600, 2, 3))
  expect_equal(dim(fit$draws$sigma2), c(600, 2, 3))
  expect_equal(nrow(fit$posterior), 12)
  expect_true(all(fit$posterior$q2.5 < fit$posterior$q97.5))
  expect_equal(unname(rowSums(fit$row_prob)), rep(1, 60))
  expect_equal(unname(rowSums(fit$col_prob)), rep(1, 40))
  expect_equal(agree(sim, fit), 1)
  expect_true(all(fit$posterior$rhat < 1.05))
})

test_that("credible intervals cover the true block means", {
  sim <- sim_easy(4)
  set.seed(1)
  fit <- BBPDQ(sim$data, 2, 3, ndraws = 1000, nchains = 1, nstart = 2)
  t_mu <- match_truth(sim, fit, matrix(c(-2, 2, 0, -2, 2, 0), nrow = 2))
  lo <- apply(fit$draws$mu, c(2, 3), stats::quantile, 0.005)
  hi <- apply(fit$draws$mu, c(2, 3), stats::quantile, 0.995)
  expect_true(all(lo < t_mu & t_mu < hi))
})

test_that("draws follow the conjugate posterior given the partition", {
  sim <- sim_easy()
  set.seed(1)
  fit <- BBPDQ(sim$data, 2, 3, ndraws = 20000, nchains = 1, nstart = 2,
               prior = list(tau = 1e-8))
  for (k in 1:2) for (l in 1:3) {
    x <- sim$data[fit$row_mem == k, fit$col_mem == l]
    expect_equal(fit$params$mu[k, l], mean(x), tolerance = 0.01)
  }
})

test_that("prior settings are checked", {
  sim <- sim_easy()
  expect_error(BBPDQ(sim$data, 2, 3, prior = list(alpha = 1)), "alpha")
  expect_error(BBPDQ(sim$data, 2, 3, prior = list(tau = 0)), "tau")
  expect_error(BBPDQ(sim$data, 2, 3, prior = list(beta = -1)), "beta")
  expect_error(BBPDQ(sim$data, 2, 3, prior = list(shape = 2)), "Unknown")
  expect_error(BBPDQ(sim$data, 2, 3, prior = 2), "list")
  expect_error(BBPDQ(sim$data, 2, 3, ndraws = 0), "ndraws")
})

test_that("prior parameters are on the scale of the data", {
  X <- sim_easy()$data * 3 + 10
  b <- BBPDQ(X, 2, 3, prior = list(beta = 0.5, mean = 1), ndraws = 50, nstart = 1)
  expect_equal(b$prior$beta, matrix(0.5, 2, 3))
  expect_equal(b$prior$mean, matrix(1, 2, 3))
  d <- BBPDQ(X, 2, 3, ndraws = 50, nstart = 1)
  expect_equal(d$prior$mean, matrix(mean(X), 2, 3))
})

test_that("the chain diagnostics handle short and constant chains", {
  expect_equal(.ess(c(1, 2, 3)), 3)
  expect_equal(.ess(rep(2, 10)), 10)
  expect_true(is.na(.rhat(matrix(1:2, 2, 1))))
  expect_equal(.rhat(matrix(1, 10, 2)), 1)
})
