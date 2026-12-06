test_that("BBPDQ returns posterior draws and assignment probabilities", {
  sim <- sim_easy()
  set.seed(1)
  fit <- BBPDQ(sim$data, 2, 3, ndraws = 300, nchains = 2, nstart = 2)
  expect_s3_class(fit, c("BBPDQ", "BPDQ"))
  expect_equal(dim(fit$draws$mu), c(600, 2, 3))
  expect_equal(dim(fit$draws$sigma2), c(600, 2, 3))
  expect_equal(nrow(fit$posterior), 12)
  expect_true(all(fit$posterior$q2.5 < fit$posterior$q97.5))
  expect_equal(rowSums(fit$row_prob), rep(1, 60))
  expect_equal(rowSums(fit$col_prob), rep(1, 40))
  expect_equal(agree(sim, fit), 1)
  expect_true(all(fit$posterior$rhat < 1.05))
})

test_that("credible intervals cover the true block means", {
  sim <- sim_easy(4)
  set.seed(1)
  fit <- BBPDQ(sim$data, 2, 3, ndraws = 1000, nchains = 1, nstart = 2)
  truth <- matrix(c(-2, 2, 0, -2, 2, 0), nrow = 2)
  ord_r <- vapply(1:2, function(k) which.max(tabulate(sim$rowclass[fit$row_mem == k], 2)), 1L)
  ord_c <- vapply(1:3, function(l) which.max(tabulate(sim$colclass[fit$col_mem == l], 3)), 1L)
  t_mu <- truth[ord_r, ord_c]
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
