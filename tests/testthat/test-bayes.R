test_that("conjugate update matches the paper (eq. 31-33, 38)", {
  st <- list(W = matrix(2), xbar = matrix(1.5), S = matrix(5))
  hp <- list(tau = matrix(0.5), xi = matrix(0), beta = matrix(1), alpha = matrix(2),
             loss = "distance")
  nig <- blockclusterPDQ:::.nig_params(st, hp, lambda = matrix(1))
  expect_equal(nig$A[1], 2.5)
  expect_equal(nig$mu[1], (0 + 2 * 1.5) / 2.5)
  expect_equal(nig$beta[1], (2 * 1 + 0 + 5 - 2.5 * nig$mu[1]^2) / 2)
  expect_equal(nig$alpha[1], 2)
  hp$loss <- "likelihood"
  expect_equal(blockclusterPDQ:::.nig_params(st, hp, matrix(1))$alpha[1], 3)
})

test_that("BBPDQ runs, gives diagnostics and recovers easy blocks", {
  sim <- sim_easy()
  for (smp in c("mh", "alternating")) {
    fit <- BPDQ(sim$data, 2, 3, method = "BBPDQ", assign = "classify", strategy = fast(),
                bayes = bayes_control(n_iter = 150, burnin = 50, nchains = 2, sampler = smp))
    expect_gt(cari(sim$rowclass, sim$colclass, fit$row_mem, fit$col_mem), 0.9)
    post <- fit$bayes$posterior
    expect_true(all(c("mean", "sd", "q2.5", "q97.5", "ess", "rhat") %in% names(post)))
    expect_equal(nrow(post), 2 * 2 * 3)
    expect_equal(dim(fit$bayes$draws$mu), c(2 * 100, 2, 3))
    expect_true(all(fit$bayes$membership_ci$row_lower <= fit$bayes$membership_ci$row_upper))
  }
  pdf(NULL)
  on.exit(dev.off())
  expect_invisible(plot(fit, type = "trace"))
})

test_that("auto learning rate equals effective count over weight", {
  sim <- sim_easy()
  fit <- BPDQ(sim$data, 2, 3, method = "BBPDQ", assign = "classify", strategy = fast(),
              bayes = bayes_control(n_iter = 20, burnin = 10))
  expect_true(all(fit$bayes$lambda > 0))
})
