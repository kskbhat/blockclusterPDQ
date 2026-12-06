test_that("rule 'pd' with gamma = 1 reproduces the default", {
  sim <- sim_easy()
  set.seed(3)
  a <- BPDQ(sim$data, 2, 3, nstart = 2)
  set.seed(3)
  b <- BPDQ(sim$data, 2, 3, rule = "pd", gamma = 1, nstart = 2)
  expect_equal(a$row_prob, b$row_prob)
  expect_identical(b$rule, "pd")
})

test_that("membership weights follow the two rules", {
  dist <- matrix(c(1, 2, 4, 1), 2)
  q <- c(0.3, 0.7)
  p <- .probs(dist, q, "pd", 2)
  expect_equal(p[1, 1] / p[1, 2], (q[1] / dist[1, 1]^2) / (q[2] / dist[1, 2]^2))
  p <- .probs(dist, q, "exp", 0.5)
  expect_equal(p[1, 1] / p[1, 2], q[1] * exp(-0.5 * dist[1, 1]) / (q[2] * exp(-0.5 * dist[1, 2])))
  expect_equal(.update_q(c(1, 1, 2, 1), dist[c(1, 1, 2, 2), ], 4, 0, "exp"), c(0.75, 0.25))
})

test_that("the exponential rule keeps the size update on overlapping blocks", {
  set.seed(4)
  sim <- rblocknorm(150, 40, c(0.2, 0.3, 0.5), c(0.3, 0.7),
    meanmat = matrix(c(0, 1, 2, 2, 0, 1), 3),
    sigmamat = matrix(c(0.5, 1, 2, 2, 0.5, 1), 3)
  )
  fit <- BPDQ(sim$data, 3, 2, blockdist = "gaussian", rule = "exp", nstart = 5)
  expect_true(fit$size_adjust)
  expect_gt(agree(sim, fit), 0.95)
  expect_equal(sum(fit$row_size), 1)
  expect_output(print(fit), "exponential rule")
  b <- sim_easy()
  fb <- BPDQ(b$data, 2, 3, blockdist = "t", rule = "exp", nstart = 2)
  expect_equal(agree(b, fb), 1)
})

test_that("gamma is checked", {
  X <- sim_easy()$data
  expect_error(BPDQ(X, 2, 3, gamma = 0), "gamma")
  expect_error(BPDQ(X, 2, 3, rule = "other"), "should be one of")
})
