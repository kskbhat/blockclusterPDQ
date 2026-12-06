sim_semi <- function(seed = 2) {
  set.seed(seed)
  rblocknorm(150, 40, c(0.3, 0.3, 0.4), c(0.5, 0.5),
    meanmat = matrix(c(0, 2, 4, 4, 0, 2), 3)
  )
}

test_that("known labels are kept throughout", {
  sim <- sim_semi()
  rl <- rep(NA, 150)
  rl[1:30] <- sim$rowclass[1:30]
  cl <- rep(NA, 40)
  cl[1:10] <- sim$colclass[1:10]
  fit <- BPDQ(sim$data, 3, 2, row_labels = rl, col_labels = cl, nstart = 3)
  expect_equal(fit$row_mem[1:30], rl[1:30])
  expect_equal(fit$col_mem[1:10], cl[1:10])
  expect_equal(unname(fit$row_prob[cbind(1:30, rl[1:30])]), rep(1, 30))
  expect_equal(agree(sim, fit), 1)
  expect_equal(fit$trust, 1)
  ex <- BPDQ(sim$data, 3, 2,
    rule = "exp", blockdist = "gaussian",
    row_labels = rl, nstart = 2
  )
  expect_equal(ex$row_mem[1:30], rl[1:30])
})

test_that("trust below 1 lets the data overrule wrong labels", {
  sim <- sim_semi()
  rl <- rep(NA, 150)
  rl[1:20] <- sim$rowclass[1:20]
  rl[1:5] <- sim$rowclass[1:5] %% 3 + 1
  fixed <- BPDQ(sim$data, 3, 2, row_labels = rl, nstart = 3)
  expect_equal(fixed$row_mem[1:5], rl[1:5])
  soft <- BPDQ(sim$data, 3, 2, row_labels = rl, trust = 0.2, nstart = 3)
  expect_equal(soft$row_mem[1:5], sim$rowclass[1:5])
})

test_that("starts are renumbered to agree with the labels", {
  z <- c(2, 2, 1, 1, 3, 3)
  lab <- c(1, NA, 2, NA, NA, 3)
  expect_equal(.impose(z, lab), c(1, 1, 2, 2, 3, 3))
})

test_that("BBPDQ uses the labels in every draw", {
  sim <- sim_semi()
  rl <- rep(NA, 150)
  rl[1:10] <- sim$rowclass[1:10]
  b <- BBPDQ(sim$data, 3, 2, row_labels = rl, ndraws = 100, nstart = 2)
  expect_equal(b$row_mem[1:10], rl[1:10])
  expect_equal(unname(b$row_prob[cbind(1:10, rl[1:10])]), rep(1, 10))
})

test_that("labels are checked", {
  X <- sim_semi()$data
  expect_error(BPDQ(X, 3, 2, row_labels = 1:3), "length 150")
  expect_error(BPDQ(X, 3, 2, row_labels = rep(4, 150)), "from 1 to 3")
  expect_error(BPDQ(X, 3, 2, row_labels = rep(1, 150), trust = 2), "trust")
  fit <- BPDQ(X, 3, 2, row_labels = rep(NA, 150), nstart = 1)
  expect_null(fit$row_labels)
})
