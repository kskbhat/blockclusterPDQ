# Edge cases and error paths not reached by the main tests.

test_that("categorical input is converted and checked", {
  set.seed(1)
  codes <- matrix(sample(1:4, 60, replace = TRUE), 12)
  lev <- c("a", "b", "c", "d")
  chr <- matrix(lev[codes], 12)
  expect_equal(.as_codes(chr, "binomial")$X, codes, ignore_attr = TRUE)
  expect_equal(.as_codes(as.data.frame(codes), "binomial")$X, codes, ignore_attr = TRUE)
  expect_equal(.as_codes(factor(lev[codes[, 1]], levels = lev), "binomial")$levels, lev)
  bad <- as.data.frame(lapply(as.data.frame(chr), factor, levels = lev))
  bad[1, 1] <- NA
  expect_error(.as_codes(bad, "binomial"), "missing")
  expect_error(.as_codes(matrix(TRUE, 3, 3), "binomial"), "numeric or a set of factors")
  na_codes <- codes
  na_codes[1, 1] <- NA
  expect_error(.as_codes(na_codes, "binomial"), "missing")
})

test_that("known labels accept factors and reject other types", {
  expect_equal(.as_known(factor(c("x", NA, "y")), 3, 2, "lab"), c(1L, NA, 2L))
  expect_error(.as_known(c("a", "b", "c"), 3, 2, "lab"), "numeric labels or a factor")
})

test_that("a fit with an empty cluster warns and still plots", {
  X <- rbind(matrix(0, 10, 6), matrix(5, 10, 6)) +
    matrix(rep(c(0, 0, 0, 1, 1, 1), each = 20), 20)
  expect_warning(fit <- BPDQ(X, 3, 2, nstart = 1, std = FALSE), "empty")
  ok <- BPDQ(sim_easy()$data, 2, 3, nstart = 1)
  ok$row_mem[] <- 1L
  pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_silent(plot(ok, type = "distribution"))
  expect_silent(plot(ok, type = "blocks", grayscale = FALSE))
})

test_that("progress is reported with verbose = TRUE", {
  expect_message(BPDQ(sim_easy()$data, 2, 3, nstart = 1, verbose = TRUE), "start 1")
})

test_that("k-means++ seeding falls back when the rows are identical", {
  set.seed(1)
  z <- .seed_labels(matrix(1, 6, 2), 3)
  expect_setequal(z, 1:3)
})

test_that("the exponential rule handles every distance", {
  sim <- sim_easy()
  for (b in c("sqeuclidean", "euclidean", "mahalanobis")) {
    set.seed(1)
    fit <- BPDQ(sim$data, 2, 3, blockdist = b, rule = "exp", nstart = 2)
    expect_equal(agree(sim, fit), 1, info = b)
  }
  expect_null(.log_norm(list(sigma2 = matrix(1)), "sqeuclidean"))
})

test_that("cari is 1 for two single-cluster partitions", {
  expect_equal(cari(rep(1, 5), rep(1, 4), rep(1, 5), rep(1, 4)), 1)
})

test_that("Bayesian helpers handle short or constant chains", {
  expect_equal(.ess(c(1, 2, 3)), 3)
  expect_equal(.ess(rep(2, 10)), 10)
  expect_true(is.na(.rhat(matrix(1:2, 2, 1))))
  expect_equal(.rhat(matrix(1, 10, 2)), 1)
  expect_error(BBPDQ(sim_easy()$data, 2, 3, prior = list(beta = 0), ndraws = 10),
               "beta must be positive")
})

test_that("labels combine with a supplied starting partition", {
  sim <- sim_easy()
  rl <- rep(NA, 60)
  rl[1:5] <- sim$rowclass[1:5]
  fit <- BPDQ(sim$data, 2, 3, row_mem = sim$rowclass, col_mem = sim$colclass,
              row_labels = rl)
  expect_equal(fit$row_mem[1:5], rl[1:5])
  expect_equal(agree(sim, fit), 1)
})

test_that("a one-row factor table becomes a one-row code matrix", {
  one <- data.frame(a = factor("x", levels = c("x", "y")), b = factor("y", levels = c("x", "y")))
  expect_equal(dim(.as_codes(one, "binomial")$X), c(1, 2))
})

test_that("a user prior scale is used on the data scale", {
  b <- BBPDQ(sim_easy()$data, 2, 3, prior = list(beta = 0.5), ndraws = 50, nstart = 1)
  expect_equal(unique(as.vector(b$prior$beta)), 0.5)
})

test_that("print and summary report equal sizes and non-convergence", {
  sim <- sim_easy()
  fit <- BPDQ(sim$data, 2, 3, size_adjust = FALSE, nstart = 1)
  fit$converged <- FALSE
  expect_output(print(fit), "Block PD clustering")
  expect_output(print(fit), "not converged")
  expect_output(print(summary(fit)), "not converged")
})

test_that("a user prior mean is used on the data scale", {
  b <- BBPDQ(sim_easy()$data, 2, 3, prior = list(mean = 1), ndraws = 50, nstart = 1)
  expect_equal(unique(as.vector(b$prior$mean)), 1)
})
