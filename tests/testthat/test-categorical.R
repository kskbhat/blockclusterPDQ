sim_bin <- function(seed = 1) {
  set.seed(seed)
  rblockbinom(80, 30, c(0.5, 0.5), c(0.5, 0.5),
    probmat = matrix(c(0.2, 0.7, 0.8, 0.4), 2), m = 5
  )
}

test_that("the binomial simulator returns codes and classes", {
  b <- sim_bin()
  expect_s3_class(b, "rblockbinom")
  expect_true(all(b$data %in% 1:5))
  expect_output(print(b), "rblockbinom")
  expect_error(rblockbinom(10, 10, 1, 1, matrix(2), m = 3), "between 0 and 1")
  expect_error(rblockbinom(10, 10, 1, 1, matrix(0.5), m = 1), "at least 2")
})

test_that("the binomial distance recovers the blocks", {
  s <- sim_bin()
  fit <- BPDQ(s$data, 2, 2, blockdist = "binomial", nstart = 5)
  expect_gt(agree(s, fit), 0.9)
  expect_equal(fit$params$levels, 1:5)
  expect_true(all(fit$params$prob > 0 & fit$params$prob < 1))
  expect_equal(fit$params$mu, 1 + 4 * fit$params$prob)
})

test_that("factor input gives the same fit as codes", {
  s <- sim_bin()
  lev <- c("SD", "D", "N", "A", "SA")
  df <- as.data.frame(lapply(
    as.data.frame(s$data),
    function(v) factor(lev[v], levels = lev)
  ))
  set.seed(5)
  a <- BPDQ(s$data, 2, 2, blockdist = "binomial", nstart = 3)
  set.seed(5)
  b <- BPDQ(df, 2, 2, blockdist = "binomial", nstart = 3)
  expect_equal(a$row_mem, b$row_mem)
  expect_equal(b$params$levels, lev)
})

test_that("binomial input is checked", {
  expect_error(
    BPDQ(matrix(c(0.5, 2, 3, 1), 4, 4), 2, 2, blockdist = "binomial"),
    "category codes"
  )
  expect_error(
    BPDQ(matrix(1, 6, 4), 2, 2, blockdist = "binomial"),
    "single category"
  )
})

test_that("methods work for binomial fits", {
  fit <- BPDQ(sim_bin()$data, 2, 2, blockdist = "binomial", nstart = 2)
  expect_output(print(summary(fit)), "binomial")
  pdf(NULL)
  on.exit(grDevices::dev.off())
  for (ty in c("blocks", "distribution", "convergence", "uncertainty")) {
    expect_silent(plot(fit, type = ty))
  }
})
