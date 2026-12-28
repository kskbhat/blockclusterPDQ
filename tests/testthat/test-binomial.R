test_that("the binomial distance recovers the blocks", {
  sim <- sim_binom()
  for (r in c("pd", "exp")) {
    fit <- BPDQ(sim$data, 2, 2, blockdist = "binomial", rule = r, nstart = 3)
    expect_gt(agree(sim, fit), 0.9)
    expect_equal(fit$params$levels, 1:5)
    expect_equal(fit$params$mu, 1 + 4 * fit$params$prob)
  }
})

test_that("the binomial distance is ln M(x) - ln f(x)", {
  X <- matrix(c(1, 2, 3, 3), 2)
  theta <- list(mu = matrix(0, 1, 2), prob = matrix(c(0.2, 0.7), 1), levels = 1:3)
  f <- cbind(stats::dbinom(0:2, 2, 0.2), stats::dbinom(0:2, 2, 0.7))
  d <- log(pmax(f[, 1], f[, 2])) - log(f)
  expect_equal(.block_dist(X, theta, "binomial")[[1]], matrix(d[X, 1], 2))
})

test_that("factors give the same result as codes", {
  sim <- sim_binom()
  lev <- c("SD", "D", "N", "A", "SA")
  df <- as.data.frame(lapply(as.data.frame(sim$data), function(v) factor(lev[v], levels = lev)))
  set.seed(5)
  a <- BPDQ(sim$data, 2, 2, blockdist = "binomial", nstart = 2)
  set.seed(5)
  b <- BPDQ(df, 2, 2, blockdist = "binomial", nstart = 2)
  expect_equal(a$row_mem, b$row_mem)
  expect_equal(b$params$levels, lev)
})

test_that("categories are converted and checked", {
  set.seed(1)
  codes <- matrix(sample(1:4, 60, replace = TRUE), 12)
  lev <- c("a", "b", "c", "d")
  chr <- matrix(lev[codes], 12)
  expect_equal(.as_codes(chr)$X, codes, ignore_attr = TRUE)
  expect_equal(.as_codes(as.data.frame(codes))$X, codes, ignore_attr = TRUE)
  expect_equal(.as_codes(factor(lev[codes[, 1]], levels = lev))$levels, lev)
  one <- data.frame(a = factor("x", levels = c("x", "y")), b = factor("y", levels = c("x", "y")))
  expect_equal(dim(.as_codes(one)$X), c(1, 2))
  bad <- as.data.frame(lapply(as.data.frame(chr), factor, levels = lev))
  bad[1, 1] <- NA
  expect_error(.as_codes(bad), "missing")
  expect_error(.as_codes(matrix(TRUE, 3, 3)), "numeric or a set of factors")
  codes[1, 1] <- NA
  expect_error(.as_codes(codes), "missing")
  expect_error(BPDQ(matrix(c(0.5, 2, 3, 1), 4, 4), 2, 2, blockdist = "binomial"), "category codes")
  expect_error(BPDQ(matrix(1, 6, 4), 2, 2, blockdist = "binomial"), "single category")
})
