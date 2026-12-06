sim_ord <- function(seed = 1) {
  set.seed(seed)
  probs <- array(0, c(2, 2, 5))
  probs[1, 1, ] <- c(0.5, 0.3, 0.15, 0.05, 0)
  probs[1, 2, ] <- c(0, 0.05, 0.15, 0.3, 0.5)
  probs[2, 1, ] <- c(0, 0.1, 0.3, 0.4, 0.2)
  probs[2, 2, ] <- c(0.2, 0.4, 0.3, 0.1, 0)
  rblockcat(80, 30, c(0.5, 0.5), c(0.5, 0.5), probs)
}

test_that("simulators return codes and classes", {
  s <- sim_ord()
  expect_s3_class(s, "rblockcat")
  expect_true(all(s$data %in% 1:5))
  b <- rblockbinom(50, 20, c(0.5, 0.5), c(0.5, 0.5), matrix(c(0.2, 0.8, 0.5, 0.4), 2), m = 4)
  expect_s3_class(b, "rblockbinom")
  expect_true(all(b$data %in% 1:4))
  expect_output(print(b), "rblockbinom")
  expect_error(rblockbinom(10, 10, 1, 1, matrix(2), m = 3), "between 0 and 1")
  expect_error(rblockcat(10, 10, c(0.5, 0.5), 1, array(0.5, c(2, 2, 2))), "length")
})

test_that("categorical distances recover the blocks", {
  s <- sim_ord()
  for (bd in c("ordinal", "binomial", "nominal")) {
    fit <- BPDQ(s$data, 2, 2, blockdist = bd, nstart = 5)
    expect_gt(agree(s, fit), 0.8)
    expect_equal(fit$params$levels, 1:5)
  }
  fit <- BPDQ(s$data, 2, 2, blockdist = "ordinal", nstart = 3)
  expect_equal(dim(fit$params$cumprob), c(2, 2, 4))
  expect_true(all(apply(fit$params$cumprob, 1:2, function(f) all(diff(f) >= 0))))
  fit <- BPDQ(s$data, 2, 2, blockdist = "binomial", nstart = 3)
  expect_true(all(fit$params$prob > 0 & fit$params$prob < 1))
})

test_that("cumulative distance reduces to |x - c| / (m - 1) for a single category", {
  Fh <- c(0, 1, 1, 1) # all mass on category 2 of 5
  expect_equal(.rps(Fh, 5), abs(1:5 - 2) / 4)
})

test_that("factor input gives the same fit as codes", {
  s <- sim_ord()
  lev <- c("SD", "D", "N", "A", "SA")
  df <- as.data.frame(lapply(as.data.frame(s$data), function(v) factor(lev[v], levels = lev)))
  set.seed(5)
  a <- BPDQ(s$data, 2, 2, blockdist = "ordinal", nstart = 3)
  set.seed(5)
  b <- BPDQ(df, 2, 2, blockdist = "ordinal", nstart = 3)
  expect_equal(a$row_mem, b$row_mem)
  expect_equal(b$params$levels, lev)
})

test_that("categorical input is checked", {
  expect_error(BPDQ(matrix(c(0.5, 2, 3, 1), 4, 4), 2, 2, blockdist = "ordinal"), "category codes")
  expect_error(BPDQ(matrix(1, 6, 4), 2, 2, blockdist = "nominal"), "single category")
})

test_that("methods work for categorical fits", {
  fit <- BPDQ(sim_ord()$data, 2, 2, blockdist = "ordinal", nstart = 2)
  expect_output(print(summary(fit)), "ordinal")
  pdf(NULL)
  on.exit(grDevices::dev.off())
  for (ty in c("blocks", "distribution", "convergence", "uncertainty")) {
    expect_silent(plot(fit, type = ty))
  }
})
