test_that("every distance recovers well-separated blocks", {
  sim <- sim_easy()
  for (b in c("sqeuclidean", "euclidean", "mahalanobis", "gaussian", "t")) {
    set.seed(1)
    fit <- BPDQ(sim$data, 2, 3, blockdist = b, nstart = 3)
    expect_equal(agree(sim, fit), 1, info = b)
    expect_true(fit$converged, info = b)
  }
  set.seed(2)
  counts <- rblockpois(60, 40, c(0.5, 0.5), c(0.5, 0.5), matrix(c(1, 9, 8, 2), 2))
  fit <- BPDQ(counts$data, 2, 2, blockdist = "chisquare", nstart = 3)
  expect_equal(agree(counts, fit), 1)
})

test_that("equal sizes and k-means starts work", {
  sim <- sim_easy()
  set.seed(1)
  expect_equal(agree(sim, BPDQ(sim$data, 2, 3, size_adjust = FALSE, nstart = 2)), 1)
  set.seed(1)
  expect_equal(agree(sim, BPDQ(sim$data, 2, 3, init = "kmeans", nstart = 2)), 1)
})

test_that("the result has consistent components", {
  sim <- sim_easy()
  set.seed(1)
  fit <- BPDQ(sim$data, 2, 3, blockdist = "gaussian", nstart = 2)
  expect_s3_class(fit, "BPDQ")
  expect_equal(dim(fit$row_prob), c(60, 2))
  expect_equal(dim(fit$col_prob), c(40, 3))
  expect_equal(rowSums(fit$row_prob), rep(1, 60))
  expect_equal(rowSums(fit$col_prob), rep(1, 40))
  expect_equal(max.col(fit$row_prob), fit$row_mem)
  expect_equal(max.col(fit$col_prob), fit$col_mem)
  expect_equal(sum(fit$row_size), 60)
  expect_equal(sum(fit$col_size), 40)
  expect_identical(fit$data, sim$data)
  expect_named(fit$params, c("mu", "sigma2"))
  expect_equal(length(fit$objective_trace), fit$iterations)
})

test_that("block parameters are on the data scale", {
  sim <- sim_easy()
  set.seed(1)
  fit <- BPDQ(sim$data * 10 + 100, 2, 3, blockdist = "gaussian", nstart = 2)
  truth <- matrix(c(-2, 2, 0, -2, 2, 0), nrow = 2) * 10 + 100
  ord_r <- vapply(1:2, function(k) which.max(tabulate(sim$rowclass[fit$row_mem == k], 2)), 1L)
  ord_c <- vapply(1:3, function(l) which.max(tabulate(sim$colclass[fit$col_mem == l], 3)), 1L)
  expect_equal(fit$params$mu, truth[ord_r, ord_c], tolerance = 0.05)
  expect_equal(fit$params$sigma2, matrix(49, 2, 3), tolerance = 0.3)
})

test_that("standardizing does not change the partition", {
  sim <- sim_easy()
  set.seed(3)
  a <- BPDQ(sim$data, 2, 3, nstart = 2)
  set.seed(3)
  b <- BPDQ(sim$data, 2, 3, nstart = 2, std = FALSE)
  expect_identical(a$row_mem, b$row_mem)
  expect_identical(a$col_mem, b$col_mem)
})

test_that("fits are reproducible with a seed", {
  sim <- sim_easy()
  set.seed(9)
  a <- BPDQ(sim$data, 2, 3, nstart = 2)
  set.seed(9)
  b <- BPDQ(sim$data, 2, 3, nstart = 2)
  expect_identical(a$row_mem, b$row_mem)
  expect_identical(a$params, b$params)
})

test_that("starting partitions can be supplied", {
  sim <- sim_easy()
  fit <- BPDQ(sim$data, 2, 3, row_mem = sim$rowclass, col_mem = sim$colclass)
  expect_equal(agree(sim, fit), 1)
  expect_length(fit$scores, 1)
  fit2 <- BPDQ(sim$data, 2, 3,
    row_mem = diag(2)[sim$rowclass, ], col_mem = diag(3)[sim$colclass, ]
  )
  expect_identical(fit$row_mem, fit2$row_mem)
  expect_error(BPDQ(sim$data, 2, 3, row_mem = sim$rowclass), "both")
  expect_error(BPDQ(sim$data, 2, 3, row_mem = rep(1, 5), col_mem = sim$colclass), "labels")
  expect_error(BPDQ(sim$data, 2, 3, row_mem = matrix(1, 60, 3), col_mem = sim$colclass), "matrix")
})

test_that("the t distance estimates heavy tails", {
  set.seed(5)
  z <- sample(1:2, 80, TRUE)
  w <- sample(1:2, 50, TRUE)
  X <- matrix(c(0, 4, 4, 0), 2)[z, w] + matrix(stats::rt(80 * 50, df = 2), 80)
  set.seed(1)
  fit <- BPDQ(X, 2, 2, blockdist = "t", nstart = 3)
  expect_equal(cari(z, w, fit$row_mem, fit$col_mem), 1)
  expect_true(all(fit$params$df < 5))
})

test_that("invalid input is rejected", {
  sim <- sim_easy()
  X <- sim$data
  expect_error(BPDQ(X, 1, 3), "K must")
  expect_error(BPDQ(X, 2, 40), "L must")
  expect_error(BPDQ(X, 2.5, 3), "K must")
  expect_error(BPDQ(matrix(letters[1:20], 4), 2, 2), "numeric")
  X_na <- X
  X_na[1, 1] <- NA
  expect_error(BPDQ(X_na, 2, 3), "missing")
  expect_error(BPDQ(X, 2, 3, blockdist = "chisquare"), "non-negative")
  expect_error(BPDQ(matrix(1, 10, 10), 2, 2), "constant")
  expect_error(BPDQ(X, 2, 3, nstart = 0), "nstart")
  expect_error(BPDQ(X, 2, 3, maxit = 1.5), "maxit")
  expect_error(BPDQ(X, 2, 3, tol = -1), "tol")
  expect_error(BPDQ(X, 2, 3, blockdist = "manhattan"))
})
