dists <- c("gaussian", "t", "sqeuclidean", "sqmahalanobis")

test_that("every distance recovers well separated blocks", {
  sim <- sim_easy()
  for (b in dists) for (m in c("fuzzy", "hard")) for (r in c("pd", "exp")) {
    set.seed(1)
    fit <- BPDQ(sim$data, 2, 3, blockdist = b, membership = m, rule = r, nstart = 2)
    info <- paste(b, m, r)
    expect_equal(agree(sim, fit), 1, info = info)
    expect_true(fit$converged, info = info)
    expect_false(fit$collapsed, info = info)
  }
})

test_that("BPD clustering and every initialization work", {
  sim <- sim_easy()
  for (i in c("pdq", "kmeanspp", "kmeans")) {
    set.seed(1)
    fit <- BPDQ(sim$data, 2, 3, size_adjust = FALSE, init = i, nstart = 2)
    expect_equal(agree(sim, fit), 1, info = i)
    expect_equal(fit$row_size, c(1, 1))
  }
})

test_that("the components of the result are consistent", {
  sim <- sim_easy()
  dimnames(sim$data) <- list(paste0("r", 1:60), paste0("c", 1:40))
  for (m in c("fuzzy", "hard")) {
    set.seed(1)
    fit <- BPDQ(sim$data, 2, 3, membership = m, nstart = 2)
    expect_s3_class(fit, "BPDQ")
    expect_equal(dim(fit$row_dist), c(60, 2))
    expect_equal(dim(fit$col_dist), c(40, 3))
    expect_equal(unname(rowSums(fit$row_prob)), rep(1, 60))
    expect_equal(unname(rowSums(fit$col_prob)), rep(1, 40))
    expect_equal(max.col(fit$row_prob), fit$row_mem)
    expect_equal(max.col(fit$col_prob), fit$col_mem)
    expect_equal(rownames(fit$row_prob), rownames(sim$data))
    expect_equal(rownames(fit$col_prob), colnames(sim$data))
    expect_equal(sum(fit$row_size), 60)
    expect_equal(sum(fit$col_size), 40)
    expect_identical(fit$data, sim$data)
    expect_named(fit$params, c("mu", "sigma2"))
    expect_length(fit$objective_trace, fit$iterations)
    expect_gt(fit$jdf, 0)
  }
})

test_that("the total JDF is the average over the blocks", {
  sim <- sim_easy()
  set.seed(1)
  fit <- BPDQ(sim$data, 2, 3, std = FALSE, nstart = 1)
  D <- .block_dist(sim$data, fit$params, "gaussian")
  total <- 0
  for (k in 1:2) for (l in 1:3) {
    total <- total + sum(outer(fit$row_prob[, k], fit$col_prob[, l]) * D[[k + (l - 1) * 2]]) /
      (fit$row_size[k] * fit$col_size[l])
  }
  expect_equal(fit$jdf, total / 6)
})

test_that("block parameters are on the scale of the data", {
  sim <- sim_easy()
  set.seed(1)
  fit <- BPDQ(sim$data * 10 + 100, 2, 3, nstart = 2)
  truth <- matrix(c(-2, 2, 0, -2, 2, 0), nrow = 2) * 10 + 100
  expect_equal(fit$params$mu, match_truth(sim, fit, truth), tolerance = 0.05)
  expect_equal(fit$params$sigma2, matrix(49, 2, 3), tolerance = 0.3)
})

test_that("the same seed gives the same result", {
  sim <- sim_easy()
  set.seed(9)
  a <- BPDQ(sim$data, 2, 3, nstart = 2)
  set.seed(9)
  b <- BPDQ(sim$data, 2, 3, nstart = 2)
  expect_identical(a[names(a) != "call"], b[names(b) != "call"])
})

test_that("starting partitions can be given", {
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
  fit <- BPDQ(X, 2, 2, blockdist = "t", membership = "hard", nstart = 2)
  expect_equal(cari(z, w, fit$row_mem, fit$col_mem), 1)
  expect_true(all(fit$params$df < 5))
})

test_that("Block Cluster Collapse is reported", {
  set.seed(1)
  X <- matrix(rnorm(30 * 20), 30)
  expect_warning(
    fit <- BPDQ(X, 3, 3, blockdist = "sqeuclidean", membership = "fuzzy", tol = 1e-8, nstart = 1),
    "Block Cluster Collapse"
  )
  expect_true(fit$collapsed)
  expect_length(fit$scores, 0)
  expect_output(print(fit), "Block Cluster Collapse")
  Y <- rbind(matrix(0, 10, 6), matrix(5, 10, 6)) + matrix(rep(c(0, 0, 0, 1, 1, 1), each = 20), 20)
  expect_warning(BPDQ(Y, 3, 2, nstart = 1, std = FALSE), "Collapse")
  expect_message(
    suppressWarnings(BPDQ(Y, 3, 2, nstart = 1, std = FALSE, verbose = TRUE)), "collapsed"
  )
})

test_that("the corrections avoid Block Cluster Collapse for large variances", {
  mu <- rbind(c(-0.5, -2.5, 3), c(2.5, 0.5, -3), c(-3.5, 3.5, 0))
  set.seed(9001)
  sim <- rblocknorm(100, 100, c(0.4, 0.4, 0.2), c(0.3, 0.3, 0.4), mu, 8)
  set.seed(1)
  expect_gt(agree(sim, BPDQ(sim$data, 3, 3, nstart = 5)), 0.85)
  expect_gt(agree(sim, BPDQ(sim$data, 3, 3, rule = "exp", nstart = 5)), 0.85)
  expect_gt(agree(sim, BPDQ(sim$data, 3, 3, rule = "exp", membership = "fuzzy", nstart = 5)), 0.85)
  fuzzy <- suppressWarnings(BPDQ(sim$data, 3, 3, membership = "fuzzy", nstart = 2))
  expect_lt(agree(sim, fuzzy), 0.5)
})

test_that("the equal-size solution is kept when the size update empties a cluster", {
  set.seed(21)
  mu <- rbind(c(-0.5, -2.5, 3), c(2.5, 0.5, -3), c(-3.5, 3.5, 0))
  sim <- rblocknorm(100, 60, c(0.4, 0.4, 0.2), c(0.3, 0.3, 0.4), mu, sqrt(64))
  set.seed(1)
  fit <- BPDQ(sim$data, 3, 3, blockdist = "sqeuclidean", membership = "hard", nstart = 5)
  expect_false(fit$size_adjust)
  expect_gt(agree(sim, fit), 0.8)
})

test_that("progress is reported with verbose = TRUE", {
  expect_message(BPDQ(sim_easy()$data, 2, 3, nstart = 1, verbose = TRUE), "start 1")
})

test_that("starting partitions have no empty cluster", {
  set.seed(1)
  expect_setequal(.seed_labels(matrix(1, 6, 2), 3), 1:3)
  M <- rbind(matrix(0, 5, 2), matrix(9, 5, 2))
  expect_setequal(.pdq_labels(M, 2), 1:2)
  expect_setequal(.pdq_labels(matrix(1, 6, 2), 3), 1:3)
  expect_setequal(.pdq_labels(matrix(rnorm(400), 8), 4), 1:4)
})

test_that("invalid input is rejected", {
  X <- sim_easy()$data
  expect_error(BPDQ(X, 1, 3), "K must")
  expect_error(BPDQ(X, 2, 40), "L must")
  expect_error(BPDQ(X, 2.5, 3), "K must")
  expect_error(BPDQ(matrix(letters[1:20], 4), 2, 2), "numeric")
  X_na <- X
  X_na[1, 1] <- NA
  expect_error(BPDQ(X_na, 2, 3), "missing")
  expect_error(BPDQ(matrix(1, 10, 10), 2, 2), "constant")
  expect_error(BPDQ(X, 2, 3, nstart = 0), "nstart")
  expect_error(BPDQ(X, 2, 3, maxit = 1.5), "maxit")
  expect_error(BPDQ(X, 2, 3, tol = -1), "tol")
  expect_error(BPDQ(X, 2, 3, gamma = 0), "gamma")
  expect_error(BPDQ(X, 2, 3, blockdist = "manhattan"))
  expect_error(BPDQ(X, 2, 3, rule = "other"))
})
