brute <- function(X, z, w, qr, qc, theta, blockdist) {
  n <- nrow(X)
  d <- ncol(X)
  K <- nrow(theta$mu)
  L <- ncol(theta$mu)
  D <- array(0, c(n, d, K, L))
  for (k in 1:K) for (l in 1:L) {
    D[, , k, l] <- blockclusterPDQ:::.block_dist(X, k, l, theta, blockdist)
  }
  dr <- matrix(0, n, K)
  dc <- matrix(0, d, L)
  obj <- 0
  for (i in 1:n) for (k in 1:K) for (j in 1:d) dr[i, k] <- dr[i, k] + D[i, j, k, w[j]] / qc[w[j]]
  for (j in 1:d) for (l in 1:L) for (i in 1:n) dc[j, l] <- dc[j, l] + D[i, j, z[i], l] / qr[z[i]]
  for (i in 1:n) for (j in 1:d) obj <- obj + D[i, j, z[i], w[j]] / (qr[z[i]] * qc[w[j]])
  list(dr = dr, dc = dc, obj = obj)
}

test_that("marginal distances and the objective match direct sums", {
  set.seed(1)
  X <- matrix(rnorm(15 * 8), 15)
  z <- rep(1:3, 5)
  w <- rep(1:2, 4)
  theta <- list(
    mu = matrix(rnorm(6), 3), sigma2 = matrix(runif(6, 0.5, 2), 3),
    df = matrix(runif(6, 2, 10), 3)
  )
  qr <- c(4, 5, 6)
  qc <- c(3, 5)
  rows <- blockclusterPDQ:::.groups(z, 3)
  cols <- blockclusterPDQ:::.groups(w, 2)
  for (b in c("sqeuclidean", "euclidean", "mahalanobis", "gaussian", "t")) {
    ref <- brute(X, z, w, qr, qc, theta, b)
    expect_equal(blockclusterPDQ:::.row_dist(X, cols, qc, theta, b), ref$dr, info = b)
    expect_equal(blockclusterPDQ:::.col_dist(X, rows, qr, theta, b), ref$dc, info = b)
    expect_equal(blockclusterPDQ:::.objective(X, rows, cols, qr, qc, theta, b), ref$obj, info = b)
  }
})

test_that("cluster sizes sum to the number of objects and respect the floor", {
  dist <- cbind(rep(1, 10), rep(100, 10))
  lab <- c(rep(1, 9), 2)
  q <- blockclusterPDQ:::.update_q(lab, dist, 10, min_size = 0.25)
  expect_equal(sum(q), 10)
  expect_gte(min(q), 0.25 * 10 / 2 - 1e-12)
})

test_that("membership probabilities follow q / d", {
  dist <- matrix(c(1, 2, 4, 1), 2)
  q <- c(1, 2)
  p <- blockclusterPDQ:::.probs(dist, q)
  expect_equal(rowSums(p), c(1, 1))
  expect_equal(p[1, 1] / p[1, 2], (q[1] / dist[1, 1]) / (q[2] / dist[1, 2]))
})

test_that("block parameters minimize the within-block distance", {
  x <- c(1, 2, 3, 10)
  m <- blockclusterPDQ:::.chisq_center(x)
  f <- function(m) sum(abs(x - m)) / sqrt(m)
  expect_lte(f(m), min(vapply(seq(0.1, 10, by = 0.01), f, 1)) + 1e-6)
})
