# The updates are compared with the equations of the paper written as direct
# sums over i, j, k and l.
direct <- function(X, P, R, qr, qc, theta, dens) {
  n <- nrow(X)
  d <- ncol(X)
  K <- ncol(P)
  L <- ncol(R)
  D <- array(0, c(n, d, K, L))
  for (i in 1:n) for (j in 1:d) {
    f <- matrix(0, K, L)
    for (k in 1:K) for (l in 1:L) f[k, l] <- dens(X[i, j], k, l, theta)
    D[i, j, , ] <- log(max(f)) - log(f)
  }
  dr <- matrix(0, n, K)
  dc <- matrix(0, d, L)
  F <- 0
  for (i in 1:n) for (j in 1:d) for (k in 1:K) for (l in 1:L) {
    dr[i, k] <- dr[i, k] + R[j, l]^2 / qc[l] * D[i, j, k, l]
    dc[j, l] <- dc[j, l] + P[i, k]^2 / qr[k] * D[i, j, k, l]
    F <- F + P[i, k]^2 * R[j, l]^2 * D[i, j, k, l] / (qr[k] * qc[l])
  }
  list(D = D, dr = dr, dc = dc, F = F)
}

test_that("distances, marginal distances and extremal function follow the paper", {
  set.seed(1)
  X <- matrix(rnorm(12 * 7), 12)
  P <- prop.table(matrix(runif(36), 12), 1)
  R <- prop.table(matrix(runif(14), 7), 1)
  qr <- c(3, 4, 5)
  qc <- c(3, 4)
  theta <- list(mu = matrix(rnorm(6), 3), sigma2 = matrix(runif(6, 0.5, 2), 3),
                df = matrix(runif(6, 2, 10), 3))
  dens <- list(
    gaussian = function(x, k, l, th) stats::dnorm(x, th$mu[k, l], sqrt(th$sigma2[k, l])),
    t = function(x, k, l, th) {
      s <- sqrt(th$sigma2[k, l])
      stats::dt((x - th$mu[k, l]) / s, th$df[k, l]) / s
    }
  )
  for (b in names(dens)) {
    ref <- direct(X, P, R, qr, qc, theta, dens[[b]])
    D <- .block_dist(X, theta, b)
    expect_equal(D[[5]], ref$D[, , 2, 2], info = b)
    expect_true(all(unlist(D) >= 0), info = b)
    expect_equal(.row_dist(D, .dist_weight(R, qc, "pd"), 3), ref$dr, info = b)
    expect_equal(.col_dist(D, .dist_weight(P, qr, "pd"), 2), ref$dc, info = b)
    expect_equal(.extremal(D, P, R, qr, qc), ref$F, info = b)
  }
})

test_that("squared distances and the exponential distances are as defined", {
  X <- matrix(c(1, 2, 3, 4), 2)
  theta <- list(mu = matrix(c(0, 1, 2, 3), 2), sigma2 = matrix(c(1, 2, 3, 4), 2))
  expect_equal(.block_dist(X, theta, "sqeuclidean")[[2]], (X - 1)^2)
  expect_equal(.block_dist(X, theta, "sqmahalanobis")[[3]], (X - 2)^2 / 3)
  expect_equal(.block_dist(X, theta, "sqmahalanobis", "exp")[[3]],
               -2 * matrix(stats::dnorm(X, 2, sqrt(3), log = TRUE), 2))
  expect_equal(.block_dist(X, theta, "gaussian", "exp")[[4]],
               -matrix(stats::dnorm(X, 3, 2, log = TRUE), 2))
})

test_that("cluster sizes and membership probabilities follow the paper", {
  P <- rbind(c(0.2, 0.8), c(0.6, 0.4), c(0.5, 0.5))
  dist <- rbind(c(1, 2), c(4, 1), c(2, 3))
  s <- sqrt(colSums(P^2 * dist))
  expect_equal(.update_size(P, dist), 3 * s / sum(s))
  expect_equal(.update_size(P, dist, "exp"), colMeans(P))
  q <- c(1, 2)
  p <- .update_prob(dist, q)
  expect_equal(p[2, ], (q / dist[2, ]) / sum(q / dist[2, ]))
  p <- .update_prob(dist, q, "pd", 2)
  expect_equal(p[2, ], (q / dist[2, ]^2) / sum(q / dist[2, ]^2))
  p <- .update_prob(dist, q, "exp", 0.5)
  expect_equal(p[2, ], q * exp(-0.5 * dist[2, ]) / sum(q * exp(-0.5 * dist[2, ])))
})

test_that("Gaussian block parameters are the weighted mean and variance", {
  set.seed(2)
  X <- matrix(rnorm(48), 8)
  P <- prop.table(matrix(runif(16), 8), 1)
  R <- prop.table(matrix(runif(12), 6), 1)
  th <- .update_params(X, P, R, list(), "gaussian", "pd", 1e-8)
  w <- outer(P[, 2]^2, R[, 1]^2)
  mu <- sum(w * X) / sum(w)
  expect_equal(th$mu[2, 1], mu)
  expect_equal(th$sigma2[2, 1], sum(w * (X - mu)^2) / sum(w))
})

test_that("the t degrees of freedom solve the digamma equation", {
  set.seed(3)
  X <- matrix(stats::rt(40 * 30, 4), 40)
  P <- prop.table(matrix(runif(80), 40), 1)
  R <- prop.table(matrix(runif(60), 30), 1)
  th <- .update_params(X, P, R, list(), "t", "pd", 1e-8)
  th <- .update_params(X, P, R, th, "t", "pd", 1e-8)
  v <- th$df[1, 2]
  w <- outer(P[, 1]^2, R[, 2]^2)
  delta <- (X - th$mu[1, 2])^2 / th$sigma2[1, 2]
  g <- -digamma((v + 1) / 2) + digamma(v / 2) + 1 / v + log(1 + delta / v) -
    (v + 1) / v^2 * delta / (1 + delta / v)
  expect_equal(sum(w * g) / sum(w), 0, tolerance = 1e-4)
})

test_that("the Gaussian distance with one's own maximum is half the squared Mahalanobis", {
  X <- matrix(rnorm(20), 5)
  theta <- list(mu = matrix(0.3), sigma2 = matrix(2))
  own <- stats::dnorm(0.3, 0.3, sqrt(2), log = TRUE) - stats::dnorm(X, 0.3, sqrt(2), log = TRUE)
  expect_equal(matrix(own, 5), .block_dist(X, theta, "sqmahalanobis")[[1]] / 2)
})

test_that("the exponential extremal function never increases", {
  sim <- sim_easy(2)
  noisy <- sim$data + matrix(rnorm(2400, sd = 2), 60)
  for (b in c("gaussian", "t", "sqeuclidean", "sqmahalanobis")) {
    for (m in c("fuzzy", "hard")) {
      fit <- suppressWarnings(
        BPDQ(noisy, 2, 3, blockdist = b, membership = m, rule = "exp", tol = 1e-6,
             row_mem = rep(1:2, 30), col_mem = rep_len(1:3, 40))
      )
      expect_true(all(diff(fit$objective_trace) < 1e-6), info = paste(b, m))
    }
  }
})
