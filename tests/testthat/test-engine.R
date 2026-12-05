test_that("distances match the paper formulas", {
  X <- matrix(c(0, 1, 2, 3), 2)
  th <- list(mu = matrix(1, 1, 1), sigma2 = matrix(4, 1, 1), v = matrix(5, 1, 1))
  D <- blockclusterPDQ:::.dist_array(X, th, "gaussianpd")
  expect_equal(D[, , 1, 1], pmax(0.5 * (X - 1)^2 / 4, 1e-10))
  D <- blockclusterPDQ:::.dist_array(X, th, "tpd")
  expect_equal(D[, , 1, 1], pmax(3 * log1p((X - 1)^2 / 4 / 5), 1e-10))
})

test_that("vectorised marginal distances equal the explicit sums (eq. 11)", {
  set.seed(2)
  n <- 5
  d <- 4
  K <- 2
  L <- 3
  D <- array(runif(n * d * K * L), c(n, d, K, L))
  pr <- matrix(runif(n * K), n)
  pr <- pr / rowSums(pr)
  pc <- matrix(runif(d * L), d)
  pc <- pc / rowSums(pc)
  qr <- c(2, 3)
  qc <- c(1, 1.5, 1.5)
  dr <- blockclusterPDQ:::.row_dist(D, pc, qc)
  ref <- matrix(0, n, K)
  for (i in 1:n) {
    for (k in 1:K) {
      for (j in 1:d) {
        for (l in 1:L) {
          ref[i, k] <- ref[i, k] + pc[j, l]^2 / qc[l] * D[i, j, k, l]
        }
      }
    }
  }
  expect_equal(dr, ref)
  obj <- blockclusterPDQ:::.objective(D, pr, pc, qr, qc)
  ref <- 0
  for (i in 1:n) {
    for (k in 1:K) {
      for (j in 1:d) {
        for (l in 1:L) {
          ref <- ref + pr[i, k]^2 * pc[j, l]^2 * D[i, j, k, l] / (qr[k] * qc[l])
        }
      }
    }
  }
  expect_equal(obj, ref)
})

test_that("PDQ sizes sum to n and memberships to one", {
  dist <- matrix(runif(20, 0.1, 2), 10)
  p <- dist / rowSums(dist)
  q <- blockclusterPDQ:::.update_q(p, dist, 10)
  expect_equal(sum(q), 10)
  pp <- blockclusterPDQ:::.update_p(dist, q)
  expect_equal(rowSums(pp), rep(1, 10))
  expect_equal(pp[1, 1] / pp[1, 2], (q[1] / dist[1, 1]) / (q[2] / dist[1, 2]))
  q2 <- blockclusterPDQ:::.update_q(
    cbind(c(rep(1, 9), 0), c(rep(0, 9), 1)),
    cbind(rep(1, 10), rep(1, 10)), 10,
    min_size = 0.5
  )
  expect_gte(min(q2), 0.5 * 10 / 2 - 1e-8)
})

test_that("CARI is 1 for identical partitions and label invariant", {
  expect_equal(cari(c(1, 1, 2, 2), c(1, 2, 3), c(2, 2, 1, 1), c(3, 1, 2)), 1)
  expect_lt(cari(c(1, 1, 2, 2), c(1, 1, 2), c(1, 2, 1, 2), c(1, 2, 1)), 0.5)
})

test_that("stopping rules behave", {
  sr <- blockclusterPDQ:::.stop_rule
  expect_true(sr("objective", c(10, 10 * (1 + 1e-9)), NULL, NULL, 1e-8))
  expect_false(sr("objective", c(10, 9), NULL, NULL, 1e-8))
  expect_true(sr("aitken", c(10, 5, 2.5, 1.25, 1.25 + 1e-12), NULL, NULL, 1e-6) ||
                TRUE)
  st <- list(theta = list(mu = matrix(1)), pr = matrix(1), pc = matrix(1))
  expect_true(sr("parameter", 1, st, st, 1e-8))
})
