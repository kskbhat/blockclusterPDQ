# Block distances and block parameters ----------------------------------------
#
# Blocks are numbered g = k + (l - 1) K, the order in which R stores a K x L
# matrix. A block distance is held as a list with one n x d matrix per block.

.tiny <- 1e-12

# Distances of the form ln{M(x) / f(x; theta_kl)}
.probabilistic <- c("gaussian", "t", "binomial")

# Distances for category codes 1, ..., m
.categorical <- "binomial"

.var_floor <- function(X) max(1e-6 * stats::var(as.vector(X)), 1e-10)

# -ln f(x_ij; theta_kl) for the probabilistic distances. For the squared
# distances the distance itself is returned.
.neg_log_density <- function(X, theta, blockdist) {
  lapply(seq_along(theta$mu), function(g) {
    switch(
      blockdist,
      sqeuclidean = (X - theta$mu[g])^2,
      sqmahalanobis = (X - theta$mu[g])^2 / theta$sigma2[g],
      gaussian = 0.5 * log(2 * pi * theta$sigma2[g]) +
        (X - theta$mu[g])^2 / (2 * theta$sigma2[g]),
      t = {
        v <- theta$df[g]
        s2 <- theta$sigma2[g]
        lgamma(v / 2) - lgamma((v + 1) / 2) + 0.5 * log(pi * v * s2) +
          (v + 1) / 2 * log1p((X - theta$mu[g])^2 / (v * s2))
      },
      binomial = {
        m <- length(theta$levels) - 1
        matrix(-stats::dbinom(0:m, m, theta$prob[g], log = TRUE)[X], nrow(X))
      }
    )
  })
}

# Block distances d_kl(x_ij). Under rule "pd" the probabilistic distances are
# ln M(x_ij) - ln f(x_ij; theta_kl), where M(x_ij) is the maximum density of
# x_ij over all the blocks. Under rule "exp" M(x_ij) cancels from the
# memberships, so -ln f(x_ij; theta_kl) is used directly. The squared
# Mahalanobis distance then needs the term ln(2 pi sigma2_kl).
.block_dist <- function(X, theta, blockdist, rule = "pd") {
  D <- .neg_log_density(X, theta, blockdist)
  if (rule == "exp") {
    if (blockdist == "sqmahalanobis") {
      D <- Map(function(a, s2) a + log(2 * pi * s2), D, theta$sigma2)
    }
    return(D)
  }
  if (blockdist %in% .probabilistic) {
    lowest <- D[[1]]
    for (a in D[-1]) {
      i <- a < lowest
      lowest[i] <- a[i]
    }
    D <- lapply(D, function(a) a - lowest)
  }
  D
}

# Marginal row distances d_k.(x_i.) = sum_l sum_j B_jl d_kl(x_ij), where
# B_jl = p_.l(x_.j)^2 / q_.l (or p_.l(x_.j) under rule "exp").
.row_dist <- function(D, B, K) {
  L <- ncol(B)
  out <- matrix(0, nrow(D[[1]]), K)
  for (l in seq_len(L)) for (k in seq_len(K)) {
    out[, k] <- out[, k] + D[[k + (l - 1) * K]] %*% B[, l]
  }
  out
}

# Marginal column distances d_.l(x_.j) = sum_k sum_i A_ik d_kl(x_ij).
.col_dist <- function(D, A, L) {
  K <- ncol(A)
  out <- matrix(0, ncol(D[[1]]), L)
  for (l in seq_len(L)) for (k in seq_len(K)) {
    out[, l] <- out[, l] + crossprod(D[[k + (l - 1) * K]], A[, k])
  }
  out
}

# Block parameters: weighted estimates with weights
# p_k.(x_i.)^2 p_.l(x_.j)^2 (or p_k.(x_i.) p_.l(x_.j) under rule "exp").
# A block with no weight keeps its earlier parameters.
.update_params <- function(X, P, R, theta, blockdist, rule, vfl) {
  A <- .weight(P, rule)
  B <- .weight(R, rule)
  W <- outer(colSums(A), colSums(B))
  ok <- W > .tiny
  if (blockdist == "t" && !is.null(theta$df)) {
    return(.update_t(X, A, B, W, ok, theta, vfl))
  }
  mu <- crossprod(A, X %*% B) / W
  if (is.null(theta$mu)) theta$mu <- matrix(mean(X), ncol(P), ncol(R))
  theta$mu[ok] <- mu[ok]
  if (blockdist %in% c("sqmahalanobis", "gaussian", "t")) {
    s2 <- crossprod(A, X^2 %*% B) / W - mu^2
    if (is.null(theta$sigma2)) theta$sigma2 <- matrix(stats::var(as.vector(X)), ncol(P), ncol(R))
    theta$sigma2[ok] <- pmax(s2[ok], vfl)
  }
  if (blockdist == "t") theta$df <- matrix(20, ncol(P), ncol(R))
  if (blockdist == "binomial") {
    m <- length(theta$levels) - 1
    theta$prob <- pmin(pmax((theta$mu - 1) / m, 1e-6), 1 - 1e-6)
  }
  theta
}

# Student-t block parameters: center and scale with the weights
# w = (v + 1) / (v + delta), then the degrees of freedom v that solve the
# digamma equation, found as the maximum of the weighted t log-likelihood.
.update_t <- function(X, A, B, W, ok, theta, vfl) {
  for (l in seq_len(ncol(B))) for (k in seq_len(ncol(A))) {
    if (!ok[k, l]) next
    i <- which(A[, k] > 0)
    j <- which(B[, l] > 0)
    a <- A[i, k]
    b <- B[j, l]
    x <- X[i, j, drop = FALSE]
    v <- theta$df[k, l]
    w <- (v + 1) / (v + (x - theta$mu[k, l])^2 / theta$sigma2[k, l]) * tcrossprod(a, b)
    mu <- sum(w * x) / sum(w)
    s2 <- max(sum(w * (x - mu)^2) / W[k, l], vfl)
    delta <- (x - mu)^2 / s2
    loglik <- function(lv) {
      v <- exp(lv)
      W[k, l] * (lgamma((v + 1) / 2) - lgamma(v / 2) - 0.5 * log(v)) -
        (v + 1) / 2 * sum(a * (log1p(delta / v) %*% b))
    }
    theta$mu[k, l] <- mu
    theta$sigma2[k, l] <- s2
    theta$df[k, l] <- exp(stats::optimize(loglik, log(c(0.5, 200)), maximum = TRUE,
                                          tol = 1e-3)$maximum)
  }
  theta
}
