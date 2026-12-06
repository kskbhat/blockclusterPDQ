# Block distances and block parameters ---------------------------------------
#
# Every block (k, l) has parameters theta_kl and a distance d_kl(x) between an
# entry x and the block. Inside the iterations memberships are hard, so every
# quantity is a sum over the entries of one block, or over the entries of one
# row (or column) restricted to one column (or row) cluster. Nothing of size
# n x d x K x L is ever stored.

.tiny <- 1e-10

.distances <- c("sqeuclidean", "euclidean", "mahalanobis", "gaussian", "t",
                "chisquare", "nominal", "ordinal", "binomial")

# Distances for category codes 1, ..., m. For these, block (k, l) keeps a
# table tab[k, l, c] = d_kl(c) of its distance to every category c, and the
# distance of an entry is a lookup in that table.
.categorical <- c("nominal", "ordinal", "binomial")

.var_floor <- function(X) max(1e-6 * stats::var(as.vector(X)), 1e-8)

# Distance of the entries x (vector or matrix) to block (k, l).
.block_dist <- function(x, k, l, theta, blockdist) {
  if (blockdist %in% .categorical) {
    out <- theta$tab[k, l, ][x]
    dim(out) <- dim(x)
    out[out < .tiny] <- .tiny
    return(out)
  }
  mu <- theta$mu[k, l]
  out <- switch(
    blockdist,
    sqeuclidean = (x - mu)^2,
    euclidean   = abs(x - mu),
    mahalanobis = abs(x - mu) / sqrt(theta$sigma2[k, l]),
    # log of the density at its mode over the density at x
    gaussian    = 0.5 * (x - mu)^2 / theta$sigma2[k, l],
    t           = 0.5 * (theta$df[k, l] + 1) *
      log1p((x - mu)^2 / (theta$df[k, l] * theta$sigma2[k, l])),
    chisquare   = abs(x - mu) / sqrt(mu)
  )
  out[out < .tiny] <- .tiny
  out
}

# Index sets of the row and column clusters.
.groups <- function(lab, G) split(seq_along(lab), factor(lab, levels = seq_len(G)))

# Marginal row distances: d_ik = sum_l (1 / q_l) sum_{j in l} d_kl(x_ij).
.row_dist <- function(X, cols, qc, theta, blockdist) {
  K <- nrow(theta$mu)
  out <- matrix(0, nrow(X), K)
  for (l in seq_along(cols)) {
    if (!length(cols[[l]])) next
    Xl <- X[, cols[[l]], drop = FALSE]
    for (k in seq_len(K)) {
      out[, k] <- out[, k] + rowSums(.block_dist(Xl, k, l, theta, blockdist)) / qc[l]
    }
  }
  out
}

# Marginal column distances: d_jl = sum_k (1 / q_k) sum_{i in k} d_kl(x_ij).
.col_dist <- function(X, rows, qr, theta, blockdist) {
  L <- ncol(theta$mu)
  out <- matrix(0, ncol(X), L)
  for (k in seq_along(rows)) {
    if (!length(rows[[k]])) next
    Xk <- X[rows[[k]], , drop = FALSE]
    for (l in seq_len(L)) {
      out[, l] <- out[, l] + colSums(.block_dist(Xk, k, l, theta, blockdist)) / qr[k]
    }
  }
  out
}

# Extremal function F = sum_kl sum_{ij in block} d_kl(x_ij) / (q_k q_l).
.objective <- function(X, rows, cols, qr, qc, theta, blockdist) {
  s <- 0
  for (k in seq_along(rows)) for (l in seq_along(cols)) {
    if (!length(rows[[k]]) || !length(cols[[l]])) next
    x <- X[rows[[k]], cols[[l]]]
    s <- s + sum(.block_dist(x, k, l, theta, blockdist)) / (qr[k] * qc[l])
  }
  s
}

# Block parameters ----------------------------------------------------------

# Moment estimates used to start: block means and variances.
.start_params <- function(X, rows, cols, blockdist, vfl) {
  K <- length(rows)
  L <- length(cols)
  mu <- s2 <- matrix(0, K, L)
  for (k in seq_len(K)) for (l in seq_len(L)) {
    x <- X[rows[[k]], cols[[l]]]
    if (!length(x)) next
    mu[k, l] <- mean(x)
    s2[k, l] <- max(mean((x - mu[k, l])^2), vfl)
  }
  s2[s2 < vfl] <- vfl
  theta <- list(mu = mu)
  if (blockdist %in% c("mahalanobis", "gaussian", "t")) theta$sigma2 <- s2
  if (blockdist == "t") theta$df <- matrix(20, K, L)
  if (blockdist == "chisquare") theta$mu <- pmax(mu, 1e-6)
  if (blockdist %in% .categorical) {
    m <- max(X)
    theta$ncat <- m
    theta$tab <- array(1, c(K, L, m))
    if (blockdist == "ordinal") theta$cumprob <- array(0, c(K, L, m - 1))
    if (blockdist == "binomial") theta$prob <- matrix(0.5, K, L)
  }
  theta
}

# Minimizers of the within-block distance sum; empty blocks keep theta.
.update_params <- function(X, rows, cols, theta, blockdist, vfl) {
  new <- theta
  for (k in seq_along(rows)) for (l in seq_along(cols)) {
    x <- X[rows[[k]], cols[[l]]]
    if (!length(x)) next
    switch(
      blockdist,
      sqeuclidean = {
        new$mu[k, l] <- mean(x)
      },
      gaussian = {
        m <- mean(x)
        new$mu[k, l] <- m
        new$sigma2[k, l] <- max(mean((x - m)^2), vfl)
      },
      euclidean = {
        new$mu[k, l] <- stats::median(x)
      },
      mahalanobis = {
        m <- stats::median(x)
        new$mu[k, l] <- m
        new$sigma2[k, l] <- max(mean((x - m)^2), vfl)
      },
      t = {
        p <- .t_step(x, theta$mu[k, l], theta$sigma2[k, l], theta$df[k, l], vfl)
        new$mu[k, l] <- p[1]
        new$sigma2[k, l] <- p[2]
        new$df[k, l] <- p[3]
      },
      chisquare = {
        new$mu[k, l] <- .chisq_center(x)
      },
      nominal = {
        p <- .cat_freq(x, theta$ncat)
        new$mu[k, l] <- which.max(p)
        new$tab[k, l, ] <- as.numeric(seq_len(theta$ncat) != which.max(p))
      },
      ordinal = {
        p <- .cat_freq(x, theta$ncat)
        Fh <- cumsum(p)[-theta$ncat]
        new$cumprob[k, l, ] <- Fh
        new$mu[k, l] <- sum(seq_len(theta$ncat) * p)
        new$tab[k, l, ] <- .rps(Fh, theta$ncat)
      },
      binomial = {
        pr <- min(max((mean(x) - 1) / (theta$ncat - 1), 1e-6), 1 - 1e-6)
        new$prob[k, l] <- pr
        new$mu[k, l] <- 1 + (theta$ncat - 1) * pr
        new$tab[k, l, ] <- -stats::dbinom(seq_len(theta$ncat) - 1, theta$ncat - 1, pr, log = TRUE)
      }
    )
  }
  new
}

# Category proportions of the entries x over the codes 1, ..., m.
.cat_freq <- function(x, m) tabulate(x, m) / length(x)

# Cumulative (ranked probability) distance of every category c to a block with
# cumulative proportions Fh = P(x <= h), h = 1, ..., m - 1:
# d(c) = sum_h (1[c <= h] - Fh)^2 / (m - 1).
.rps <- function(Fh, m) {
  vapply(seq_len(m), function(cc) sum((as.numeric(cc <= seq_len(m - 1)) - Fh)^2),
         numeric(1)) / (m - 1)
}

# Student-t block parameters (Tortora et al., 2020), by an ECME step: EM
# iterations for the center and scale with weights u = (df + 1) / (df + delta)
# at fixed df, then the df that maximizes the t log-likelihood. The outer
# iterations of the algorithm repeat the step until the block parameters
# settle.
.t_step <- function(x, mu, s2, df, vfl, maxit = 50, tol = 1e-8) {
  for (it in seq_len(maxit)) {
    old <- c(mu, s2)
    u <- (df + 1) / (df + (x - mu)^2 / s2)
    mu <- sum(u * x) / sum(u)
    s2 <- max(mean(u * (x - mu)^2), vfl)
    if (max(abs(c(mu, s2) - old) / pmax(abs(old), 1)) < tol) break
  }
  z2 <- (x - mu)^2 / s2
  n <- length(z2)
  # t log-likelihood in log(df), up to a constant
  loglik <- function(lnu) {
    nu <- exp(lnu)
    n * (lgamma((nu + 1) / 2) - lgamma(nu / 2) - 0.5 * log(nu)) -
      (nu + 1) / 2 * sum(log1p(z2 / nu))
  }
  df <- exp(stats::optimize(loglik, log(c(0.5, 200)), maximum = TRUE, tol = 1e-4)$maximum)
  c(mu, s2, df)
}

# Center minimizing sum |x - m| / sqrt(m) over m > 0.
.chisq_center <- function(x) {
  hi <- max(x)
  if (hi <= 0) return(1e-6)
  stats::optimize(function(m) sum(abs(x - m)) / sqrt(m), c(1e-6, hi), tol = 1e-10)$minimum
}
