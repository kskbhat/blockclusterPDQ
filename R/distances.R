# Block distances and their parameter updates -------------------------------
#
# Every distance d_kl(x_ij) = d(x_ij; theta_kl) is stored as an n x d x K x L
# array D. Parameter updates minimize (or, for scale parameters, estimate by
# weighted moments) the PDQ extremal function
#   F = sum_{ijkl} p_ik^2 p_jl^2 d_kl(x_ij) / (q_k q_l),
# where, inside one block, the factor 1/(q_k q_l) is a constant and cancels.
# `ar` = p_ik^2 (n x K) and `ac` = p_jl^2 (d x L) are the squared memberships.

.tiny <- 1e-10

# sum_{ij} ar[i,k] ac[j,l] M[i,j] for all (k,l), returned as K x L.
.blocksum <- function(ar, ac, M) crossprod(ar, M %*% ac)

# Weighted sums with an entry-specific weight array U (n x d x K x L).
.blocksum_U <- function(ar, ac, U, M = NULL) {
  K <- ncol(ar)
  L <- ncol(ac)
  out <- matrix(0, K, L)
  for (k in seq_len(K)) for (l in seq_len(L)) {
    W <- U[, , k, l]
    if (!is.null(M)) W <- W * M
    out[k, l] <- sum(ar[, k] * (W %*% ac[, l]))
  }
  out
}

.var_floor <- function(X) max(1e-6 * stats::var(as.vector(X)), 1e-8)

.supported_dist <- c("sqeuclidean", "euclidean", "sqmahalanobis",
                     "mahalanobis", "gaussianpd", "tpd", "chisquare")

# Distance arrays ------------------------------------------------------------

.dist_array <- function(X, theta, blockdist) {
  n <- nrow(X)
  d <- ncol(X)
  K <- nrow(theta$mu)
  L <- ncol(theta$mu)
  D <- array(0, dim = c(n, d, K, L))
  for (k in seq_len(K)) for (l in seq_len(L)) {
    mu <- theta$mu[k, l]
    D[, , k, l] <- switch(
      blockdist,
      sqeuclidean   = (X - mu)^2,
      euclidean     = abs(X - mu),
      sqmahalanobis = (X - mu)^2 / theta$sigma2[k, l],
      mahalanobis   = abs(X - mu) / sqrt(theta$sigma2[k, l]),
      # log(M_kl / f_kl(x)) with M_kl the density at its mode (paper eq. 17)
      gaussianpd    = 0.5 * (X - mu)^2 / theta$sigma2[k, l],
      # log(M_kl / f_kl(x)) for a scaled Student-t density
      tpd           = 0.5 * (theta$v[k, l] + 1) *
        log1p(((X - mu)^2 / theta$sigma2[k, l]) / theta$v[k, l]),
      chisquare     = abs(X - mu) / sqrt(mu),
      stop("Unknown blockdist: ", blockdist)
    )
  }
  D[!is.finite(D)] <- .Machine$double.xmax^(1 / 4)
  pmax(D, .tiny)
}

# Parameter updates ----------------------------------------------------------

.update_theta <- function(X, ar, ac, theta, D, blockdist) {
  new <- .update_theta_raw(X, ar, ac, theta, D, blockdist)
  # Empty or numerically degenerate blocks keep their previous parameters
  bad <- outer(colSums(ar), colSums(ac)) < .tiny
  for (nm in names(new)) {
    keep <- bad | !is.finite(new[[nm]])
    if (any(keep) && !is.null(theta[[nm]])) new[[nm]][keep] <- theta[[nm]][keep]
  }
  new
}

.update_theta_raw <- function(X, ar, ac, theta, D, blockdist) {
  X2 <- X^2
  S0 <- outer(colSums(ar), colSums(ac))
  vfl <- .var_floor(X)
  K <- ncol(ar)
  L <- ncol(ac)

  wmean <- function() .blocksum(ar, ac, X) / pmax(S0, .tiny)
  wvar <- function(mu) {
    m2 <- .blocksum(ar, ac, X2) / pmax(S0, .tiny)
    pmax(m2 - mu^2, vfl)
  }
  # Weiszfeld-type weights for non-squared distances: u = p^2 / d
  weiszfeld_mean <- function() {
    U <- 1 / D
    .blocksum_U(ar, ac, U, X) / pmax(.blocksum_U(ar, ac, U), .tiny)
  }

  switch(
    blockdist,
    sqeuclidean = list(mu = wmean()),
    euclidean   = list(mu = weiszfeld_mean()),
    sqmahalanobis = {
      mu <- wmean()
      list(mu = mu, sigma2 = wvar(mu))
    },
    mahalanobis = {
      mu <- weiszfeld_mean()
      sigma2 <- matrix(0, K, L)
      for (k in seq_len(K)) for (l in seq_len(L)) {
        R <- (X - mu[k, l])^2
        sigma2[k, l] <- sum(ar[, k] * (R %*% ac[, l])) / max(S0[k, l], .tiny)
      }
      list(mu = mu, sigma2 = pmax(sigma2, vfl))
    },
    gaussianpd = {
      mu <- wmean()
      list(mu = mu, sigma2 = wvar(mu))
    },
    tpd = .update_tpd(X, ar, ac, theta, S0, vfl),
    chisquare = {
      U <- 1 / D
      mu <- sqrt(.blocksum_U(ar, ac, U, X2) / pmax(.blocksum_U(ar, ac, U), .tiny))
      list(mu = pmax(mu, 1e-6))
    },
    stop("Unknown blockdist: ", blockdist)
  )
}

# Student-t block parameters (Tortora et al., 2020, extended to blocks):
# mu and sigma2 by the EM-type weighted moments with u = (v+1)/(v+delta);
# v from the t-EM digamma equation with weights p_ik^2 p_jl^2.
.update_tpd <- function(X, ar, ac, theta, S0, vfl) {
  K <- ncol(ar)
  L <- ncol(ac)
  mu <- sigma2 <- v <- matrix(0, K, L)
  for (k in seq_len(K)) for (l in seq_len(L)) {
    W <- outer(ar[, k], ac[, l])
    sw <- max(sum(W), .tiny)
    v0 <- theta$v[k, l]
    delta <- (X - theta$mu[k, l])^2 / theta$sigma2[k, l]
    u <- (v0 + 1) / (v0 + delta)
    mu[k, l] <- sum(W * u * X) / max(sum(W * u), .tiny)
    delta <- (X - mu[k, l])^2 / theta$sigma2[k, l]
    u <- (v0 + 1) / (v0 + delta)
    sigma2[k, l] <- max(sum(W * u * (X - mu[k, l])^2) / sw, vfl)
    cst <- sum(W * (log(u) - u)) / sw + digamma((v0 + 1) / 2) - log((v0 + 1) / 2)
    f <- function(nu) -digamma(nu / 2) + log(nu / 2) + 1 + cst
    lo <- 0.5
    hi <- 200
    v[k, l] <- if (f(lo) * f(hi) < 0) {
      stats::uniroot(f, c(lo, hi), tol = 1e-4)$root
    } else if (f(hi) > 0) {
      hi
    } else {
      lo
    }
  }
  list(mu = mu, sigma2 = sigma2, v = v)
}

# Starting parameters from memberships (moment estimates) --------------------
.theta_from_memberships <- function(X, pr, pc, blockdist) {
  ar <- pr^2
  ac <- pc^2
  S0 <- pmax(outer(colSums(ar), colSums(ac)), .tiny)
  mu <- .blocksum(ar, ac, X) / S0
  s2 <- pmax(.blocksum(ar, ac, X^2) / S0 - mu^2, .var_floor(X))
  th <- list(mu = mu)
  if (blockdist %in% c("sqmahalanobis", "mahalanobis", "gaussianpd", "tpd"))
    th$sigma2 <- s2
  if (blockdist == "tpd") th$v <- matrix(20, nrow(mu), ncol(mu))
  if (blockdist == "chisquare") {
    th$mu <- pmax(sqrt(.blocksum(ar, ac, X^2) / S0), 1e-6)
  }
  th
}
