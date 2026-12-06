# Estimation engine -----------------------------------------------------------
#
# Notation:
#   z (n), w (d)   row and column cluster labels
#   qr (K), qc (L) row and column cluster sizes (sum to n and d under PDQ,
#                  all equal to 1 under PD)
#   theta          block parameters (mu, and sigma2 / df where relevant)

# Cluster sizes. Rule "pd": q_g proportional to sqrt(sum_{i in g} d_ig^gamma),
# summing to m, with every size kept at least `min_size * m / G`. Rule "exp":
# q_g = n_g / m, the proportion of objects in cluster g.
.update_q <- function(lab, dist, m, min_size, rule = "pd", gamma = 1) {
  G <- ncol(dist)
  if (rule == "exp") return(pmax(tabulate(lab, G), 1e-3) / m)
  s <- sqrt(vapply(seq_len(G), function(g) sum(dist[lab == g, g]^gamma), numeric(1)))
  q <- pmax(s / max(sum(s), .tiny), 1e-6)
  q <- m * q / sum(q)
  if (min_size > 0) {
    fl <- min_size * m / G
    for (it in seq_len(G)) {
      low <- q < fl
      if (!any(low)) break
      q[low] <- fl
      q[!low] <- (m - sum(q[low])) * q[!low] / sum(q[!low])
    }
  }
  q
}

# Log membership weights: log q_g - gamma log d_ig (rule "pd", p proportional
# to q / d^gamma) or log q_g - gamma d_ig (rule "exp", p proportional to
# q exp(-gamma d)).
.log_weights <- function(dist, q, rule = "pd", gamma = 1) {
  ld <- if (rule == "exp") gamma * dist else gamma * log(pmax(dist, .tiny))
  sweep(-ld, 2, log(q), "+")
}

# Hard assignment: the cluster with the largest membership weight.
.assign <- function(dist, q, rule = "pd", gamma = 1) {
  max.col(.log_weights(dist, q, rule, gamma), ties.method = "first")
}

# Membership probabilities.
.probs <- function(dist, q, rule = "pd", gamma = 1) {
  lp <- .log_weights(dist, q, rule, gamma)
  lp <- lp - apply(lp, 1, max)
  p <- exp(lp)
  p / rowSums(p)
}

.start_sizes <- function(lab, G, m, size_adjust, rule = "pd") {
  if (!size_adjust) return(rep(if (rule == "exp") 1 / G else 1, G))
  q <- pmax(tabulate(lab, G), 1e-3)
  if (rule == "exp") q / sum(q) else m * q / sum(q)
}

# Column (row) cluster weights in the marginal row (column) distances: 1 / q
# under rule "pd", plain sums under rule "exp".
.dist_w <- function(q, rule) if (rule == "exp") rep(1, length(q)) else q

# Alternating algorithm from starting labels: row step, column step, block
# parameter step. Stops when the partition no longer changes and the block
# centers change by less than `tol` (relative), or after `maxit` iterations.
.run <- function(X, z, w, K, L, blockdist, size_adjust, maxit, tol, vfl,
                 rule = "pd", gamma = 1) {
  n <- nrow(X)
  d <- ncol(X)
  min_size <- if (size_adjust) 0.25 else 0
  rows <- .groups(z, K)
  cols <- .groups(w, L)
  qr <- .start_sizes(z, K, n, size_adjust, rule)
  qc <- .start_sizes(w, L, d, size_adjust, rule)
  theta <- .start_params(X, rows, cols, blockdist, vfl)
  if (blockdist != "t") theta <- .update_params(X, rows, cols, theta, blockdist, vfl)
  if (rule == "exp") theta$offset <- .log_norm(theta, blockdist)
  trace <- numeric(maxit)
  converged <- FALSE
  it <- 0
  for (it in seq_len(maxit)) {
    dr <- .row_dist(X, cols, .dist_w(qc, rule), theta, blockdist)
    if (size_adjust) qr <- .update_q(z, dr, n, min_size, rule, gamma)
    z_new <- .assign(dr, qr, rule, gamma)
    rows <- .groups(z_new, K)
    dc <- .col_dist(X, rows, .dist_w(qr, rule), theta, blockdist)
    if (size_adjust) qc <- .update_q(w, dc, d, min_size, rule, gamma)
    w_new <- .assign(dc, qc, rule, gamma)
    cols <- .groups(w_new, L)
    if (size_adjust && rule == "exp") {
      qr <- .update_q(z_new, dr, n, 0, rule)
      qc <- .update_q(w_new, dc, d, 0, rule)
    }
    theta_new <- .update_params(X, rows, cols, theta, blockdist, vfl)
    if (rule == "exp") theta_new$offset <- .log_norm(theta_new, blockdist)
    trace[it] <- .objective(X, rows, cols, qr, qc, theta_new, blockdist, rule, gamma)
    stable <- identical(z_new, z) && identical(w_new, w) &&
      sum(abs(theta_new$mu - theta$mu)) <= tol * max(sum(abs(theta$mu)), 1e-8)
    z <- z_new
    w <- w_new
    theta <- theta_new
    if (stable) {
      converged <- TRUE
      break
    }
  }
  list(z = z, w = w, qr = qr, qc = qc, theta = theta,
       objective = trace[it], objective_trace = trace[seq_len(it)],
       iterations = it, converged = converged)
}

# Starting labels -------------------------------------------------------------

# k-means++ seeding (Arthur and Vassilvitskii, 2007): G spread-out rows of M
# are drawn as prototypes and every row joins its nearest prototype.
.seed_labels <- function(M, G) {
  m <- nrow(M)
  tM <- t(M)
  sqd <- function(i) colSums((tM - M[i, ])^2)
  for (a in 1:10) {
    idx <- sample.int(m, 1)
    dmin <- sqd(idx)
    for (g in seq_len(G - 1)) {
      pr <- if (sum(dmin) > 0) dmin / sum(dmin) else NULL
      idx <- c(idx, sample.int(m, 1, prob = pr))
      dmin <- pmin(dmin, sqd(idx[g + 1]))
    }
    dd <- vapply(idx, sqd, numeric(m))
    z <- max.col(-dd, ties.method = "first")
    if (length(unique(z)) == G) return(z)
  }
  sample(rep_len(seq_len(G), m))
}

.start_labels <- function(X, K, L, init) {
  if (init == "kmeans") {
    z <- stats::kmeans(X, K, iter.max = 50)$cluster
    w <- stats::kmeans(t(X), L, iter.max = 50)$cluster
  } else {
    z <- .seed_labels(X, K)
    w <- .seed_labels(t(X), L)
  }
  list(z = z, w = w)
}

# Selection among starts ------------------------------------------------------

# Classification log-likelihood of the partition, including the log mixing
# proportions: Gaussian blocks with block-specific variances, or for the t
# distance, Student-t blocks with the fitted centers, scales and degrees of
# freedom (so that isolating an outlier is not rewarded).
.class_loglik <- function(X, fit, K, L, blockdist, vfl) {
  nk <- tabulate(fit$z, K)
  dl <- tabulate(fit$w, L)
  ll <- sum(nk * log(nk / nrow(X))) + sum(dl * log(dl / ncol(X)))
  rows <- .groups(fit$z, K)
  cols <- .groups(fit$w, L)
  th <- fit$theta
  for (k in seq_len(K)) for (l in seq_len(L)) {
    x <- X[rows[[k]], cols[[l]]]
    if (blockdist == "binomial") {
      ll <- ll - sum(.block_dist(x, k, l, th, blockdist))
    } else if (blockdist == "t") {
      nu <- th$df[k, l]
      s2 <- th$sigma2[k, l]
      ll <- ll + length(x) * (lgamma((nu + 1) / 2) - lgamma(nu / 2) -
                                0.5 * log(nu * pi * s2)) -
        (nu + 1) / 2 * sum(log1p((x - th$mu[k, l])^2 / (nu * s2)))
    } else {
      s2 <- max(mean((x - mean(x))^2), vfl)
      ll <- ll - 0.5 * length(x) * (log(2 * pi * s2) + 1)
    }
  }
  ll
}

.has_empty <- function(fit, K, L) {
  anyNA(match(seq_len(K), fit$z)) || anyNA(match(seq_len(L), fit$w))
}

.score <- function(X, fit, K, L, blockdist, vfl, rule = "pd") {
  if (.has_empty(fit, K, L)) return(-Inf)
  if (rule == "exp" || blockdist %in% c("sqeuclidean", "euclidean")) {
    -fit$objective
  } else {
    .class_loglik(X, fit, K, L, blockdist, vfl)
  }
}

# Multi-start fit. Every start is first run with equal cluster sizes until
# the partition settles and, for PDQ, then continued with the size update; this
# avoids drifting into the size-driven collapse that PDQ updates can produce
# from a poor start. Starts are drawn until `nstart` of them end with every row
# and column cluster non-empty (at most 5 * nstart draws); the best of these
# is kept. A start that empties a cluster is discarded rather than repaired,
# since a repaired cluster of one or two objects scores spuriously well.
.fit <- function(X, K, L, blockdist, size_adjust, init, nstart, maxit, tol,
                 z0 = NULL, w0 = NULL, verbose = FALSE, rule = "pd", gamma = 1) {
  vfl <- .var_floor(X)
  max_draws <- if (is.null(z0)) 5 * nstart else 1
  best <- NULL
  best_score <- -Inf
  scores <- numeric(0)
  for (s in seq_len(max_draws)) {
    lab <- if (is.null(z0)) .start_labels(X, K, L, init) else list(z = z0, w = w0)
    fit <- .run(X, lab$z, lab$w, K, L, blockdist, FALSE, maxit, tol, vfl, rule, gamma)
    if (size_adjust) {
      stage1 <- fit
      fit <- .run(X, fit$z, fit$w, K, L, blockdist, TRUE, maxit, tol, vfl, rule, gamma)
      fit$objective_trace <- c(stage1$objective_trace, fit$objective_trace)
      fit$iterations <- stage1$iterations + fit$iterations
      # If the size update empties a cluster that the equal-size stage kept,
      # keep the equal-size solution for this start.
      if (.has_empty(fit, K, L) && !.has_empty(stage1, K, L)) {
        stage1$size_fallback <- TRUE
        fit <- stage1
      }
    }
    sc <- .score(X, fit, K, L, blockdist, vfl, rule)
    if (verbose) {
      message(sprintf("start %d: %d iterations, score %.6g", s, fit$iterations, sc))
    }
    if (is.finite(sc)) scores <- c(scores, sc)
    if (is.null(best) || sc > best_score) {
      best <- fit
      best_score <- sc
    }
    if (length(scores) == nstart) break
  }
  best$scores <- scores
  best$draws <- s
  best
}
