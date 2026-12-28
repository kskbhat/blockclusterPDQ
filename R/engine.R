# BPDQ algorithm ---------------------------------------------------------------
#
# Notation, as in Bhat Kapu and Kiruthika (2025):
#   P (n x K), R (d x L)   membership probabilities of the rows and columns
#   qr (K), qc (L)         row and column cluster sizes
#   theta                  block parameters
#   D                      block distances, see .block_dist()

# Weight of a membership probability in the extremal function: p^2 under rule
# "pd" and p under rule "exp".
.weight <- function(P, rule) if (rule == "exp") P else P^2

# Weights of the columns (rows) in the marginal row (column) distances. Rule
# "pd" divides by the cluster size.
.dist_weight <- function(P, q, rule) {
  if (rule == "exp") P else sweep(P^2, 2, q, "/")
}

# Cluster sizes. Rule "pd": q_k = m sqrt(S_k) / sum_a sqrt(S_a) with
# S_k = sum_i p_ik^2 d_ik^gamma. Rule "exp": the mean membership probability.
.update_size <- function(P, dist, rule = "pd", gamma = 1) {
  if (rule == "exp") return(pmax(colMeans(P), 1e-10))
  s <- sqrt(colSums(P^2 * pmax(dist, 0)^gamma))
  s <- pmax(s, max(s, .tiny) * 1e-8)
  nrow(P) * s / sum(s)
}

# Membership probabilities: proportional to q / d^gamma (rule "pd") or to
# q exp(-gamma d) (rule "exp").
.update_prob <- function(dist, q, rule = "pd", gamma = 1) {
  if (rule == "pd") {
    dist[dist < .tiny] <- .tiny
    dist <- log(dist)
  }
  lw <- rep(log(q), each = nrow(dist)) - gamma * dist
  largest <- lw[cbind(seq_len(nrow(lw)), .labels(lw))]
  p <- exp(lw - largest)
  p / rowSums(p)
}

.labels <- function(P) max.col(P, ties.method = "first")

# 0-1 membership matrix of a label vector.
.label_matrix <- function(lab, G) {
  R <- matrix(0, length(lab), G)
  R[cbind(seq_along(lab), lab)] <- 1
  R
}

.harden <- function(P) .label_matrix(.labels(P), ncol(P))

# Extremal function. Rule "pd":
# sum_ijkl p_ik^2 p_jl^2 d_kl(x_ij) / (q_k q_l). Rule "exp":
# gamma sum_ijkl p_ik p_jl d_kl(x_ij) + sum_ik p_ik ln(p_ik / q_k) +
# sum_jl p_jl ln(p_jl / q_l).
.extremal <- function(D, P, R, qr, qc, rule = "pd", gamma = 1) {
  dr <- .row_dist(D, .dist_weight(R, qc, rule), ncol(P))
  if (rule == "exp") {
    entropy <- function(P, q) {
      i <- P > 0
      sum((P * (log(P) - rep(log(q), each = nrow(P))))[i])
    }
    return(gamma * sum(P * dr) + entropy(P, qr) + entropy(R, qc))
  }
  sum(sweep(P^2, 2, qr, "/") * dr)
}

# Sizes at the start: the cluster counts, or equal sizes (1 under rule "pd",
# 1 / G under rule "exp") when the sizes are not adjusted.
.start_size <- function(P, size_adjust, rule) {
  G <- ncol(P)
  if (!size_adjust) return(rep(if (rule == "exp") 1 / G else 1, G))
  q <- pmax(colSums(P), 1e-3)
  if (rule == "exp") q / sum(q) else nrow(P) * q / sum(q)
}

# The algorithm from starting memberships P and R. Every iteration updates the
# marginal row distances, row sizes and row memberships, then the same for the
# columns, then the block parameters and block distances. It stops when the
# extremal function changes by less than tol (with hard memberships, also only
# when the partition no longer changes).
.run <- function(X, P, R, set, size_adjust = set$size_adjust) {
  K <- ncol(P)
  L <- ncol(R)
  rule <- set$rule
  gamma <- set$gamma
  hard <- set$membership == "hard"
  member <- function(dist, q, lab) {
    p <- .use_labels(.update_prob(dist, q, rule, gamma), lab, set$trust)
    if (hard) .harden(p) else p
  }
  qr <- .start_size(P, size_adjust, rule)
  qc <- .start_size(R, size_adjust, rule)
  theta <- .update_params(X, P, R, list(levels = set$levels), set$blockdist, rule, set$vfl)
  D <- .block_dist(X, theta, set$blockdist, rule)
  old <- .extremal(D, P, R, qr, qc, rule, gamma)
  trace <- numeric(set$maxit)
  converged <- FALSE
  for (it in seq_len(set$maxit)) {
    P_old <- P
    R_old <- R
    dr <- .row_dist(D, .dist_weight(R, qc, rule), K)
    if (size_adjust && rule == "pd") qr <- .update_size(P, dr, rule, gamma)
    P <- member(dr, qr, set$rl)
    if (size_adjust && rule == "exp") qr <- .update_size(P, dr, rule)
    dc <- .col_dist(D, .dist_weight(P, qr, rule), L)
    if (size_adjust && rule == "pd") qc <- .update_size(R, dc, rule, gamma)
    R <- member(dc, qc, set$cl)
    if (size_adjust && rule == "exp") qc <- .update_size(R, dc, rule)
    theta <- .update_params(X, P, R, theta, set$blockdist, rule, set$vfl)
    D <- .block_dist(X, theta, set$blockdist, rule)
    trace[it] <- .extremal(D, P, R, qr, qc, rule, gamma)
    stable <- !hard || (identical(P, P_old) && identical(R, R_old))
    if (stable && abs(trace[it] - old) < set$tol) {
      converged <- TRUE
      break
    }
    old <- trace[it]
  }
  list(P = P, R = R, z = .labels(P), w = .labels(R), qr = qr, qc = qc,
       theta = theta, D = D, size_adjust = size_adjust,
       objective = trace[it], objective_trace = trace[seq_len(it)],
       iterations = it, converged = converged)
}

# Block Cluster Collapse: an empty row or column cluster, or two row (column)
# clusters with the same block centers.
.collapsed <- function(fit, scale) {
  same <- function(M) min(stats::dist(M, method = "maximum")) < 1e-3 * scale
  .has_empty(fit) || same(fit$theta$mu) || same(t(fit$theta$mu))
}

.has_empty <- function(fit) {
  length(unique(fit$z)) < ncol(fit$P) || length(unique(fit$w)) < ncol(fit$R)
}

# Score of a start: minus the extremal function under rule "exp", otherwise
# the classification log-likelihood of the partition under the block model of
# the distance (common variance for the squared Euclidean distance).
.score <- function(X, fit, set) {
  if (set$rule == "exp") return(-fit$objective)
  Z <- .label_matrix(fit$z, ncol(fit$P))
  W <- .label_matrix(fit$w, ncol(fit$R))
  N <- outer(colSums(Z), colSums(W))
  prop <- sum(colSums(Z) * log(colMeans(Z))) + sum(colSums(W) * log(colMeans(W)))
  mu <- crossprod(Z, X %*% W) / N
  ss <- pmax(crossprod(Z, X^2 %*% W) - N * mu^2, 0)
  ll <- switch(
    set$blockdist,
    sqeuclidean = -length(X) / 2 * log(max(sum(ss) / length(X), set$vfl)),
    sqmahalanobis = ,
    gaussian = -sum(N / 2 * log(pmax(ss / N, set$vfl))),
    t = ,
    binomial = {
      nld <- .neg_log_density(X, fit$theta, set$blockdist)
      -sum(Z * .row_dist(nld, W, ncol(Z)))
    }
  )
  ll + prop
}

# One start from the labels z and w. The algorithm with hard memberships is
# run first with equal sizes and then with the size update. If the size
# update empties a cluster, the equal-size (BPD) solution is kept. With fuzzy
# memberships the hard partition is the starting partition; a partition given
# by the user (improve = FALSE) is used as it is.
.one_start <- function(X, z, w, set, improve = TRUE) {
  P <- .label_matrix(z, set$K)
  R <- .label_matrix(w, set$L)
  fuzzy <- set$membership == "fuzzy"
  if (improve || !fuzzy) {
    hard <- utils::modifyList(set, list(membership = "hard"))
    fit <- .run(X, P, R, hard, size_adjust = FALSE)
    if (set$size_adjust && !.has_empty(fit)) {
      sized <- .run(X, fit$P, fit$R, hard)
      if (!.has_empty(sized)) fit <- sized
    }
    if (!fuzzy) return(fit)
    P <- fit$P
    R <- fit$R
  }
  .run(X, P, R, set)
}

# Several starts; the start with the best score is kept. A start that ends in
# Block Cluster Collapse is drawn again, up to 3 * nstart starts in all, and
# is kept only when every start collapses.
.fit <- function(X, set, z0 = NULL, w0 = NULL) {
  scale <- stats::sd(as.vector(X))
  given <- !is.null(z0)
  best <- NULL
  scores <- numeric(0)
  for (s in seq_len(if (given) 1 else 3 * set$nstart)) {
    lab <- if (given) {
      list(z = z0, w = w0)
    } else {
      .labeled_start(X, .start_labels(X, set$K, set$L, set$init), s, set)
    }
    fit <- .one_start(X, .impose(lab$z, set$rl), .impose(lab$w, set$cl), set, !given)
    fit$collapsed <- .collapsed(fit, scale)
    fit$score <- if (.has_empty(fit)) -Inf else .score(X, fit, set)
    if (set$verbose) {
      message(sprintf("start %d: %d iterations, score %.6g%s", s, fit$iterations, fit$score,
                      if (fit$collapsed) " (collapsed)" else ""))
    }
    if (!fit$collapsed) scores <- c(scores, fit$score)
    better <- is.null(best) || (best$collapsed && !fit$collapsed) ||
      (best$collapsed == fit$collapsed && fit$score > best$score)
    if (better) best <- fit
    if (length(scores) == set$nstart) break
  }
  best$scores <- scores
  best
}

# Starting partitions ----------------------------------------------------------

.start_labels <- function(X, K, L, init) {
  f <- switch(init, pdq = .pdq_labels, kmeanspp = .seed_labels, kmeans = .kmeans_labels)
  list(z = f(X, K), w = f(t(X), L))
}

.kmeans_labels <- function(M, G) stats::kmeans(M, G, iter.max = 50)$cluster

.sq_dist <- function(M, centers) {
  tM <- t(M)
  vapply(seq_len(nrow(centers)), function(g) colSums((tM - centers[g, ])^2), numeric(nrow(M)))
}

# k-means++ seeding: rows of M far from each other are drawn as centers.
.seed_centers <- function(M, G) {
  idx <- sample.int(nrow(M), 1)
  low <- .sq_dist(M, M[idx, , drop = FALSE])[, 1]
  for (g in seq_len(G - 1)) {
    i <- sample.int(nrow(M), 1, prob = if (sum(low) > 0) low else NULL)
    idx <- c(idx, i)
    low <- pmin(low, .sq_dist(M, M[i, , drop = FALSE])[, 1])
  }
  M[idx, , drop = FALSE]
}

.seed_labels <- function(M, G) {
  for (a in 1:10) {
    z <- max.col(-.sq_dist(M, .seed_centers(M, G)), ties.method = "first")
    if (length(unique(z)) == G) return(z)
  }
  sample(rep_len(seq_len(G), nrow(M)))
}

# One-way PDQ clustering of the rows of M with the Euclidean distance.
# k-means++ seeding is used when a cluster comes out empty.
.pdq_labels <- function(M, G, maxit = 100) {
  centers <- .seed_centers(M, G)
  q <- rep(nrow(M) / G, G)
  for (it in seq_len(maxit)) {
    dist <- pmax(sqrt(.sq_dist(M, centers)), 1e-8)
    P <- .update_prob(dist, q)
    q <- .update_size(P, dist)
    U <- P^2 / dist
    new <- crossprod(U, M) / colSums(U)
    done <- max(abs(new - centers)) < 1e-4 * stats::sd(as.vector(M))
    centers <- new
    if (done) break
  }
  z <- .labels(P)
  if (length(unique(z)) == G) z else .seed_labels(M, G)
}
