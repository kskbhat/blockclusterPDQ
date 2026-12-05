# Core BPDQ engine (vectorized) ---------------------------------------------
#
# Notation follows the paper:
#   pr = p_k.(x_i.)  (n x K)   row memberships
#   pc = p_.l(x_.j)  (d x L)   column memberships
#   qr = q_k.        (K)       row cluster sizes  (sum to n under PDQ)
#   qc = q_.l        (L)       column cluster sizes (sum to d under PDQ)
#   D  = d_kl(x_ij)  (n x d x K x L)

# Marginal distances (paper eq. 11a, 11b)
.row_dist <- function(D, pc, qc) {
  n <- dim(D)[1]
  K <- dim(D)[3]
  L <- dim(D)[4]
  b <- sweep(pc^2, 2, qc, "/")
  out <- matrix(0, n, K)
  for (k in seq_len(K)) for (l in seq_len(L)) out[, k] <- out[, k] + D[, , k, l] %*% b[, l]
  pmax(out, .tiny)
}

.col_dist <- function(D, pr, qr) {
  d <- dim(D)[2]
  K <- dim(D)[3]
  L <- dim(D)[4]
  a <- sweep(pr^2, 2, qr, "/")
  out <- matrix(0, d, L)
  for (k in seq_len(K)) for (l in seq_len(L)) out[, l] <- out[, l] + crossprod(D[, , k, l], a[, k])
  pmax(out, .tiny)
}

# Cluster sizes (paper eq. 12b, 12d), with an optional lower bound that keeps
# every cluster at least `min_size * m / G` (anti-collapse); sums to m.
.update_q <- function(p, dist, m, min_size = 0) {
  s <- sqrt(colSums(p^2 * dist))
  q <- m * pmax(s / sum(s), 1e-6)
  q <- m * q / sum(q)
  if (min_size > 0) {
    G <- length(q)
    fl <- min_size * m / G
    for (it in 1:20) {
      low <- q < fl
      if (!any(low)) break
      q[low] <- fl
      free <- m - sum(q[low])
      q[!low] <- free * q[!low] / sum(q[!low])
    }
  }
  q
}

# Memberships (paper eq. 12a, 12c): p proportional to q / dist
.update_p <- function(dist, q, gamma = 1) {
  lnum <- gamma * (sweep(-log(dist), 2, log(q), "+"))
  lnum <- lnum - apply(lnum, 1, max)
  num <- exp(lnum)
  num / rowSums(num)
}

.harden <- function(p) {
  out <- matrix(0, nrow(p), ncol(p))
  out[cbind(seq_len(nrow(p)), max.col(p, ties.method = "first"))] <- 1
  out
}

# Extremal function F (paper eq. 10)
.objective <- function(D, pr, pc, qr, qc) {
  a <- sweep(pr^2, 2, qr, "/")
  b <- sweep(pc^2, 2, qc, "/")
  K <- dim(D)[3]
  L <- dim(D)[4]
  s <- 0
  for (k in seq_len(K)) for (l in seq_len(L)) s <- s + sum(a[, k] * (D[, , k, l] %*% b[, l]))
  s
}

# Joint distance function summed over entries (paper eq. 8):
# D(x_ij) = 1 / sum_kl q_k q_l / d_kl(x_ij)
.jdf <- function(D, qr, qc) {
  K <- dim(D)[3]
  L <- dim(D)[4]
  s <- 0
  for (k in seq_len(K)) for (l in seq_len(L)) s <- s + qr[k] * qc[l] / D[, , k, l]
  sum(1 / s)
}

# One sweep of Algorithm 1 (rows, then columns), memberships only.
.sweep_memberships <- function(st, ctrl) {
  n <- nrow(st$pr)
  d <- nrow(st$pc)
  dr <- .row_dist(st$D, st$pc, st$qc)
  if (ctrl$pdtype == "pdq") st$qr <- .update_q(st$pr, dr, n, ctrl$min_size)
  st$pr <- .update_p(dr, st$qr, ctrl$gamma %||% 1)
  if (ctrl$assign == "classify") st$pr <- .harden(st$pr)
  dc <- .col_dist(st$D, st$pr, st$qr)
  if (ctrl$pdtype == "pdq") st$qc <- .update_q(st$pc, dc, d, ctrl$min_size)
  st$pc <- .update_p(dc, st$qc, ctrl$gamma %||% 1)
  if (ctrl$assign == "classify") st$pc <- .harden(st$pc)
  st$dr <- dr
  st$dc <- dc
  st
}

# Full iteration: memberships, then parameters, then distances.
.iterate <- function(st, X, ctrl) {
  st <- .sweep_memberships(st, ctrl)
  st$theta <- .update_theta(X, st$pr^2, st$pc^2, st$theta, st$D, ctrl$blockdist)
  st$D <- .dist_array(X, st$theta, ctrl$blockdist)
  st
}

.new_state <- function(X, pr, pc, ctrl, theta = NULL) {
  K <- ncol(pr)
  L <- ncol(pc)
  if (ctrl$assign == "classify") {
    pr <- .harden(pr)
    pc <- .harden(pc)
  }
  if (ctrl$pdtype == "pdq") {
    qr <- pmax(colSums(pr), 1e-3)
    qr <- nrow(pr) * qr / sum(qr)
    qc <- pmax(colSums(pc), 1e-3)
    qc <- nrow(pc) * qc / sum(qc)
  } else {
    qr <- rep(1, K)
    qc <- rep(1, L)
  }
  if (is.null(theta)) theta <- .theta_from_memberships(X, pr, pc, ctrl$blockdist)
  st <- list(pr = pr, pc = pc, qr = qr, qc = qc, theta = theta)
  st$D <- .dist_array(X, theta, ctrl$blockdist)
  st
}

# Degenerate partition: an empty row/column cluster (hard labels), or a block
# whose effective size is below `minsize` entries (as in blockcluster).
.is_degenerate <- function(st, minsize = 1) {
  K <- ncol(st$pr)
  L <- ncol(st$pc)
  if (length(unique(max.col(st$pr, "first"))) < K) return(TRUE)
  if (length(unique(max.col(st$pc, "first"))) < L) return(TRUE)
  any(outer(colSums(st$pr), colSums(st$pc)) < minsize)
}

# Run the alternating algorithm from a state until a stopping rule fires.
.run_bpdq <- function(st, X, ctrl, maxit, eps) {
  crit <- numeric(0)
  obj <- numeric(0)
  converged <- FALSE
  it <- 0
  prev <- st
  for (it in seq_len(maxit)) {
    prev <- st
    st <- .iterate(st, X, ctrl)
    if (any(!is.finite(st$D)) || any(!is.finite(st$pr)) || any(!is.finite(st$pc))) {
      st <- prev
      break
    }
    obj[it] <- .objective(st$D, st$pr, st$pc, st$qr, st$qc)
    crit[it] <- if (ctrl$stopcriteria == "jdf") .jdf(st$D, st$qr, st$qc) else obj[it]
    if (.stop_rule(ctrl$stopcriteria, crit, st, prev, eps)) {
      converged <- TRUE
      break
    }
  }
  st$objective_trace <- obj
  st$criterion_trace <- crit
  st$iterations <- it
  st$converged <- converged
  st$objective <- .objective(st$D, st$pr, st$pc, st$qr, st$qc)
  st$jdf <- .jdf(st$D, st$qr, st$qc)
  st
}
