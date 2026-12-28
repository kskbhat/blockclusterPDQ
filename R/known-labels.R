# Known row and column clusters --------------------------------------------------
#
# For an object with known cluster r (as a 0-1 vector) and trust t the
# membership is t r + (1 - t) p, where p is the membership without the label.
# It minimizes (1 - t) sum_g d_g p_g^2 + t sum_g d_g (p_g - r_g)^2.

.use_labels <- function(P, lab, trust) {
  i <- which(!is.na(lab))
  if (length(i)) {
    P[i, ] <- trust * .label_matrix(lab[i], ncol(P)) + (1 - trust) * P[i, , drop = FALSE]
  }
  P
}

# Labeled objects take their label. The clusters of z are first renumbered to
# agree best with the labels.
.impose <- function(z, lab) {
  i <- which(!is.na(lab))
  if (!length(i)) return(z)
  G <- max(z, lab, na.rm = TRUE)
  tab <- table(factor(z[i], seq_len(G)), factor(lab[i], seq_len(G)))
  new <- integer(G)
  for (g in seq_len(G)) {
    m <- which(tab == max(tab), arr.ind = TRUE)[1, ]
    new[m[1]] <- m[2]
    tab[m[1], ] <- -1
    tab[, m[2]] <- -1
  }
  z <- new[z]
  z[i] <- lab[i]
  z
}

# Unlabeled rows of M join the nearest labeled group, when every cluster has a
# labeled row.
.nearest_group <- function(M, lab, G, z) {
  i <- which(!is.na(lab))
  if (!all(seq_len(G) %in% lab[i])) return(z)
  centers <- rowsum(M[i, , drop = FALSE], lab[i]) / as.vector(table(lab[i]))
  z <- max.col(-.sq_dist(M, centers), ties.method = "first")
  z[i] <- lab[i]
  z
}

# Rows of M grouped by their means over the column groups w.
.profile_start <- function(M, w, G) {
  .seed_labels(t(rowsum(t(M), w) / as.vector(table(w))), G)
}

# Starts that use the labels. Start 1: the labeled side by its labels and the
# other side by its profile over those groups. Start 2: every unlabeled row
# and column joins the nearest labeled group. Later starts are left as drawn.
.labeled_start <- function(X, lab, s, set) {
  rl <- set$rl
  cl <- set$cl
  if ((is.null(rl) && is.null(cl)) || s > 2) return(lab)
  if (!is.null(rl)) lab$z <- .nearest_group(X, rl, set$K, .impose(lab$z, rl))
  if (!is.null(cl)) lab$w <- .nearest_group(t(X), cl, set$L, .impose(lab$w, cl))
  if (s == 1 && is.null(rl)) lab$z <- .profile_start(X, lab$w, set$K)
  if (s == 1 && is.null(cl)) lab$w <- .profile_start(t(X), lab$z, set$L)
  lab
}
