#' Block probabilistic distance clustering
#'
#' Clusters the rows and the columns of a data matrix at the same time by
#' block probabilistic distance (BPD) clustering or its cluster-size adjusted
#' version (BPDQ).
#'
#' In probabilistic distance clustering the probability that an object belongs
#' to a cluster is inversely proportional to its distance from the cluster
#' (Ben-Israel and Iyigun, 2008), scaled by the cluster size in the PDQ version
#' (Iyigun and Ben-Israel, 2008). The block version measures the distance of a
#' row to a row cluster through all the blocks of that row cluster, and likewise
#' for columns. The algorithm alternates three steps until the partition no
#' longer changes:
#' \enumerate{
#'   \item row step: marginal row distances, row cluster sizes and row
#'     assignments;
#'   \item column step: the same for the columns;
#'   \item block step: the block parameters that minimize the within-block
#'     distances.
#' }
#' Rows and columns are assigned to their most probable cluster inside the
#' iterations. The membership probabilities of every row and column are
#' returned at the solution. Several starts are run and the best one is kept:
#' by the smallest extremal function for the `"sqeuclidean"` and
#' `"euclidean"` distances and for `rule = "exp"`, by the binomial
#' classification log-likelihood for `"binomial"`, and by the classification
#' log-likelihood of a Gaussian block model otherwise.
#'
#' @section Membership rules:
#' Two rules link the membership probability \eqn{p_{ik}} of row \eqn{i} in
#' row cluster \eqn{k} to its marginal distance \eqn{d_{ik}} and the cluster
#' size \eqn{q_k} (and likewise for columns):
#' \describe{
#'   \item{`rule = "pd"`}{\eqn{p_{ik} \propto q_k / d_{ik}^{\gamma}}, the
#'     power principle \eqn{p\, d^{\gamma}/q = } constant of Iyigun (2008,
#'     Sec. 3.2.8); \eqn{\gamma = 1} is PD clustering. The sizes are
#'     \eqn{q_k \propto (\sum_{i \in k} d_{ik}^{\gamma})^{1/2}}.}
#'   \item{`rule = "exp"`}{\eqn{p_{ik} \propto q_k \exp(-\gamma d_{ik})},
#'     the exponential principle of Iyigun (2008, Sec. 3.3) with cluster
#'     sizes. It follows from minimizing \eqn{\sum_{ik} p_{ik} d_{ik} +
#'     \sum_{ik} p_{ik} \log(p_{ik}/q_k)} subject to \eqn{\sum_k q_k = 1},
#'     which gives \eqn{q_k = \sum_i p_{ik}/n}, the proportion of rows in
#'     cluster \eqn{k}. The distances of `"gaussian"`, `"t"` and
#'     `"mahalanobis"` then include the normalizing term of their density
#'     (Gaussian, Student-t and Laplace), so that \eqn{d} is a negative
#'     log-density.}
#' }
#' With hard memberships and the `"pd"` size update, the extremal function at
#' the optimal sizes is \eqn{(\sum_k S_k^{1/2})^2/n}, where \eqn{S_k} is the
#' distance sum of cluster \eqn{k}; merging two clusters lowers it whenever it
#' less than doubles their distance sum, so overlapping clusters tend to
#' merge. A larger \eqn{\gamma} sharpens the distance ratios and resists
#' this. The `"exp"` rule has no such tendency, and is the safer choice for
#' overlapping blocks, blocks with different spreads, and categorical data.
#'
#' @section Semi-supervised clustering:
#' When some row or column clusters are known, give them in `row_labels` and
#' `col_labels` (cluster numbers, `NA` for unknown). The labels are used
#' throughout the fit:
#' \itemize{
#'   \item starts: the first start groups the labeled side by its labels and
#'     the other side by its profile over those groups, the second joins
#'     unlabeled objects to the nearest labeled group, and random starts
#'     are renumbered to agree with the labels before they are fixed;
#'   \item iterations: a labeled object with label indicator \eqn{r} has
#'     membership \eqn{\theta r + (1-\theta) p}, where \eqn{p} is its
#'     unsupervised membership and \eqn{\theta} = `trust`; this minimizes
#'     \eqn{(1-\theta)\sum_k d_k p_k^2 + \theta \sum_k d_k (p_k-r_k)^2}
#'     (Iyigun, 2008, Ch. 10);
#'   \item results: the returned memberships and probabilities include the
#'     labels.
#' }
#' With `trust = 1` (default) the labels are fixed, as in the semi-supervised
#' latent block models of the blockcluster package; with `trust < 1` the
#' data can overrule a label.
#'
#' @param X Numeric data matrix, or an object coercible with [as.matrix()].
#' @param K Number of row clusters (at least 2).
#' @param L Number of column clusters (at least 2).
#' @param blockdist Block distance between an entry \eqn{x} and a block with
#'   center \eqn{\mu} (and scale \eqn{\sigma}, degrees of freedom \eqn{\nu}):
#'   \describe{
#'     \item{`"sqeuclidean"`}{\eqn{(x-\mu)^2} (default).}
#'     \item{`"euclidean"`}{\eqn{|x-\mu|}; the center is the block median.}
#'     \item{`"mahalanobis"`}{\eqn{|x-\mu|/\sigma}.}
#'     \item{`"gaussian"`}{\eqn{(x-\mu)^2/(2\sigma^2)}, the Gaussian
#'       probabilistic distance of Tortora et al. (2020).}
#'     \item{`"t"`}{\eqn{\frac{\nu+1}{2}\log\{1+(x-\mu)^2/(\nu\sigma^2)\}},
#'       the Student-t probabilistic distance, with block-specific
#'       \eqn{\nu}; for heavy-tailed data.}
#'     \item{`"binomial"`}{the binomial probabilistic distance
#'       \eqn{-\log P(x-1)}, with \eqn{x - 1 \sim
#'       \mathrm{Binomial}(m-1, \pi)} in the block. For ordered categories
#'       with one peak per block.}
#'   }
#'   For `"binomial"`, `X` holds category codes \eqn{1, \ldots, m}, or
#'   factors (all columns share the same levels; ordered factors keep their
#'   order). The number of categories \eqn{m} is the largest code. This
#'   distance is bounded, and the size update of
#'   BPDQ can then let one cluster absorb the others; when the size update
#'   empties a cluster, the equal-size (BPD) solution of that start is kept,
#'   and the result reports `size_adjust = FALSE`.
#' @param size_adjust Logical. `TRUE` (default) estimates the row and column
#'   cluster sizes (BPDQ); `FALSE` keeps them equal (BPD).
#' @param rule Membership rule: `"pd"` (default; probability inversely
#'   proportional to a power of the distance) or `"exp"` (probability
#'   decaying exponentially with the distance). See *Membership rules*.
#' @param gamma Positive exponent (`"pd"`) or rate (`"exp"`) of the
#'   membership rule. Default 1. Under `"pd"` with equal sizes it changes the
#'   probabilities but not the partition.
#' @param init Starting partitions: `"kmeanspp"` (default; k-means++ seeding of
#'   the rows and of the columns) or `"kmeans"` (k-means on the rows and on the
#'   columns). Ignored when `row_mem` and `col_mem` are given.
#' @param nstart Number of starts.
#' @param maxit Maximum number of iterations of each start.
#' @param tol Relative tolerance on the change of the block centers.
#' @param std Logical. If `TRUE` (default), continuous data are centered and
#'   scaled by the overall mean and standard deviation of the matrix before
#'   fitting; the block parameters are reported on the original scale. One
#'   global transformation keeps the block structure intact. Not used with
#'   `"binomial"`.
#' @param row_mem,col_mem Optional starting row and column partitions, as label
#'   vectors or as membership matrices (one row per object). Both must be given
#'   together; a single start is then run from them.
#' @param row_labels,col_labels Optional known row and column clusters for
#'   semi-supervised clustering: whole numbers from 1 to `K` (or `L`), or a
#'   factor, with `NA` for unknown. See *Semi-supervised clustering*.
#' @param trust Reliability of the known labels, between 0 and 1. `1`
#'   (default) fixes them; smaller values let the data overrule them.
#' @param verbose Logical; report the progress of each start.
#'
#' @return An object of class `"BPDQ"`, a list with
#' \item{data}{The data matrix.}
#' \item{K, L}{Numbers of row and column clusters.}
#' \item{blockdist, size_adjust, rule, gamma}{The settings used.}
#' \item{row_labels, col_labels, trust}{The known labels and their trust
#'   (`NULL` when none were given).}
#' \item{row_mem, col_mem}{Row and column cluster labels.}
#' \item{row_prob, col_prob}{Row (n x K) and column (d x L) membership
#'   probabilities.}
#' \item{row_size, col_size}{Row and column cluster sizes.}
#' \item{params}{Block parameters on the data scale: `mu`, and `sigma2` and
#'   `df` where the distance has them (K x L matrices). For `"binomial"`,
#'   `mu` is the block mean code, `prob` the binomial probabilities and
#'   `levels` the category labels.}
#' \item{objective, objective_trace}{Extremal function at the solution and at
#'   every iteration of the selected start.}
#' \item{iterations, converged}{Iterations of the selected start and whether
#'   it converged.}
#' \item{scores}{Selection score of every start.}
#' \item{scaling}{Center and scale used by `std`.}
#' \item{call}{The call.}
#'
#' @references
#' Ben-Israel, A. and Iyigun, C. (2008). Probabilistic D-clustering.
#' \emph{Journal of Classification}, 25(1), 5--26.
#'
#' Iyigun, C. (2008). \emph{Probabilistic Distance Clustering}. PhD thesis,
#' Rutgers, The State University of New Jersey. \doi{10.7282/T3JW8F81}
#'
#' Iyigun, C. and Ben-Israel, A. (2008). Probabilistic distance clustering
#' adjusted for cluster size. \emph{Probability in the Engineering and
#' Informational Sciences}, 22(4), 603--621.
#'
#' Tortora, C., McNicholas, P. D. and Palumbo, F. (2020). A probabilistic
#' distance clustering algorithm using Gaussian and Student-t multivariate
#' density distributions. \emph{SN Computer Science}, 1, 65.
#'
#' @seealso [summary.BPDQ()] and [plot.BPDQ()] for summaries and plots,
#'   [BBPDQ()] for the Bayesian version, [cari()] to compare partitions.
#' @export
#' @examples
#' set.seed(1)
#' sim <- rblocknorm(60, 40, c(0.4, 0.6), c(0.3, 0.3, 0.4),
#'   meanmat = matrix(c(0, 3, -3, 0, 3, -3), nrow = 2)
#' )
#' fit <- BPDQ(sim$data, K = 2, L = 3, blockdist = "gaussian")
#' fit
#' cari(sim$rowclass, sim$colclass, fit$row_mem, fit$col_mem)
BPDQ <- function(X, K, L,
                 blockdist = c("sqeuclidean", "euclidean", "mahalanobis",
                               "gaussian", "t", "binomial"),
                 size_adjust = TRUE, init = c("kmeanspp", "kmeans"),
                 rule = c("pd", "exp"), gamma = 1,
                 nstart = 10, maxit = 200, tol = 1e-6, std = TRUE,
                 row_mem = NULL, col_mem = NULL,
                 row_labels = NULL, col_labels = NULL, trust = 1,
                 verbose = FALSE) {
  blockdist <- match.arg(blockdist)
  init <- match.arg(init)
  rule <- match.arg(rule)
  if (!is.numeric(gamma) || length(gamma) != 1 || !is.finite(gamma) || gamma <= 0) {
    stop("gamma must be a positive number.")
  }
  prep <- .prepare(X, K, L, blockdist, nstart, maxit, tol, std, row_mem, col_mem,
                   row_labels, col_labels, trust)
  fit <- .fit(prep$X, K, L, blockdist, isTRUE(size_adjust), init, nstart, maxit, tol,
              prep$z0, prep$w0, verbose, rule, gamma, prep$rl, prep$cl, prep$trust)
  out <- .result(fit, prep, K, L, blockdist, isTRUE(size_adjust), rule, gamma)
  out$call <- match.call()
  out
}

# Shared input checks and preprocessing for BPDQ() and BBPDQ().
.prepare <- function(X, K, L, blockdist, nstart, maxit, tol, std, row_mem, col_mem,
                     row_labels = NULL, col_labels = NULL, trust = 1) {
  categorical <- blockdist %in% .categorical
  levels <- NULL
  if (categorical) {
    cx <- .as_codes(X, blockdist)
    X <- cx$X
    levels <- cx$levels
  }
  X <- as.matrix(X)
  if (!is.numeric(X)) stop("X must be numeric.")
  storage.mode(X) <- "double"
  if (anyNA(X) || any(!is.finite(X))) stop("X contains missing or infinite values.")
  n <- nrow(X)
  d <- ncol(X)
  .check_count(K, "K", n)
  .check_count(L, "L", d)
  .check_positive_int(nstart, "nstart")
  .check_positive_int(maxit, "maxit")
  if (!is.numeric(tol) || length(tol) != 1 || tol <= 0) stop("tol must be a positive number.")
  if (stats::sd(as.vector(X)) == 0) stop("X is constant; there is nothing to cluster.")
  original <- X
  scaling <- c(center = 0, scale = 1)
  if (isTRUE(std) && !blockdist %in% .categorical) {
    scaling <- c(center = mean(X), scale = stats::sd(as.vector(X)))
    X <- (X - scaling[["center"]]) / scaling[["scale"]]
  }
  if (is.null(row_mem) != is.null(col_mem)) {
    stop("Give both row_mem and col_mem, or neither.")
  }
  z0 <- w0 <- NULL
  if (!is.null(row_mem)) {
    z0 <- .as_labels(row_mem, n, K, "row_mem")
    w0 <- .as_labels(col_mem, d, L, "col_mem")
  }
  if (!is.numeric(trust) || length(trust) != 1 || is.na(trust) || trust < 0 || trust > 1) {
    stop("trust must be a number between 0 and 1.")
  }
  rl <- .as_known(row_labels, n, K, "row_labels")
  cl <- .as_known(col_labels, d, L, "col_labels")
  if (!is.null(z0)) z0 <- .impose(z0, rl)
  if (!is.null(w0)) w0 <- .impose(w0, cl)
  list(X = X, original = original, scaling = scaling, z0 = z0, w0 = w0,
       levels = levels, rl = rl, cl = cl, trust = trust)
}

# Known labels for semi-supervised clustering: whole numbers 1 to G (or a
# factor, by level order), NA for unknown. NULL when none is known.
.as_known <- function(lab, size, G, name) {
  if (is.null(lab)) return(NULL)
  if (is.factor(lab)) lab <- as.integer(lab)
  if (!is.numeric(lab) && !all(is.na(lab))) stop(name, " must be numeric labels or a factor.")
  lab <- as.numeric(lab)
  if (length(lab) != size) stop(sprintf("%s must have length %d (NA for unknown).", name, size))
  k <- !is.na(lab)
  if (any(lab[k] != round(lab[k]) | lab[k] < 1 | lab[k] > G)) {
    stop(sprintf("%s must be whole numbers from 1 to %d, or NA.", name, G))
  }
  if (!any(k)) return(NULL)
  as.integer(lab)
}

# Category codes 1, ..., m for the binomial distance.
# Factors (or character data) share one set of levels across all columns, in
# the order of the levels of the first factor column (ordered factors keep
# their order); numeric data must already be whole numbers from 1 to m.
.as_codes <- function(X, blockdist) {
  if (is.factor(X)) X <- data.frame(X)
  if (is.data.frame(X) || is.character(X)) {
    cols <- if (is.data.frame(X)) as.list(X) else lapply(seq_len(ncol(X)), function(j) X[, j])
    isf <- vapply(cols, is.factor, logical(1))
    if (any(isf) || any(vapply(cols, is.character, logical(1)))) {
      lev <- if (any(isf)) levels(cols[[which(isf)[1]]]) else character(0)
      lev <- c(lev, setdiff(sort(unique(unlist(lapply(cols, as.character)))), lev))
      codes <- vapply(cols, function(v) match(as.character(v), lev), integer(length(cols[[1]])))
      if (!is.matrix(codes)) codes <- matrix(codes, nrow = 1)
      dimnames(codes) <- list(rownames(X), colnames(X))
      if (anyNA(codes)) stop("X contains missing values.")
      return(list(X = codes, levels = lev))
    }
    X <- as.matrix(X)
  }
  X <- as.matrix(X)
  if (!is.numeric(X)) stop("X must be numeric or a set of factors.")
  if (anyNA(X)) stop("X contains missing or infinite values.")
  if (any(X < 1) || any(X != round(X))) {
    stop(sprintf("blockdist = '%s' needs category codes 1, 2, ..., m (or factors).", blockdist))
  }
  if (max(X) < 2) stop("X has a single category; there is nothing to cluster.")
  list(X = X, levels = NULL)
}

.check_count <- function(G, name, m) {
  ok <- is.numeric(G) && length(G) == 1 && G == round(G) && G >= 2 && G < m
  if (!ok) stop(sprintf("%s must be a whole number with 2 <= %s < %d.", name, name, m))
}

.check_positive_int <- function(x, name) {
  if (!is.numeric(x) || length(x) != 1 || x < 1 || x != round(x)) {
    stop(name, " must be a positive whole number.")
  }
}

.as_labels <- function(m, size, G, name) {
  lab <- if (is.matrix(m)) {
    if (!all(dim(m) == c(size, G))) stop(sprintf("%s must be a %d x %d matrix.", name, size, G))
    max.col(m, ties.method = "first")
  } else {
    as.integer(m)
  }
  if (length(lab) != size || anyNA(lab) || any(lab < 1 | lab > G)) {
    stop(sprintf("%s must hold %d labels between 1 and %d.", name, size, G))
  }
  lab
}

# Assemble the "BPDQ" object from a fit on the (standardized) data.
.result <- function(fit, prep, K, L, blockdist, size_adjust, rule = "pd", gamma = 1) {
  X <- prep$X
  sc <- prep$scaling
  rows <- .groups(fit$z, K)
  cols <- .groups(fit$w, L)
  rl <- prep$rl
  cl <- prep$cl
  dr <- .row_dist(X, cols, .dist_w(fit$qc, rule), fit$theta, blockdist)
  dc <- .col_dist(X, rows, .dist_w(fit$qr, rule), fit$theta, blockdist)
  if (any(lengths(rows) == 0) || any(lengths(cols) == 0)) {
    warning("Some row or column clusters are empty. ",
            "Try more starts, size_adjust = FALSE, or fewer clusters.")
  }
  structure(list(
    data = prep$original, K = K, L = L,
    blockdist = blockdist, size_adjust = size_adjust && !isTRUE(fit$size_fallback),
    row_mem = fit$z, col_mem = fit$w,
    rule = rule, gamma = gamma,
    row_prob = .probs_known(dr, fit$qr, rule, gamma, rl, prep$trust),
    col_prob = .probs_known(dc, fit$qc, rule, gamma, cl, prep$trust),
    row_labels = rl, col_labels = cl, trust = prep$trust,
    row_size = fit$qr, col_size = fit$qc,
    params = .to_data_scale(fit$theta, sc, prep$levels),
    objective = fit$objective, objective_trace = fit$objective_trace,
    iterations = fit$iterations, converged = fit$converged,
    scores = fit$scores, scaling = sc
  ), class = "BPDQ")
}

.to_data_scale <- function(theta, sc, levels = NULL) {
  out <- list(mu = theta$mu * sc[["scale"]] + sc[["center"]])
  if (!is.null(theta$sigma2)) out$sigma2 <- theta$sigma2 * sc[["scale"]]^2
  if (!is.null(theta$df)) out$df <- theta$df
  if (!is.null(theta$prob)) out$prob <- theta$prob
  if (!is.null(theta$ncat)) {
    out$levels <- if (is.null(levels)) seq_len(theta$ncat) else levels
  }
  out
}
