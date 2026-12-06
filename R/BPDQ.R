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
#' by the smallest extremal function for the `"sqeuclidean"`, `"euclidean"`
#' and `"chisquare"` distances, and by the classification log-likelihood of a
#' Gaussian block model otherwise.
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
#'     \item{`"chisquare"`}{\eqn{|x-\mu|/\sqrt{\mu}}, for non-negative
#'       counts.}
#'   }
#' @param size_adjust Logical. `TRUE` (default) estimates the row and column
#'   cluster sizes (BPDQ); `FALSE` keeps them equal (BPD), which is more
#'   reliable when the blocks overlap heavily.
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
#'   `"chisquare"`.
#' @param row_mem,col_mem Optional starting row and column partitions, as label
#'   vectors or as membership matrices (one row per object). Both must be given
#'   together; a single start is then run from them.
#' @param verbose Logical; report the progress of each start.
#'
#' @return An object of class `"BPDQ"`, a list with
#' \item{data}{The data matrix.}
#' \item{K, L}{Numbers of row and column clusters.}
#' \item{blockdist, size_adjust}{The settings used.}
#' \item{row_mem, col_mem}{Row and column cluster labels.}
#' \item{row_prob, col_prob}{Row (n x K) and column (d x L) membership
#'   probabilities.}
#' \item{row_size, col_size}{Row and column cluster sizes.}
#' \item{params}{Block parameters on the data scale: `mu`, and `sigma2` and
#'   `df` where the distance has them (K x L matrices).}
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
                               "gaussian", "t", "chisquare"),
                 size_adjust = TRUE, init = c("kmeanspp", "kmeans"),
                 nstart = 10, maxit = 200, tol = 1e-6, std = TRUE,
                 row_mem = NULL, col_mem = NULL, verbose = FALSE) {
  blockdist <- match.arg(blockdist)
  init <- match.arg(init)
  prep <- .prepare(X, K, L, blockdist, nstart, maxit, tol, std, row_mem, col_mem)
  fit <- .fit(prep$X, K, L, blockdist, isTRUE(size_adjust), init, nstart, maxit, tol,
              prep$z0, prep$w0, verbose)
  out <- .result(fit, prep, K, L, blockdist, isTRUE(size_adjust))
  out$call <- match.call()
  out
}

# Shared input checks and preprocessing for BPDQ() and BBPDQ().
.prepare <- function(X, K, L, blockdist, nstart, maxit, tol, std, row_mem, col_mem) {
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
  if (blockdist == "chisquare" && any(X < 0)) {
    stop("blockdist = 'chisquare' needs non-negative data.")
  }
  if (stats::sd(as.vector(X)) == 0) stop("X is constant; there is nothing to cluster.")
  original <- X
  scaling <- c(center = 0, scale = 1)
  if (isTRUE(std) && blockdist != "chisquare") {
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
  list(X = X, original = original, scaling = scaling, z0 = z0, w0 = w0)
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
.result <- function(fit, prep, K, L, blockdist, size_adjust) {
  X <- prep$X
  sc <- prep$scaling
  rows <- .groups(fit$z, K)
  cols <- .groups(fit$w, L)
  dr <- .row_dist(X, cols, fit$qc, fit$theta, blockdist)
  dc <- .col_dist(X, rows, fit$qr, fit$theta, blockdist)
  if (any(lengths(rows) == 0) || any(lengths(cols) == 0)) {
    warning("Some row or column clusters are empty. ",
            "Try more starts, size_adjust = FALSE, or fewer clusters.")
  }
  structure(list(
    data = prep$original, K = K, L = L,
    blockdist = blockdist, size_adjust = size_adjust,
    row_mem = fit$z, col_mem = fit$w,
    row_prob = .probs(dr, fit$qr), col_prob = .probs(dc, fit$qc),
    row_size = fit$qr, col_size = fit$qc,
    params = .to_data_scale(fit$theta, sc),
    objective = fit$objective, objective_trace = fit$objective_trace,
    iterations = fit$iterations, converged = fit$converged,
    scores = fit$scores, scaling = sc
  ), class = "BPDQ")
}

.to_data_scale <- function(theta, sc) {
  out <- list(mu = theta$mu * sc[["scale"]] + sc[["center"]])
  if (!is.null(theta$sigma2)) out$sigma2 <- theta$sigma2 * sc[["scale"]]^2
  if (!is.null(theta$df)) out$df <- theta$df
  out
}
