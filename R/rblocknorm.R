#' Generate random Gaussian block data
#'
#' Simulates a matrix whose entries are independent Gaussian with mean and
#' standard deviation given by their (row cluster, column cluster) block.
#'
#' @param row Number of rows.
#' @param col Number of columns.
#' @param row.size Row cluster proportions.
#' @param col.size Column cluster proportions.
#' @param meanmat K x L matrix of block means.
#' @param sigmamat K x L matrix of block \strong{standard deviations}
#'   (default all 1). For block variances `s`, pass `sqrt(s)`.
#'
#' @return An object of class `rblocknorm`: a list with `data`, `rowclass`
#'   and `colclass`.
#' @export
#' @examples
#' sim <- rblocknorm(100, 60, c(0.4, 0.6), c(0.3, 0.3, 0.4),
#'                   meanmat = matrix(c(0, 0, 10, -10, -10, 10), nrow = 2))
#' table(sim$rowclass)
rblocknorm <- function(row, col, row.size, col.size, meanmat, sigmamat = NULL) {
  meanmat <- as.matrix(meanmat)
  if (is.null(sigmamat)) sigmamat <- matrix(1, nrow(meanmat), ncol(meanmat))
  .check_block_dims(row.size, col.size, meanmat, sigmamat)
  rowclass <- sample.int(length(row.size), row, replace = TRUE, prob = row.size)
  colclass <- sample.int(length(col.size), col, replace = TRUE, prob = col.size)
  M <- meanmat[rowclass, colclass, drop = FALSE]
  S <- sigmamat[rowclass, colclass, drop = FALSE]
  data <- matrix(stats::rnorm(row * col, M, S), row, col)
  structure(list(data = data, rowclass = rowclass, colclass = colclass),
            class = "rblocknorm")
}

#' Generate random binomial block data
#'
#' Simulates a matrix of ordered category codes \eqn{1, \ldots, m}: the entry
#' in block (k, l) is \eqn{1 + Y} with \eqn{Y \sim \mathrm{Binomial}(m - 1,
#' \pi_{kl})}. This is the model behind `blockdist = "binomial"` in [BPDQ()].
#'
#' @inheritParams rblocknorm
#' @param probmat K x L matrix of block success probabilities \eqn{\pi_{kl}}.
#' @param m Number of categories (at least 2).
#' @return An object of class `rblockbinom`: a list with `data` (codes 1 to
#'   m), `rowclass` and `colclass`.
#' @export
#' @examples
#' sim <- rblockbinom(100, 40, c(0.5, 0.5), c(0.5, 0.5),
#'   probmat = matrix(c(0.2, 0.8, 0.6, 0.3), 2), m = 5
#' )
#' table(sim$data)
rblockbinom <- function(row, col, row.size, col.size, probmat, m) {
  probmat <- as.matrix(probmat)
  .check_block_dims(row.size, col.size, probmat, probmat)
  if (any(probmat < 0 | probmat > 1)) stop("probmat must be between 0 and 1.")
  if (!is.numeric(m) || length(m) != 1 || m < 2 || m != round(m)) {
    stop("m must be a whole number of at least 2.")
  }
  rowclass <- sample.int(length(row.size), row, replace = TRUE, prob = row.size)
  colclass <- sample.int(length(col.size), col, replace = TRUE, prob = col.size)
  P <- probmat[rowclass, colclass, drop = FALSE]
  data <- matrix(1L + stats::rbinom(row * col, m - 1, P), row, col)
  structure(list(data = data, rowclass = rowclass, colclass = colclass),
            class = "rblockbinom")
}

#' @rdname rblocknorm
#' @param x An object from `rblocknorm()`.
#' @param ... Unused.
#' @export
print.rblocknorm <- function(x, ...) {
  cat(sprintf("%s: %d x %d matrix\n", class(x)[1], nrow(x$data), ncol(x$data)))
  cat("Row cluster counts:    ", tabulate(x$rowclass), "\n")
  cat("Column cluster counts: ", tabulate(x$colclass), "\n")
  invisible(x)
}

#' @rdname rblockbinom
#' @param x An object from `rblockbinom()`.
#' @param ... Unused.
#' @export
print.rblockbinom <- print.rblocknorm

.check_block_dims <- function(row.size, col.size, m1, m2) {
  bad_dims <- nrow(m1) != length(row.size) || ncol(m1) != length(col.size) ||
    !all(dim(m1) == dim(m2))
  if (bad_dims) {
    stop("Block parameter matrices must be length(row.size) x length(col.size).")
  }
}
