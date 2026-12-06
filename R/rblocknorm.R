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

#' Generate random Poisson block data
#'
#' @inheritParams rblocknorm
#' @param lambdamat K x L matrix of block Poisson rates.
#' @return An object of class `rblockpois`: a list with `data`, `rowclass`
#'   and `colclass`.
#' @export
#' @examples
#' sim <- rblockpois(100, 100, c(0.4, 0.6), c(0.5, 0.5), matrix(c(1, 3, 2, 4), 2))
#' dim(sim$data)
rblockpois <- function(row, col, row.size, col.size, lambdamat) {
  lambdamat <- as.matrix(lambdamat)
  .check_block_dims(row.size, col.size, lambdamat, lambdamat)
  rowclass <- sample.int(length(row.size), row, replace = TRUE, prob = row.size)
  colclass <- sample.int(length(col.size), col, replace = TRUE, prob = col.size)
  data <- matrix(stats::rpois(row * col, lambdamat[rowclass, colclass, drop = FALSE]), row, col)
  structure(list(data = data, rowclass = rowclass, colclass = colclass),
            class = "rblockpois")
}

#' @rdname rblocknorm
#' @param x An object from `rblocknorm()` or `rblockpois()`.
#' @param ... Unused.
#' @export
print.rblocknorm <- function(x, ...) {
  cat(sprintf("%s: %d x %d matrix\n", class(x)[1], nrow(x$data), ncol(x$data)))
  cat("Row cluster counts:    ", tabulate(x$rowclass), "\n")
  cat("Column cluster counts: ", tabulate(x$colclass), "\n")
  invisible(x)
}

#' @rdname rblockpois
#' @export
print.rblockpois <- print.rblocknorm

.check_block_dims <- function(row.size, col.size, m1, m2) {
  bad_dims <- nrow(m1) != length(row.size) || ncol(m1) != length(col.size) ||
    !all(dim(m1) == dim(m2))
  if (bad_dims) {
    stop("Block parameter matrices must be length(row.size) x length(col.size).")
  }
}
