#' Simulate Gaussian block data
#'
#' Generates a data matrix from Gaussian blocks. The entries of block cluster
#' \eqn{(k, l)} are independent with mean `meanmat[k, l]` and standard deviation
#' `sigmamat[k, l]`.
#'
#' @param row,col Numbers of rows and columns.
#' @param row.size,col.size Proportions of the row clusters and of the column
#'   clusters.
#' @param meanmat A \eqn{K \times L} matrix of the block means.
#' @param sigmamat A \eqn{K \times L} matrix of the block standard deviations, or
#'   a single number for all the blocks. Default is 1. For block variances
#'   \eqn{s}, give \eqn{\sqrt{s}}.
#' @return An object of class `"rblocknorm"`, which is a list with `data` (the
#'   data matrix), `rowclass` and `colclass` (the true row and column
#'   clusters).
#' @seealso [rblockbinom()] for ordered categories.
#' @export
#' @examples
#' sim <- rblocknorm(100, 60, c(0.4, 0.6), c(0.3, 0.3, 0.4),
#'   meanmat = matrix(c(0, 0, 10, -10, -10, 10), nrow = 2)
#' )
#' sim
rblocknorm <- function(row, col, row.size, col.size, meanmat, sigmamat = 1) {
  meanmat <- as.matrix(meanmat)
  if (length(sigmamat) == 1) sigmamat <- matrix(sigmamat, nrow(meanmat), ncol(meanmat))
  cl <- .rblock_classes(row, col, row.size, col.size, meanmat, sigmamat)
  if (any(sigmamat < 0)) stop("sigmamat must not be negative.")
  data <- matrix(stats::rnorm(row * col, meanmat[cl$z, cl$w], sigmamat[cl$z, cl$w]), row, col)
  structure(list(data = data, rowclass = cl$z, colclass = cl$w), class = "rblocknorm")
}

#' Simulate binomial block data
#'
#' Generates a data matrix of ordered categories \eqn{1, \ldots, m}. The
#' entries of block cluster \eqn{(k, l)} are \eqn{1 + Y}, where \eqn{Y} is
#' binomial with \eqn{m - 1} trials and success probability `probmat[k, l]`.
#'
#' @inheritParams rblocknorm
#' @param probmat A \eqn{K \times L} matrix of the block success probabilities.
#' @param m Number of categories (at least 2).
#' @return An object of class `"rblockbinom"`, which is a list with `data` (the
#'   data matrix), `rowclass` and `colclass` (the true row and column
#'   clusters).
#' @seealso [rblocknorm()] for Gaussian blocks.
#' @export
#' @examples
#' sim <- rblockbinom(100, 40, c(0.5, 0.5), c(0.5, 0.5),
#'   probmat = matrix(c(0.2, 0.8, 0.6, 0.3), 2), m = 5
#' )
#' table(sim$data)
rblockbinom <- function(row, col, row.size, col.size, probmat, m) {
  probmat <- as.matrix(probmat)
  if (any(probmat < 0 | probmat > 1)) stop("probmat must be between 0 and 1.")
  .check_count(m, "m")
  if (m < 2) stop("m must be at least 2.")
  cl <- .rblock_classes(row, col, row.size, col.size, probmat, probmat)
  data <- matrix(1L + stats::rbinom(row * col, m - 1, probmat[cl$z, cl$w]), row, col)
  structure(list(data = data, rowclass = cl$z, colclass = cl$w), class = "rblockbinom")
}

.rblock_classes <- function(row, col, row.size, col.size, m1, m2) {
  if (!all(dim(m1) == c(length(row.size), length(col.size))) || !all(dim(m1) == dim(m2))) {
    stop("The block parameters must be length(row.size) x length(col.size) matrices.")
  }
  list(z = sample.int(length(row.size), row, replace = TRUE, prob = row.size),
       w = sample.int(length(col.size), col, replace = TRUE, prob = col.size))
}

#' @rdname rblocknorm
#' @param x An object from `rblocknorm()`.
#' @param ... Not used.
#' @export
print.rblocknorm <- function(x, ...) {
  cat(sprintf("Simulated block data: %d rows, %d columns\n", nrow(x$data), ncol(x$data)))
  cat("Row cluster sizes:    ", tabulate(x$rowclass), "\n")
  cat("Column cluster sizes: ", tabulate(x$colclass), "\n")
  invisible(x)
}

#' @rdname rblockbinom
#' @param x An object from `rblockbinom()`.
#' @param ... Not used.
#' @export
print.rblockbinom <- print.rblocknorm
