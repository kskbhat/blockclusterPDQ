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

#' Generate random categorical block data
#'
#' Simulates a matrix of category codes \eqn{1, \ldots, m} whose entries are
#' independent draws from the category distribution of their (row cluster,
#' column cluster) block. Use it for nominal or ordinal (Likert-type) data.
#'
#' @inheritParams rblocknorm
#' @param probs Array of block category probabilities with dimensions
#'   K x L x m: `probs[k, l, ]` is the distribution of the categories in
#'   block (k, l).
#' @return An object of class `rblockcat`: a list with `data` (codes 1 to m),
#'   `rowclass` and `colclass`.
#' @export
#' @examples
#' probs <- array(0, c(2, 2, 5))
#' probs[1, 1, ] <- c(0.6, 0.3, 0.1, 0, 0)
#' probs[1, 2, ] <- c(0, 0.1, 0.3, 0.6, 0)
#' probs[2, 1, ] <- c(0, 0, 0.2, 0.3, 0.5)
#' probs[2, 2, ] <- c(0.2, 0.2, 0.2, 0.2, 0.2)
#' sim <- rblockcat(100, 40, c(0.5, 0.5), c(0.5, 0.5), probs)
#' table(sim$data)
rblockcat <- function(row, col, row.size, col.size, probs) {
  if (length(dim(probs)) != 3) stop("probs must be a K x L x m array.")
  K <- dim(probs)[1]
  L <- dim(probs)[2]
  m <- dim(probs)[3]
  .check_block_dims(row.size, col.size, matrix(0, K, L), matrix(0, K, L))
  if (any(probs < 0)) stop("probs must be non-negative.")
  rowclass <- sample.int(K, row, replace = TRUE, prob = row.size)
  colclass <- sample.int(L, col, replace = TRUE, prob = col.size)
  data <- matrix(0L, row, col)
  for (k in seq_len(K)) for (l in seq_len(L)) {
    i <- which(rowclass == k)
    j <- which(colclass == l)
    if (!length(i) || !length(j)) next
    data[i, j] <- sample.int(m, length(i) * length(j), replace = TRUE, prob = probs[k, l, ])
  }
  structure(list(data = data, rowclass = rowclass, colclass = colclass),
            class = "rblockcat")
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

#' @rdname rblockcat
#' @param x An object from `rblockcat()`.
#' @param ... Unused.
#' @export
print.rblockcat <- print.rblocknorm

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
