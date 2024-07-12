#' Random sample generation for Gaussian block Data
#'
#' @param row
#' @param col
#' @param row.b.size
#' @param col.b.size
#' @param meanmat
#' @param sigmamat
#'
#' @return
#' @export
#'
#' @examples
rblocknorm <- function(row, col, row.b.size, col.b.size, meanmat, sigmamat = NULL) {
  rowclass <- apply(rmultinom(row, size = 1, prob = row.b.size), 2, which.max)
  colclass <- apply(rmultinom(col, size = 1, prob = col.b.size), 2, which.max)
  if (is.null(sigmamat)) {
    sigmamat <- matrix(1, nrow = nrow(meanmat), ncol = ncol(meanmat))
  }
  data <- matrix(nrow = row, ncol = col)

  for (i in 1:row) {
    for (j in 1:col) {
      data[i, j] <- rnorm(1, mean = meanmat[rowclass[i], colclass[j]], sd = sigmamat[rowclass[i], colclass[j]])
    }
  }
  data <- structure(list(data = data, rowclass = rowclass, colclass = colclass), class = "rblocknorm")
}
