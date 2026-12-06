#' Co-clustering adjusted Rand index
#'
#' The adjusted Rand index between two block partitions (Robert, Vasseur and
#' Brault, 2021). The block contingency table is the Kronecker product of the
#' row and column contingency tables.
#'
#' @param row1,col1 Row and column labels of the first co-clustering.
#' @param row2,col2 Row and column labels of the second co-clustering.
#' @return The index: 1 for identical block partitions, about 0 for
#'   unrelated ones.
#' @references Robert, V., Vasseur, Y. and Brault, V. (2021). Comparing
#'   high-dimensional partitions with the co-clustering adjusted Rand index.
#'   \emph{Journal of Classification}, 38, 158--186.
#' @export
#' @examples
#' cari(c(1, 1, 2, 2), c(1, 2, 2), c(2, 2, 1, 1), c(1, 2, 2))
cari <- function(row1, col1, row2, col2) {
  if (length(row1) != length(row2) || length(col1) != length(col2)) {
    stop("Row labels and column labels must have matching lengths.")
  }
  nn <- kronecker(unclass(table(row1, row2)), unclass(table(col1, col2)))
  pairs <- function(x) x * (x - 1) / 2
  N <- length(row1) * length(col1)
  a <- sum(pairs(rowSums(nn)))
  b <- sum(pairs(colSums(nn)))
  expected <- a * b / pairs(N)
  maximum <- (a + b) / 2
  if (maximum == expected) return(1)
  (sum(pairs(nn)) - expected) / (maximum - expected)
}
