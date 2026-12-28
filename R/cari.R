#' Co-clustering adjusted Rand index
#'
#' Calculates the Co-clustering Adjusted Rand Index (CARI) between two block
#' clusterings of the same data matrix. It is used in Bhat Kapu and Kiruthika
#' (2025) to compare the estimated block clusters with the true block clusters
#' of simulated data.
#'
#' CARI is the adjusted Rand index of the block cluster labels of all the
#' \eqn{nd} entries. The contingency table of the block clusters is the
#' Kronecker product of the contingency tables of the row clusters and of the
#' column clusters.
#'
#' @param row1,col1 Row and column clusters of the first block clustering.
#' @param row2,col2 Row and column clusters of the second block clustering.
#' @return A number: 1 when the two block clusterings are the same, and close
#'   to 0 when they are unrelated.
#' @references
#' Bhat Kapu, S. and Kiruthika, C. (2025). Block Probabilistic Distance
#' Clustering: A Unified Framework and Evaluation. Research Square, preprint.
#' \doi{10.21203/rs.3.rs-6973596/v1}
#' @export
#' @examples
#' # The same clusters with different numbers
#' cari(c(1, 1, 2, 2), c(1, 2, 2), c(2, 2, 1, 1), c(1, 2, 2))
cari <- function(row1, col1, row2, col2) {
  if (length(row1) != length(row2) || length(col1) != length(col2)) {
    stop("The two block clusterings must have the same numbers of rows and columns.")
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
