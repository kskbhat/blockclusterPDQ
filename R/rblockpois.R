#' Generate Random Poisson Block Data
#'
#' This function generates a random matrix with Poisson-distributed block structure.
#'
#' @param row Integer. Number of rows in the simulated data.
#' @param col Integer. Number of columns in the simulated data.
#' @param row.size Numeric vector. Row cluster sizes or mixing proportions.
#' @param col.size Numeric vector. Column cluster sizes or mixing proportions.
#' @param lambdamat Matrix. Lambda (rate parameter) matrix for the block clusters.
#'
#' @return A list with the following components:
#' \describe{
#'   \item{data}{A matrix of simulated data.}
#'   \item{rowclass}{A vector indicating the row cluster assignment for each row.}
#'   \item{colclass}{A vector indicating the column cluster assignment for each column.}
#' }
#' The returned object is of class \code{rblockpois}.
#'
#' @export
#'
#' @examples
#' row.size <- c(0.4, 0.6)
#' col.size <- c(0.5, 0.5)
#' lambdamat <- matrix(c(1, 3, 2, 4), nrow = 2)
#' data <- rblockpois(100, 100, row.size, col.size, lambdamat)
#' print(data)
rblockpois <- function(row, col, row.size, col.size, lambdamat) {
  rowclass <- apply(rmultinom(row, size = 1, prob = row.size), 2, which.max)
  colclass <- apply(rmultinom(col, size = 1, prob = col.size), 2, which.max)
  data <- matrix(nrow = row, ncol = col)

  for (i in 1:row) {
    for (j in 1:col) {
      data[i, j] <- rpois(1, lambda = lambdamat[rowclass[i], colclass[j]])
    }
  }
  data <- structure(list(data = data, rowclass = rowclass, colclass = colclass), class = "rblockpois")
}
