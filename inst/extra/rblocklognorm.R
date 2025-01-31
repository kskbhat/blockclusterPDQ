#' Generate Random Lognormal Block Data
#'
#' This function generates a random matrix with lognormal-distributed block structure.
#'
#' @param row Integer. Number of rows in the simulated data.
#' @param col Integer. Number of columns in the simulated data.
#' @param row.size Numeric vector. Row cluster sizes or mixing proportions.
#' @param col.size Numeric vector. Column cluster sizes or mixing proportions.
#' @param meanmat Matrix. Log-scale mean matrix for the block clusters.
#' @param sigmamat Matrix. Log-scale standard deviation matrix for the block clusters. If not provided, defaults to a matrix of ones.
#'
#' @return A list with the following components:
#' \describe{
#'   \item{data}{A matrix of simulated data.}
#'   \item{rowclass}{A vector indicating the row cluster assignment for each row.}
#'   \item{colclass}{A vector indicating the column cluster assignment for each column.}
#' }
#' The returned object is of class \code{rblocklognorm}.
#'
#' @export
#'
#' @examples
#' row.size <- c(0.4, 0.6)
#' col.size <- c(0.3, 0.3, 0.4)
#' meanmat <- matrix(c(0, 1, 2, 3, 4, 5), nrow = 2)
#' sigmamat <- matrix(c(0.5, 0.7, 0.6, 0.8, 0.7, 0.9), nrow = 2)
#' data <- rblocklognorm(1000, 100, row.size, col.size, meanmat, sigmamat)
#' print(data)

rblocklognorm <- function(row, col, row.size, col.size, meanmat, sigmamat = NULL) {
  rowclass <- apply(rmultinom(row, size = 1, prob = row.size), 2, which.max)
  colclass <- apply(rmultinom(col, size = 1, prob = col.size), 2, which.max)

  if (is.null(sigmamat)) {
    sigmamat <- matrix(1, nrow = nrow(meanmat), ncol = ncol(meanmat))
  }

  data <- matrix(nrow = row, ncol = col)

  for (i in 1:row) {
    for (j in 1:col) {
      mu <- meanmat[rowclass[i], colclass[j]]
      sigma <- sigmamat[rowclass[i], colclass[j]]
      data[i, j] <- rlnorm(1, meanlog = mu, sdlog = sigma)
    }
  }

  data <- structure(list(data = data, rowclass = rowclass, colclass = colclass), class = "rblocklognorm")
  return(data)
}
