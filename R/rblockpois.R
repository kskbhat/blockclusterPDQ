#' Random sample generation for Poisson block Data
#'
#' @param row
#' @param col
#' @param row.b.size
#' @param col.b.size
#' @param lambdamat
#'
#' @return
#' @export
#'
#' @examples
rblockpois <- function(row, col, row.b.size, col.b.size, lambdamat) {
  rowclass <- apply(rmultinom(row, size = 1, prob = row.b.size), 2, which.max)
  colclass <- apply(rmultinom(col, size = 1, prob = col.b.size), 2, which.max)
  data <- matrix(nrow = row, ncol = col)

  for (i in 1:row) {
    for (j in 1:col) {
      data[i, j] <- rpois(1, lambda = lambdamat[rowclass[i], colclass[j]])
    }
  }
  data <- structure(list(data = data, rowclass = rowclass, colclass = colclass), class = "rblockpois")
}
