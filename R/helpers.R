# calculating p.tilde (classes) of cluster membership probability matrix (mat)
p.tilde <- function(mat) {
  # Find the index of the maximum value in each row
  max_indices <- max.col(mat, ties.method = "first")

  # Preallocate the result matrix with zeros
  result <- matrix(0, nrow = nrow(mat), ncol = ncol(mat))

  # Create the result matrix by setting the maximum value index to 1 for each row
  for (i in 1:nrow(mat)) {
    result[i, max_indices[i]] <- 1
  }
  result
}
