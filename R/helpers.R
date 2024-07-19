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

# Function to convert cluster assignments to membership probability matrix
convert_to_membership_matrix <- function(cluster_assignments) {
  # Number of data points
  n <- length(cluster_assignments)
  # Number of clusters
  k <- length(unique(cluster_assignments))
  # Initialize the membership matrix with zeros
  membership_matrix <- matrix(0, n, k)
  # Assign 1 to the appropriate positions
  for (i in 1:n) {
    membership_matrix[i, cluster_assignments[i]] <- 1
  }
  return(membership_matrix)
}

# Validation functions ----------------------------------------------------


check_positive_integer <- function(x, name) {
  if (!is.numeric(x) || x <= 0 || !is.integer(x)) {
    stop(paste(name, "must be a positive integer."))
  }
}

check_numeric_matrix <- function(mat, rows, cols, name) {
  if (!is.matrix(mat) || nrow(mat) != rows || ncol(mat) != cols) {
    stop(paste(name, "must be a numeric matrix of dimension", rows, "x", cols, "."))
  }
}

check_numeric_array <- function(arr, dims, name) {
  if (!is.array(arr) || all(dim(arr) == dims)) {
    stop(paste(name, "must be a numeric array of dimension", paste(dims, collapse = " x "), "."))
  }
}
