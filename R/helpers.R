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

# Checking arguments
# check_positive_integer(n, "n")
# check_positive_integer(d, "d")
# check_positive_integer(K, "K")
# check_positive_integer(L, "L")
# check_numeric_matrix(d_ik, n, K, "d_ik")
# check_numeric_matrix(p_ik, n, K, "p_ik")
# check_numeric_matrix(q_k, K, 1, "q_k")
# check_numeric_matrix(d_jl, d, L, "d_jl")
# check_numeric_matrix(p_jl, d, L, "p_jl")
# check_numeric_matrix(q_l, L, 1, "q_l")
# check_numeric_array(d_ijkl, c(K, L, n, d), "d_ijkl")
# check_numeric_array(q_l_array, c(K, L, n, d), "q_l_array")
# check_numeric_array(p_jl_array, c(K, L, n, d), "p_jl_array")
# check_numeric_array(q_k_array, c(K, L, n, d), "q_k_array")
# check_numeric_array(p_ik_array, c(K, L, n, d), "p_ik_array")


# Convergence Checkers  ---------------------------------------------------

converged.diff <- function(itr.counter, object, object_1, object_2, threshold) {
  converged_logic <- sqrt(sum((object - object_1)^2)) < threshold
  converged_logic
}

# converged.aitken <- function(itr.counter, object, object_1, object_2, threshold) {
#   if (itr.counter > 3) {
#     ak <- (object - object_1) / (object_1 - object_2)
#     objectinf <- object_1 + (object - object_1) / (1 - ak)
#     converged_logic <- sqrt(sum((objectinf - object_1)^2)) < threshold
#     converged_logic
#   } else {
#     converged_logic = FALSE
#     converged_logic
#   }
# }

converged.aitken <- function(itr.counter, object, object_1, object_2, threshold) {
  if (itr.counter > 3) {
    ak <- (object - object_1) / (object_1 - object_2)
    objectinf <- object_1 + (object - object_1) / (1 - ak)
    converged_logic <- sqrt(sum((objectinf - object_1)^2)) < threshold
    converged_logic
  } else {
    converged_logic = FALSE
    converged_logic
  }
}
