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


