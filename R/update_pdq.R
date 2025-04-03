# Abbreviations used in functions parameter estimation : ------------------
#   n: Integer representing the number of observations (rows).
#   d: Integer representing the number of variables (columns).
#   K: Integer representing the number of row clusters.
#   L: Integer representing the number of column clusters.
#   d_ik: Numeric matrix containing data of dimension n x K.
#   d_jl: Numeric matrix containing data of dimension d x L.
#   p_ik: Numeric matrix containing data of dimension n x K.
#   p_jl: Numeric matrix containing data of dimension d x L..
#   q_k: Numeric matrix containing data of dimension K x 1.
#   q_l: Numeric matrix containing data of dimension K x 1.
#   d_ijkl: Numeric array representing joint distance of dim (K x L x n x d).
#   q_k_array: Array of q_k values for multiple dimensions (K x L x n x d).
#   p_ik_array: Array of p_ik values for multiple dimensions (K x L x n x d).
#   p_jl_array: Array of p_jl values for multiple dimensions (K x L x n x d).


# To update q_k -----------------------------------------------------------
update_q_k <- function(n, K, d_ik, p_ik) {
  q_k <- matrix(nrow = K, ncol = 1)
  for (k in 1:K) {
    q_k[k, 1] <- (n * sqrt(sum(d_ik[, k] * (p_ik[, k]^2)))) / sum(sqrt(colSums((d_ik * (p_ik^2)))))
    # q_k[k, 1] <- (sqrt(sum(d_ik[, k] * (p_ik[, k]^2)))) / sum(sqrt(colSums((d_ik * (p_ik^2)))))
  }
  q_k
}

# To update q_k_array -----------------------------------------------------
update_q_k_array <- function(q_k, K, L, n, d) {
  q_k_array <- array(matrix(q_k, nrow = K, ncol = L, byrow = FALSE), dim = c(K, L, n, d))
  q_k_array
}

# To update q_l -----------------------------------------------------------
update_q_l <- function(d, L, d_jl, p_jl) {
  q_l <- matrix(nrow = L, ncol = 1)
  for (l in 1:L) {
    q_l[l, 1] <- (d * sqrt(sum(d_jl[, l] * (p_jl[, l]^2)))) / sum(sqrt(colSums((d_jl * (p_jl^2)))))
    # q_l[l, 1] <- (sqrt(sum(d_jl[, l] * (p_jl[, l]^2)))) / sum(sqrt(colSums((d_jl * (p_jl^2)))))
  }
  q_l
}

# To update q_l_array -----------------------------------------------------
update_q_l_array <- function(q_l, K, L, n, d) {
  q_l_array <- array(matrix(q_l, nrow = K, ncol = L, byrow = TRUE), dim = c(K, L, n, d))
  q_l_array
}

# To update p_ik ----------------------------------------------------------
update_p_ik_ben <- function(n, K, d_ik, q_k) {
  p_ik.num <- matrix(nrow = n, ncol = K)
  for (k in 1:K) {
    for (i in 1:n) {
      p_ik.num[i, k] <- prod(d_ik[i, -k]) / prod(as.vector(q_k)[-k])
    }
  }
  p_ik.den <- rowSums(p_ik.num)
  p_ik <- p_ik.num / p_ik.den
  p_ik
}


update_p_ik_bhat <- function(n, K, d_ik, q_k) {
  q_k_matrix <- matrix(q_k, nrow = n, ncol = K, byrow = TRUE)
  p_ik_num <- q_k_matrix / d_ik
  p_ik_den <- matrix(rowSums(p_ik_num), nrow = n, ncol = K)
  p_ik <- p_ik_num / p_ik_den
  p_ik
}

# # Ensure the required package is installed
# if (!require(microbenchmark)) install.packages("microbenchmark")
#
# # Benchmark the functions
# library(microbenchmark)
#
# benchmark_results <- microbenchmark(
#   ben = update_p_ik_ben(n, K, d_ik, q_k),
#   bhat = update_p_ik_bhat(n, K, d_ik, q_k),
#   times = 100
# )
#
# print(benchmark_results)

# To update p_ik_array ----------------------------------------------------

update_p_ik_array <- function(p_ik, K, L, n, d) {
  p_ik_array <- array(NA, dim = c(K, L, n, d))
  for (l in 1:L) {
    for (j in 1:d) {
      p_ik_array[, l, , j] <- t(p_ik)
    }
  }
  p_ik_array
}


# To update p_jl ----------------------------------------------------------
update_p_jl_ben <- function(d, L, d_jl, q_l) {
  p_jl.num <- matrix(nrow = d, ncol = L)
  for (l in 1:L) {
    for (j in 1:d) {
      p_jl.num[j, l] <- prod(d_jl[j, -l]) / prod(as.vector(q_l)[-l])
    }
  }
  p_jl.den <- rowSums(p_jl.num)
  p_jl <- p_jl.num / p_jl.den
  p_jl
}

update_p_jl_bhat <- function(d, L, d_jl, q_l) {
  q_l_matrix <- matrix(q_l, nrow = d, ncol = L, byrow = TRUE)
  p_jl_num <- q_l_matrix / d_jl
  p_jl_den <- matrix(rowSums(p_jl_num), nrow = d, ncol = L)
  p_jl <- p_jl_num / p_jl_den
  p_jl
}

# To update p_jl_array ----------------------------------------------------

update_p_jl_array <- function(p_jl, K, L, n, d) {
  p_jl_array <- array(NA, dim = c(K, L, n, d))
  for (k in 1:K) {
    for (i in 1:n) {
      p_jl_array[k, , i, ] <- t(p_jl)
    }
  }
  p_jl_array
}

# To update d_ik ----------------------------------------------------------
update_d_ik <- function(K, L, n, d, p_jl, d_ijkl, q_l) {
  p_jl_array <- update_p_jl_array(p_jl, K, L, n, d)
  q_l_array <- update_q_l_array(q_l, K, L, n, d)
  p_jl2d_ijkl_by_q_l <- (p_jl_array^2) * d_ijkl / q_l_array
  d_ik <- matrix(nrow = n, ncol = K)
  for (i in 1:n) {
    for (k in 1:K) {
      d_ik[i, k] <- sum(p_jl2d_ijkl_by_q_l[k, , i, ])
    }
  }
  d_ik
}

# To update d_jl ----------------------------------------------------------
update_d_jl <- function(K, L, n, d, p_ik, d_ijkl, q_k) {
  p_ik_array <- update_p_ik_array(p_ik, K, L, n, d)
  q_k_array <- update_q_k_array(q_k, K, L, n, d)
  d_jl <- matrix(nrow = d, ncol = L)
  p_ik2d_ijkl_by_q_k <- (p_ik_array^2) * d_ijkl / q_k_array
  for (j in 1:d) {
    for (l in 1:L) {
      d_jl[j, l] <- sum(p_ik2d_ijkl_by_q_k[, l, , j])
    }
  }
  d_jl
}

# To update q_kl ----------------------------------------------------------
update_q_kl <- function(q_k, q_l) {
  q_kl <- q_k %*% t(q_l)
  q_kl
}

# To update p_ijkl --------------------------------------------------------
update_p_ijkl <- function(p_ik, p_jl,K, L, n, d) {
  p_ijkl <- array(dim = c(K, L, n, d))
  for (i in 1:n) {
    for (j in 1:d) {
      p_ijkl[, , i, j] <- as.matrix(p_ik[i, ]) %*% t(as.matrix(p_jl[j, ]))
    }
  }
  p_ijkl
}


# To update d_ijkl --------------------------------------------------------
update_d_ijkl <- function(d_ik, d_jl,K, L, n, d) {
  d_ijkl <- array(dim = c(K, L, n, d))
  for (i in 1:n) {
    for (j in 1:d) {
      d_ijkl[, , i, j] <- as.matrix(d_ik[i, ]) %*% t(as.matrix(d_jl[j, ]))
    }
  }
  d_ijkl
}

# To update JDF_i ----------------------------------------------------------
update_JDF_i <- function(K, n, p_ik, d_ik, q_k) {
  JDF_i <- matrix(NA, nrow = n, ncol = 1)
  for (i in 1:n) {
    JDF_i[i, 1] <- sum((p_ik[i, ] * d_ik[i, ]) / t(q_k)) / (K)
  }
  sum(JDF_i)
}

# To update JDF_j ----------------------------------------------------------
update_JDF_j <- function(L, d, p_jl, d_jl, q_l) {
  JDF_j <- matrix(NA, nrow = d, ncol = 1)
  for (j in 1:d) {
    JDF_j[j, 1] <- sum((p_jl[j, ] * d_jl[j, ]) / t(q_l)) / (L)
  }
  sum(JDF_j)
}
# To update JDF_ij ----------------------------------------------------------
update_JDF_ij <- function(K, L, n, d, p_ijkl, d_ijkl, q_kl) {
  JDF_ij <- matrix(NA, nrow = n, ncol = d)
  for (i in 1:n) {
    for (j in 1:d) {
      JDF_ij[i, j] <- sum((p_ijkl[, , i, j] * d_ijkl[, , i, j]) / q_kl) / (K * L)
    }
  }
  sum(JDF_ij)
}

update_JDF_ij_simple <- function(JDF_i, JDF_j) {
  JDF_ij <- JDF_i %*% t(JDF_j)
  sum(JDF_ij)
}
















# To update OBJ_i ----------------------------------------------------------
update_OBJ_i <- function(K, n, p_ik, d_ik, q_k) {
  OBJ_i <- matrix(NA, nrow = n, ncol = 1)
  for (i in 1:n) {
    OBJ_i[i, 1] <- sum(((p_ik[i, ])^2 * d_ik[i, ]) / t(q_k))
  }
  sum(OBJ_i)
}

# To update OBJ_j ----------------------------------------------------------
update_OBJ_j <- function(L, d, p_jl, d_jl, q_l) {
  OBJ_j <- matrix(NA, nrow = d, ncol = 1)
  for (j in 1:d) {
    OBJ_j[j, 1] <- sum(((p_jl[j, ])^2 * d_jl[j, ]) / t(q_l))
  }
  sum(OBJ_j)
}
# To update OBJ_ij ----------------------------------------------------------
update_OBJ_ij <- function(K, L, n, d, p_ijkl, d_ijkl, q_kl) {
  OBJ_ij <- matrix(NA, nrow = n, ncol = d)
  for (i in 1:n) {
    for (j in 1:d) {
      OBJ_ij[i, j] <- sum(((p_ijkl[, , i, j])^2 * d_ijkl[, , i, j]) / q_kl)
    }
  }
  sum(OBJ_ij)
}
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
