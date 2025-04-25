# For euclidean distance
euclidean.blockdist <- function(X, K, L, n, d, params) {
  # Initialize the array within the function
  d_ijkl <- array(dim = c(K, L, nrow(X), ncol(X)))

  # Calculate the Euclidean distance
  for (i in seq_len(nrow(X))) {
    for (j in seq_len(ncol(X))) {
      d_ijkl[, , i, j] <- abs(X[i, j] - params$mu_kl)
      # d_ijkl[, , i, j] <- (X[i, j] - params$mu_kl)^2
    }
  }
  d_ijkl
}

# For sqeuclidean distance
sqeuclidean.blockdist <- function(X, K, L, n, d, params) {
  # Initialize the array within the function
  d_ijkl <- array(dim = c(K, L, nrow(X), ncol(X)))

  # Calculate the sqEuclidean distance
  for (i in seq_len(nrow(X))) {
    for (j in seq_len(ncol(X))) {
      # d_ijkl[, , i, j] <- abs(X[i, j] - params$mu_kl)
      d_ijkl[, , i, j] <- (X[i, j] - params$mu_kl)^2
    }
  }
  d_ijkl
}

# For mahalanobis distance
mahalanobis.blockdist <- function(X, K, L, n, d, params) {
  # Initialize the array within the function
  d_ijkl <- array(dim = c(K, L, nrow(X), ncol(X)))

  # Calculate the mahalanobis distance
  for (i in seq_len(nrow(X))) {
    for (j in seq_len(ncol(X))) {
      d_ijkl[, , i, j] <- sqrt((X[i, j] - params$mu_kl)^2/params$sigma2_kl)
      # d_ijkl[, , i, j] <- ((X[i, j] - params$mu_kl)^2/params$sigma2_kl)
    }
  }
  d_ijkl
}

# For sqmahalanobis distance
sqmahalanobis.blockdist <- function(X, K, L, n, d, params) {
  # Initialize the array within the function
  d_ijkl <- array(dim = c(K, L, nrow(X), ncol(X)))

  # Calculate the sqmahalanobis distance
  for (i in seq_len(nrow(X))) {
    for (j in seq_len(ncol(X))) {
      # d_ijkl[, , i, j] <- sqrt((X[i, j] - params$mu_kl)^2/params$sigma2_kl)
      d_ijkl[, , i, j] <- ((X[i, j] - params$mu_kl)^2/params$sigma2_kl)
    }
  }
  d_ijkl
}

# For chisquare distance
chisquare.blockdist <- function(X, K, L, n, d, params) {
  # Initialize the array within the function
  d_ijkl <- array(dim = c(K, L, nrow(X), ncol(X)))

  # Calculate the Euclidean distance
  for (i in seq_len(nrow(X))) {
    for (j in seq_len(ncol(X))) {
      d_ijkl[, , i, j] <- sqrt(((X[i, j] - params$mu_kl)^2) / params$mu_kl)
    }
  }
  d_ijkl
}


# For gaussianpd distance
gaussianpd.blockdist <- function(X, K, L, n, d, params) {
  # Initialize the array within the function
  den_ijkl <- array(dim = c(K, L, n, d))
  d_ijkl <- array(dim = c(K, L, nrow(X), ncol(X)))
  for (k in seq_len(K)) {
    for (l in seq_len(L)) {
      for (i in seq_len(n)) {
        for (j in seq_len(d)) {
          den_ijkl[k, l, i, j] <- dnorm(x = X[i, j], mean = params$mu_kl[k, l], sd = sqrt(params$sigma2_kl[k, l]))
        }
      }
    }
  }
  for (i in seq_len(n)) {
    for (j in seq_len(d)) {
      d_ijkl[, , i, j] <- log(max(den_ijkl[, , i, j])) - log(den_ijkl[, , i, j])
    }
  }
  d_ijkl
}

# For tpd distance
tpd.blockdist <- function(X, K, L, n, d, params) {
  # Initialize the array within the function
  den_ijkl <- array(dim = c(K, L, n, d))
  d_ijkl <- array(dim = c(K, L, nrow(X), ncol(X)))
  for (k in seq_len(K)) {
    for (l in seq_len(L)) {
      for (i in seq_len(n)) {
        for (j in seq_len(d)) {
          den_ijkl[k, l, i, j] <- dt(x = (X[i, j] - params$mu_kl[k, l]) / sqrt(params$sigma2_kl[k, l]), df = params$v_kl[k, l]) / sqrt(params$sigma2_kl[k, l])
        }
      }
    }
  }
  for (i in seq_len(n)) {
    for (j in seq_len(d)) {
      d_ijkl[, , i, j] <- log(max(den_ijkl[, , i, j])) - log(den_ijkl[, , i, j])
    }
  }
  d_ijkl
}















# if (distance == "euclidean") {
#   for (i in 1:n) {
#     for (j in 1:d) {
#       d_ijkl[,,i,j] = abs(X[i,j] - mu_kl)
#     }
#   }
# } else if (distance == "mahalanobis") {
#   for (i in 1:n) {
#     for (j in 1:d) {
#       d_ijkl[,,i,j] = sqrt((X[i,j] - mu_kl)^2 / sigma2_kl)
#     }
#   }
# } else if (distance == "gaussian") {
#   den_ijkl= array(dim=c(K,L,n,d))
#   for (k in 1:K) {
#     for (l in 1:L) {
#       for (i in 1:n) {
#         for (j in 1:d) {
#           den_ijkl[k,l,i,j]= dnorm(x=X[i,j], mean = mu_kl[k,l], sd = sqrt(sigma2_kl[k,l]))
#         }
#       }
#     }
#   }
#   for (i in 1:n) {
#     for (j in 1:d) {
#       d_ijkl[,,i,j]=log(max(den_ijkl[,,i,j]))-log(den_ijkl[,,i,j])
#     }
#   }
# } else if (distance == "t") {
#   den_ijkl= array(dim=c(K,L,n,d))
#   for (k in 1:K) {
#     for (l in 1:L) {
#       for (i in 1:n) {
#         for (j in 1:d) {
#           den_ijkl[k,l,i,j]= dt(x=(X[i,j] - mu_kl[k,l]) / sqrt(sigma2_kl[k,l]), df = v_kl[k,l]) / sqrt(sigma2_kl[k,l])
#         }
#       }
#     }
#   }
#   for (i in 1:n) {
#     for (j in 1:d) {
#       d_ijkl[,,i,j]=log(max(den_ijkl[,,i,j]))-log(den_ijkl[,,i,j])
#     }
#   }
# } else if (distance == "ordinal") {
#   for (i in unique(row_label)) {
#     for (j in unique(col_label)) {
#       # Subset the matrix based on the current combination
#       subset_elements <- X[row_label == i, col_label == j]
#       # Calculate the range and store it in the range_matrix
#       R_kl[i,j] <- diff(range(subset_elements))
#     }
#   }
#   R_kl[is.na(R_kl)] <- 0 # assumption : Think again Pending
#   for (i in 1:n) {
#     for (j in 1:d) {
#       d_ijkl[,,i,j]=abs(X[i,j] - mu_kl) / R_kl
#     }
#   }
#   d_ijkl[d_ijkl == Inf] <- 1
#   d_ijkl[is.nan(d_ijkl)] <- 0
# } else if (distance == "nominal") {
#   stop("Nominal distance code pending")
# } else if (distance == "chi") {
#   for (i in 1:n) {
#     for (j in 1:d) {
#       d_ijkl[,,i,j]=abs(X[i,j] - mu_kl) / sqrt(mu_kl)
#     }
#   }
# }
