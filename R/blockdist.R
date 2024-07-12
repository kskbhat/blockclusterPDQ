# For euclidean distance
euclidean.blockdist <- function(X, mu_kl, K, L) {
  # Initialize the array within the function
  d_ijkl <- array(dim = c(K, L, nrow(X), ncol(X)))

  # Calculate the Euclidean distance
  for (i in 1:nrow(X)) {
    for (j in 1:ncol(X)) {
      d_ijkl[, , i, j] <- abs(X[i, j] - mu_kl)
    }
  }
  d_ijkl
}


# For chisquare distance
chisquare.blockdist <- function(X, mu_kl, K, L) {
  # Initialize the array within the function
  d_ijkl <- array(dim = c(K, L, nrow(X), ncol(X)))

  # Calculate the Euclidean distance
  for (i in 1:nrow(X)) {
    for (j in 1:ncol(X)) {
      d_ijkl[, , i, j] <- sqrt(((X[i, j] - mu_kl)^2) / mu_kl)
    }
  }
  d_ijkl
}
