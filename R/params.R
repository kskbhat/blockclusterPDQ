# For euclidean distance mu_kl --------------------------------------------
euclidean.params <- function(X, K, L, n, d, p_ik, p_jl, d_ijkl, q_k, q_l) {
  # Add Check for X: Pending

  # Empty params matrix
  mu_kl <- matrix(nrow = K, ncol = L)

  # update p_ijkl
  p_ijkl = update_p_ijkl(p_ik,p_jl,K,L,n,d)

  # update u_ijkl
  u_ijkl <- p_ijkl^2/d_ijkl

  # update mu_kl
  for (k in 1:K) {
    for (l in 1:L) {
      mu_kl[k, l] <- sum((u_ijkl[k, l, , ]) * X) / sum(u_ijkl[k, l, , ])
    }
  }

  list(mu_kl = mu_kl)
}


# For mahalanobis distance mu_kl --------------------------------------------
mahalanobis.params <- function(X, K, L, n, d, p_ik, p_jl, d_ijkl, q_k, q_l) {
  # Add Check for X: Pending

  # Empty params matrix
  mu_kl <- matrix(nrow = K, ncol = L)
  sigma2_kl <- matrix(nrow = K, ncol = L)

  # update p_ijkl
  p_ijkl = update_p_ijkl(p_ik,p_jl,K,L,n,d)

  # update u_ijkl
  u_ijkl <- p_ijkl^2/d_ijkl

  # update mu_kl
  for (k in 1:K) {
    for (l in 1:L) {
      mu_kl[k, l] <- sum((u_ijkl[k, l, , ]) * X) / sum(u_ijkl[k, l, , ])
    }
  }

  x_ij_mukl2 <- array(dim = c(K, L, n, d))
  for (i in 1:n) {
    for (j in 1:d) {
      x_ij_mukl2[, , i, j] <- (X[i, j] - mu_kl)^2
    }
  }
  # update sigma2_kl
  for (k in 1:K) {
    for (l in 1:L) {
      sigma2_kl[k, l] <- sum((u_ijkl[k, l, , ]) * x_ij_mukl2[k, l, , ]) / sum(u_ijkl[k, l, , ])
    }
  }
  list(mu_kl = mu_kl, sigma2_kl = sigma2_kl)
}






# For chisquare distance mu_kl --------------------------------------------
chisquare.params <- function(X, K, L, n, d, p_ik, p_jl, d_ijkl, q_k, q_l) {
  # Add Check for X: Pending

  # Empty parms matrix
  mu_kl <- matrix(nrow = K, ncol = L)

  # update p_ijkl
  p_ijkl = update_p_ijkl(p_ik,p_jl,K,L,n,d)

  # update u_ijkl
  u_ijkl <- p_ijkl^2/d_ijkl

  # update mu_kl
  for (k in 1:K) {
    for (l in 1:L) {
      mu_kl[k, l] <- sqrt(sum((u_ijkl[k, l, , ]) * (X^2)) / sum(u_ijkl[k, l, , ]))
    }
  }
  list(mu_kl = mu_kl)
}



# For gaussianpd distance mu_kl --------------------------------------------
gaussianpd.params <- function(X, K, L, n, d, p_ik, p_jl, d_ijkl, q_k, q_l) {
  # Add Check for X: Pending

  # Empty params matrix
  mu_kl <- matrix(nrow = K, ncol = L)
  sigma2_kl <- matrix(nrow = K, ncol = L)

  # update p_ijkl
  p_ijkl = update_p_ijkl(p_ik,p_jl,K,L,n,d)

  # update u_ijkl
  u_ijkl <- p_ijkl^2

  # update u_ijkl
  u_ijkl <- array(dim = c(K, L, n, d))
  for (i in 1:n) {
    for (j in 1:d) {
      u_ijkl[, , i, j] <- as.matrix(u_ik[i, ]) %*% t(as.matrix(u_jl[j, ]))
    }
  }

  # update mu_kl
  for (k in 1:K) {
    for (l in 1:L) {
      mu_kl[k, l] <- sum((u_ijkl[k, l, , ]) * X) / sum(u_ijkl[k, l, , ])
    }
  }

  x_ij_mukl2 <- array(dim = c(K, L, n, d))
  for (i in 1:n) {
    for (j in 1:d) {
      x_ij_mukl2[, , i, j] <- (X[i, j] - mu_kl)^2
    }
  }
  # update sigma2_kl
  for (k in 1:K) {
    for (l in 1:L) {
      sigma2_kl[k, l] <- sum((u_ijkl[k, l, , ]) * x_ij_mukl2[k, l, , ]) / sum(u_ijkl[k, l, , ])
    }
  }
  list(mu_kl = mu_kl, sigma2_kl = sigma2_kl)
}
