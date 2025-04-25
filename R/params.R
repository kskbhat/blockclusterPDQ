# For euclidean distance mu_kl --------------------------------------------
euclidean.params <- function(X, K, L, n, d, p_ik, p_jl, d_ijkl, q_k, q_l,params) {

  # Empty params matrix
  mu_kl <- matrix(nrow = K, ncol = L)

  # update p_ijkl
  p_ijkl = update_p_ijkl(p_ik,p_jl,K,L,n,d)

  # update u_ijkl
  u_ijkl <- p_ijkl^2/d_ijkl
  # u_ijkl <- p_ijkl^2
  # update mu_kl
  for (k in 1:K) {
    for (l in 1:L) {
      mu_kl[k, l] <- sum((u_ijkl[k, l, , ]) * X) / sum(u_ijkl[k, l, , ])
    }
  }

  list(mu_kl = mu_kl)
}


# For sqeuclidean distance mu_kl --------------------------------------------
sqeuclidean.params <- function(X, K, L, n, d, p_ik, p_jl, d_ijkl, q_k, q_l,params) {

  # Empty params matrix
  mu_kl <- matrix(nrow = K, ncol = L)

  # update p_ijkl
  p_ijkl = update_p_ijkl(p_ik,p_jl,K,L,n,d)

  # update u_ijkl
  # u_ijkl <- p_ijkl^2/d_ijkl
  u_ijkl <- p_ijkl^2
  # update mu_kl
  for (k in 1:K) {
    for (l in 1:L) {
      mu_kl[k, l] <- sum((u_ijkl[k, l, , ]) * X) / sum(u_ijkl[k, l, , ])
    }
  }

  list(mu_kl = mu_kl)
}

# For mahalanobis distance mu_kl --------------------------------------------
mahalanobis.params <- function(X, K, L, n, d, p_ik, p_jl, d_ijkl, q_k, q_l,params) {

  # Empty params matrix
  mu_kl <- matrix(nrow = K, ncol = L)
  sigma2_kl <- matrix(nrow = K, ncol = L)

  # update p_ijkl
  p_ijkl = update_p_ijkl(p_ik,p_jl,K,L,n,d)

  # update u_ijkl
  u_ijkl <- p_ijkl^2/d_ijkl
  # u_ijkl <- p_ijkl^2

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

# For sqmahalanobis distance mu_kl --------------------------------------------
sqmahalanobis.params <- function(X, K, L, n, d, p_ik, p_jl, d_ijkl, q_k, q_l,params) {

  # Empty params matrix
  mu_kl <- matrix(nrow = K, ncol = L)
  sigma2_kl <- matrix(nrow = K, ncol = L)

  # update p_ijkl
  p_ijkl = update_p_ijkl(p_ik,p_jl,K,L,n,d)

  # update u_ijkl
  # u_ijkl <- p_ijkl^2/d_ijkl
  u_ijkl <- p_ijkl^2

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
chisquare.params <- function(X, K, L, n, d, p_ik, p_jl, d_ijkl, q_k, q_l,params) {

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
gaussianpd.params <- function(X, K, L, n, d, p_ik, p_jl, d_ijkl, q_k, q_l,params) {

  # Empty params matrix
  mu_kl <- matrix(nrow = K, ncol = L)
  sigma2_kl <- matrix(nrow = K, ncol = L)

  # update p_ijkl
  p_ijkl = update_p_ijkl(p_ik,p_jl,K,L,n,d)

  # update u_ijkl
  u_ijkl <- p_ijkl^2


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


# For tpd distance mu_kl --------------------------------------------
tpd.params <- function(X, K, L, n, d, p_ik, p_jl, d_ijkl, q_k, q_l,params) {

  # Empty params matrix
  mu_kl <- matrix(nrow = K, ncol = L)
  sigma2_kl <- matrix(nrow = K, ncol = L)
  v_kl <- matrix(nrow = K, ncol = L)

  #update delta_kl
  delta_ijkl <- array(dim = c(K, L, nrow(X), ncol(X)))
  for (i in seq_len(nrow(X))) {
    for (j in seq_len(ncol(X))) {
      delta_ijkl[, , i, j] <- ((X[i, j] - params$mu_kl)^2/params$sigma2_kl) + params$v_kl
    }
  }
  # update p_ijkl
  p_ijkl = update_p_ijkl(p_ik,p_jl,K,L,n,d)

  # update u_ijkl
  u_ijkl <- p_ijkl^2
  u1_ijkl <- p_ijkl^2/delta_ijkl

  # update mu_kl
  for (k in 1:K) {
    for (l in 1:L) {
      mu_kl[k, l] <- sum((u1_ijkl[k, l, , ]) * X) / sum(u1_ijkl[k, l, , ])
    }
  }
  #update s_ijkl
  x_ij_mukl2s_ijkl <- array(dim = c(K, L, nrow(X), ncol(X)))
  for (i in seq_len(nrow(X))) {
    for (j in seq_len(ncol(X))) {
      x_ij_mukl2s_ijkl[, , i, j] <- ((params$v_kl + 1) / ((X[i, j] - params$mu_kl)^2/params$sigma2_kl)) * ((X[i, j] - mu_kl)^2)
    }
  }

  # update sigma2_kl
  for (k in 1:K) {
    for (l in 1:L) {
      sigma2_kl[k, l] <- sum((u_ijkl[k, l, , ]) * x_ij_mukl2s_ijkl[k, l, , ]) / sum(u_ijkl[k, l, , ])
    }
  }

  list(mu_kl = mu_kl, sigma2_kl = sigma2_kl,v_kl=v_kl)
}
