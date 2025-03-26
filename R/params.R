# For euclidean distance mu_kl --------------------------------------------
euclidean.params <- function(X, K, L, n, d, p_ik, p_jl, d_ik, d_jl, q_k, q_l,
                             assign = c("classify", "cluster"),
                             itr.step = c("block", "row", "col")) {
  # Add Check for X: Pending

  # Empty params matrix
  mu_kl <- matrix(nrow = K, ncol = L)

  # If assign is "classify"
  if (assign == "classify") {
    p_ik <- p.tilde(p_ik)
    p_jl <- p.tilde(p_jl)
  }

  # If itr.step is "block"
  if (itr.step == "block") {
    # Get the number of rows and columns of the data
    n <- nrow(X)
    d <- ncol(X)

    # update u_ik, u_jl
    u_ik <- p_ik^2 / d_ik
    u_jl <- p_jl^2 / d_jl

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
  } else if (itr.step == "row") {
    # update u_ik
    u_ik <- p_ik^2 / d_ik

    for (k in 1:K) {
      for (l in 1:L) {
        mu_kl[k, l] <- sum(u_ik[, k] * X[, l]) / sum(u_ik[, k])
      }
    }
  } else if (itr.step == "col") {
    # update u_jl
    u_jl <- p_jl^2 / d_jl

    for (k in 1:K) {
      for (l in 1:L) {
        mu_kl[k, l] <- sum(u_jl[, l] * X[k, ]) / sum(u_jl[, l])
      }
    }
  }
  list(mu_kl = mu_kl)
}


# For mahalanobis distance mu_kl --------------------------------------------
mahalanobis.params <- function(X, K, L, n, d, p_ik, p_jl, d_ik, d_jl, q_k, q_l,
                             assign = c("classify", "cluster"),
                             itr.step = c("block", "row", "col")) {
  # Add Check for X: Pending

  # Empty params matrix
  mu_kl <- matrix(nrow = K, ncol = L)
  sigma2_kl <- matrix(nrow = K, ncol = L)

  # If assign is "classify"
  if (assign == "classify") {
    p_ik <- p.tilde(p_ik)
    p_jl <- p.tilde(p_jl)
  }

  # If itr.step is "block"
  if (itr.step == "block") {
    # Get the number of rows and columns of the data
    n <- nrow(X)
    d <- ncol(X)

    # update u_ik, u_jl
    u_ik <- p_ik^2 / d_ik
    u_jl <- p_jl^2 / d_jl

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
        sigma2_kl[k, l] <- sum((u_ijkl[k, l, , ]) * x_ij_mukl2[k, l, , ]) / sum(u_ijkl[k, l, , ]^2)
      }
    }


  } else if (itr.step == "row") {
    # update u_ik
    u_ik <- p_ik^2 / d_ik

    for (k in 1:K) {
      for (l in 1:L) {
        mu_kl[k, l] <- sum(u_ik[, k] * X[, l]) / sum(u_ik[, k])
      }
    }
  } else if (itr.step == "col") {
    # update u_jl
    u_jl <- p_jl^2 / d_jl

    for (k in 1:K) {
      for (l in 1:L) {
        mu_kl[k, l] <- sum(u_jl[, l] * X[k, ]) / sum(u_jl[, l])
      }
    }
  }
  list(mu_kl = mu_kl, sigma2_kl = sigma2_kl)
}






# For chisquare distance mu_kl --------------------------------------------
chisquare.params <- function(X, K, L, n, d, p_ik, p_jl, d_ik, d_jl, q_k, q_l,
                             assign = c("classify", "cluster"),
                             itr.step = c("block", "row", "col")) {
  # Add Check for X: Pending

  # Empty parms matrix
  mu_kl <- matrix(nrow = K, ncol = L)

  # If assign is "classify"
  if (assign == "classify") {
    p_ik <- p.tilde(p_ik)
    p_jl <- p.tilde(p_jl)
  }

  # If itr.step is "block"
  if (itr.step == "block") {
    # Get the number of rows and columns of the data
    n <- nrow(X)
    d <- ncol(X)

    # update u_ik, u_jl
    u_ik <- p_ik^2 / d_ik
    u_jl <- p_jl^2 / d_jl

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
        mu_kl[k, l] <- sqrt(sum((u_ijkl[k, l, , ]^2) * (X^2)) / sum(u_ijkl[k, l, , ]^2))
      }
    }
  } else if (itr.step == "row") {
    # update u_ik
    u_ik <- p_ik^2 / d_ik

    for (k in 1:K) {
      for (l in 1:L) {
        mu_kl[k, l] <- sqrt(sum(u_ik[, k] * X[, l]) / sum(u_ik[, k]))
      }
    }
  } else if (itr.step == "col") {
    # update u_jl
    u_jl <- p_jl^2 / d_jl

    for (k in 1:K) {
      for (l in 1:L) {
        mu_kl[k, l] <- sqrt(sum(u_jl[, l] * X[k, ]) / sum(u_jl[, l]))
      }
    }
  }
  list(mu_kl = mu_kl)
}



# For gaussianpd distance mu_kl --------------------------------------------
gaussianpd.params <- function(X, K, L, n, d, p_ik, p_jl, d_ik, d_jl, q_k, q_l,
                               assign = c("classify", "cluster"),
                               itr.step = c("block", "row", "col")) {
  # Add Check for X: Pending

  # Empty params matrix
  mu_kl <- matrix(nrow = K, ncol = L)
  sigma2_kl <- matrix(nrow = K, ncol = L)

  # If assign is "classify"
  if (assign == "classify") {
    p_ik <- p.tilde(p_ik)
    p_jl <- p.tilde(p_jl)
  }

  # If itr.step is "block"
  if (itr.step == "block") {
    # Get the number of rows and columns of the data
    n <- nrow(X)
    d <- ncol(X)

    # update u_ik, u_jl
    u_ik <- p_ik^2
    u_jl <- p_jl^2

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
        sigma2_kl[k, l] <- sum((u_ijkl[k, l, , ]) * x_ij_mukl2[k, l, , ]) / sum(u_ijkl[k, l, , ]^2)
      }
    }


  } else if (itr.step == "row") {
    # update u_ik
    u_ik <- p_ik^2

    for (k in 1:K) {
      for (l in 1:L) {
        mu_kl[k, l] <- sum(u_ik[, k] * X[, l]) / sum(u_ik[, k])
      }
    }
  } else if (itr.step == "col") {
    # update u_jl
    u_jl <- p_jl^2

    for (k in 1:K) {
      for (l in 1:L) {
        mu_kl[k, l] <- sum(u_jl[, l] * X[k, ]) / sum(u_jl[, l])
      }
    }
  }
  list(mu_kl = mu_kl, sigma2_kl = sigma2_kl)
}
