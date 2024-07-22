# For euclidean distance mu_kl --------------------------------------------
euclidean.params <- function(X, K, L, n, d, p_ik, p_jl, d_ik, d_jl, q_k, q_l,
                                   assign = c("classify", "cluster"),
                                   itr.step = c("block", "row", "col")) {
  check_positive_integer(n, "n")
  check_positive_integer(d, "d")
  check_positive_integer(K, "K")
  check_positive_integer(L, "L")
  check_numeric_matrix(d_ik, n, K, "d_ik")
  check_numeric_matrix(d_jl, d, L, "d_jl")
  check_numeric_matrix(p_ik, n, K, "p_ik")
  check_numeric_matrix(p_jl, d, L, "p_jl")
  check_numeric_matrix(q_k, K, 1, "q_k")
  check_numeric_matrix(q_l, L, 1, "q_l")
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
        mu_kl[k, l] <- sum((u_ijkl[k, l, , ]^2) * X) / sum(u_ijkl[k, l, , ]^2)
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







# For chisquare distance mu_kl --------------------------------------------
chisquare.params <- function(X, K, L, n, d, p_ik, p_jl, d_ik, d_jl, q_k, q_l,
                                   assign = c("classify", "cluster"),
                                   itr.step = c("block", "row", "col")) {
  check_positive_integer(n, "n")
  check_positive_integer(d, "d")
  check_positive_integer(K, "K")
  check_positive_integer(L, "L")
  check_numeric_matrix(d_ik, n, K, "d_ik")
  check_numeric_matrix(d_jl, d, L, "d_jl")
  check_numeric_matrix(p_ik, n, K, "p_ik")
  check_numeric_matrix(p_jl, d, L, "p_jl")
  check_numeric_matrix(q_k, K, 1, "q_k")
  check_numeric_matrix(q_l, L, 1, "q_l")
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
  list(mu_kl=mu_kl)
}
