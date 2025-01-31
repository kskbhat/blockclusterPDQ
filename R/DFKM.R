FKM <- function(X, m, c) {
  conv <- 1e-6
  n <- nrow(X)
  p <- ncol(X)

  # Centering and normalizing the dataset
  Jm <- diag(n) - matrix(1, n, n) / n
  X <- Jm %*% X / apply(X, 2, sd)

  # Initialize membership matrix U
  Y <- matrix(runif(n * c), n, c)
  U <- matrix(0, n, c)
  for (i in 1:n) {
    U[i, ] <- Y[i, ] / sum(Y[i, ])
  }

  # Compute initial cluster centers H
  H <- matrix(0, c, p)
  for (r in 1:c) {
    for (j in 1:p) {
      H[r, j] <- sum((U[, r]^m) * X[, j]) / sum(U[, r]^m)
    }
  }

  # Compute initial distances D
  D <- matrix(0, n, c)
  for (i in 1:n) {
    for (r in 1:c) {
      D[i, r] <- sum((X[i, ] - H[r, ])^2)
    }
  }

  iter <- 0
  Uold <- U + 1
  while (sum((Uold - U)^2) > conv) {
    Uold <- U
    iter <- iter + 1

    # Update cluster centers H
    for (r in 1:c) {
      for (j in 1:p) {
        H[r, j] <- sum((U[, r]^m) * X[, j]) / sum(U[, r]^m)
      }
    }

    # Update distances D
    for (i in 1:n) {
      for (r in 1:c) {
        D[i, r] <- sum((X[i, ] - H[r, ])^2)
      }
    }

    # Update membership matrix U
    SUM <- numeric(n)
    for (i in 1:n) {
      for (r in 1:c) {
        SUM[i] <- SUM[i] + (1 / D[i, r])^(1 / (m - 1))
      }
    }
    for (i in 1:n) {
      for (r in 1:c) {
        U[i, r] <- (1 / D[i, r])^(1 / (m - 1)) / SUM[i]
      }
    }
  }

  return(list(U = U, H = H))
}


fobj <- function(X, H, U, V, m, l) {
  n <- nrow(X)
  p <- ncol(X)
  k <- nrow(H)
  c <- ncol(H)

  fun <- 0
  for (i in 1:n) {
    for (j in 1:p) {
      for (g in 1:k) {
        for (h in 1:c) {
          fun <- fun + ((X[i, j] - H[g, h])^2) * (U[i, g]^m) * (V[j, h]^l)
        }
      }
    }
  }

  return(fun)
}

DFKM <- function(X, k, c, m, l, stand, RS, conv, maxit) {
  # Inputs:
  # X: Data matrix
  # k: Number of clusters in unit partition
  # c: Number of clusters in variable partition
  # m: Fuzziness parameter for unit partition
  # l: Fuzziness parameter for variable partition
  # stand: Standardization flag (1 = yes)
  # RS: Number of random starts
  # conv: Convergence criterion
  # maxit: Maximum number of iterations

  # Outputs:
  # Uopt: Unit membership degree matrix
  # Vopt: Variable membership degree matrix
  # Hopt: Prototype matrix
  # LFV: Loss function values upon convergence

  n <- nrow(X)
  p <- ncol(X)
  fopt <- Inf
  LFV <- numeric(RS)

  # Standardization
  if (stand == 1) {
    Jm <- diag(n) - matrix(1, n, n) / n
    X <- Jm %*% X / apply(X, 2, sd)
  }

  for (rs in 1:RS) {
    # Rational starting point
    if (rs == 1) {
      U <- FKM(X, m, k)$U
      V <- FKM(t(X), l, c)$U
    } else {
      # Random starting point
      U <- matrix(runif(n * k), n, k)
      U <- t(apply(U, 1, function(row) row / sum(row)))
      V <- matrix(runif(p * c), p, c)
      V <- t(apply(V, 1, function(row) row / sum(row)))
    }

    su <- colSums(U^m)
    sv <- colSums(V^l)
    H <- diag(1 / su) %*% t(U^m) %*% X %*% (V^l) %*% diag(1 / sv)

    # Loss function value
    f <- fobj(X, H, U, V, m, l)
    fold <- f + 2 * conv

    # Iterative loop
    iter <- 0
    while (abs(f - fold) > conv && iter < maxit) {
      iter <- iter + 1
      fold <- f

      # Update U
      for (i in 1:n) {
        uD <- numeric(k)
        for (g in 1:k) {
          dig <- 0
          for (j in 1:p) {
            for (h in 1:c) {
              dig <- dig + (X[i, j] - H[g, h])^2 * (V[j, h]^l)
            }
          }
          uD[g] <- dig
        }
        U[i, ] <- (1 / uD)^(1 / (m - 1)) / sum((1 / uD)^(1 / (m - 1)))
      }

      # Update V
      for (j in 1:p) {
        vD <- numeric(c)
        for (h in 1:c) {
          djh <- 0
          for (i in 1:n) {
            for (g in 1:k) {
              djh <- djh + (X[i, j] - H[g, h])^2 * (U[i, g]^m)
            }
          }
          vD[h] <- djh
        }
        V[j, ] <- (1 / vD)^(1 / (l - 1)) / sum((1 / vD)^(1 / (l - 1)))
      }

      # Update H
      su <- colSums(U^m)
      sv <- colSums(V^l)
      H <- diag(1 / su) %*% t(U^m) %*% X %*% (V^l) %*% diag(1 / sv)

      # Loss function value
      f <- fobj(X, H, U, V, m, l)
    }

    LFV[rs] <- f
    # Check optimal solution
    if (f < fopt) {
      fopt <- f
      Uopt <- U
      Vopt <- V
      Hopt <- H
    }
  }
<<<<<<< HEAD
  row_class = apply(Uopt,MARGIN = 1,FUN = which.max)
  col_class = apply(Vopt,MARGIN = 1,FUN = which.max)
  return(list(Uopt = Uopt, Vopt = Vopt, Hopt = Hopt, LFV = fopt, row_class = row_class, col_class = col_class))
}


DFKM_lbm <- function(X, k, c, m, l, stand, conv, maxit) {
  require(blockcluster)
  # Inputs:
  # X: Data matrix
  # k: Number of clusters in unit partition
  # c: Number of clusters in variable partition
  # m: Fuzziness parameter for unit partition
  # l: Fuzziness parameter for variable partition
  # stand: Standardization flag (1 = yes)
  # conv: Convergence criterion
  # maxit: Maximum number of iterations

  # Outputs:
  # Uopt: Unit membership degree matrix
  # Vopt: Variable membership degree matrix
  # Hopt: Prototype matrix
  # LFV: Loss function values upon convergence

  n <- nrow(X)
  p <- ncol(X)
  fopt <- Inf

  # Standardization
  if (stand == 1) {
    Jm <- diag(n) - matrix(1, n, n) / n
    X <- Jm %*% X / apply(X, 2, sd)
  }
  lbm = coclusterContinuous(X,nbcocluster = c(k,c))
   U <- lbm@rowposteriorprob
   V <- lbm@colposteriorprob

    su <- colSums(U^m)
    sv <- colSums(V^l)
    H <- diag(1 / su) %*% t(U^m) %*% X %*% (V^l) %*% diag(1 / sv)

    # Loss function value
    f <- fobj(X, H, U, V, m, l)
    fold <- f + 2 * conv

    # Iterative loop
    iter <- 0
    while (abs(f - fold) > conv && iter < maxit) {
      iter <- iter + 1
      fold <- f

      # Update U
      for (i in 1:n) {
        uD <- numeric(k)
        for (g in 1:k) {
          dig <- 0
          for (j in 1:p) {
            for (h in 1:c) {
              dig <- dig + (X[i, j] - H[g, h])^2 * (V[j, h]^l)
            }
          }
          uD[g] <- dig
        }
        U[i, ] <- (1 / uD)^(1 / (m - 1)) / sum((1 / uD)^(1 / (m - 1)))
      }

      # Update V
      for (j in 1:p) {
        vD <- numeric(c)
        for (h in 1:c) {
          djh <- 0
          for (i in 1:n) {
            for (g in 1:k) {
              djh <- djh + (X[i, j] - H[g, h])^2 * (U[i, g]^m)
            }
          }
          vD[h] <- djh
        }
        V[j, ] <- (1 / vD)^(1 / (l - 1)) / sum((1 / vD)^(1 / (l - 1)))
      }

      # Update H
      su <- colSums(U^m)
      sv <- colSums(V^l)
      H <- diag(1 / su) %*% t(U^m) %*% X %*% (V^l) %*% diag(1 / sv)

      # Loss function value
      f <- fobj(X, H, U, V, m, l)
    }

    # Check optimal solution
    if (f < fopt) {
      fopt <- f
      Uopt <- U
      Vopt <- V
      Hopt <- H
    }
    row_class = apply(Uopt,MARGIN = 1,FUN = which.max)
    col_class = apply(Vopt,MARGIN = 1,FUN = which.max)
  return(list(Uopt = Uopt, Vopt = Vopt, Hopt = Hopt, LFV = fopt, row_class = row_class, col_class = col_class))
=======

  return(list(Uopt = Uopt, Vopt = Vopt, Hopt = Hopt, LFV = LFV))
>>>>>>> 4b310a3028f3449a86f3f307bb7e9afcbd6c452f
}
