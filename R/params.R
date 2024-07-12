

# To update q_k -----------------------------------------------------------
update_q_k = function(n,K,d_ik,p_ik){
  q_k = matrix(nrow = K, ncol = 1)
  for(k in 1:K) {
    q_k[k,1]<-(n*sqrt(sum(d_ik[,k]*(p_ik[,k]^2))))/sum(sqrt(colSums((d_ik*(p_ik^2)))))
  }
  q_k
}

# To update q_k_array -----------------------------------------------------
update_q_k_array = function(q_k){
  q_k_array = array(matrix(q_k,nrow=K,ncol=L,byrow = FALSE),dim=c(K,L,n,d))
  q_k_array
}

# To update q_l -----------------------------------------------------------
update_q_l = function(d,L,d_jl,p_jl){
  q_l = matrix(nrow = L, ncol = 1)
  for(l in 1:L) {
    q_l[l,1]<-(d*sqrt(sum(d_jl[,l]*(p_jl[,l]^2))))/sum(sqrt(colSums((d_jl*(p_jl^2)))))
  }
}

# To update q_l_array -----------------------------------------------------
update_q_l_array = function(q_l){
  q_l_array = array(matrix(q_l,nrow=K,ncol=L,byrow = TRUE),dim=c(K,L,n,d))
  q_l_array
}

# To update p_ik ----------------------------------------------------------

update_p_ik_v1 = function(n,K,d_ik,q_k){
  p_ik.num<-matrix(nrow = n,ncol = K)
  for(k in 1:K) {
    for(i in 1:n) {
      p_ik.num[i,k]<-prod(d_ik[i,-k])/prod(as.vector(q_k)[-k])
    }
  }
  p_ik.den<-rowSums(p_ik.num)
  p_ik<-p_ik.num/p_ik.den
  p_ik
}


update_p_ik_v2 = function(n,K,d_ik,q_k){
#Pending
  }

# To update p_ik_array ----------------------------------------------------

update_p_ik_array = function(p_ik,K,L,n,d){

  p_ik_array = array(NA,dim=c(K,L,n,d))
  for (l in 1:L) {
    for (j in 1:d) {
      p_ik_array[,l,,j]=t(p_ik)
    }
  }
  p_ik_array
}


# To update p_jl ----------------------------------------------------------
update_p_jl_v1 = function(d,L,d_ik,q_k){
  p_jl.num<-matrix(nrow = d,ncol = L)
  for(l in 1:L) {
    for(j in 1:d) {
      p_jl.num[j,l]<-prod(d_jl[j,-l])/prod(as.vector(q_l)[-l])
    }
  }
  p_jl.den<-rowSums(p_jl.num)
  p_jl<-p_jl.num/p_jl.den
  p_jl
}

update_p_jl_v2 = function(d,L,d_ik,q_k){
#pending
}

# To update p_jl_array ----------------------------------------------------

update_p_jl_array = function(p_jl,K,L,n,d){

  p_jl_array = array(NA,dim=c(K,L,n,d))
  for (k in 1:K) {
    for (i in 1:n) {
      p_jl_array[k,,i,]=t(p_jl)
    }
  }
  p_jl_array
}

# To update d_ik ----------------------------------------------------------
update_d_ik = function(n,K,p_jl_array,d_ijkl,q_l_array){

  p_jl2d_ijkl_by_q_l = (p_jl_array^2)*d_ijkl/q_l_array

  d_ik = matrix(nrow=n,ncol=K)
  for (i in 1:n) {
    for (k in 1:K) {
      d_ik[i,k] = sum(p_jl2d_ijkl_by_q_l[k,,i,])
    }
  }
  d_ik
}

# To update d_jl ----------------------------------------------------------
update_d_jl = function(d,L,p_ik_array,d_ijkl,q_k_array){
  d_jl = matrix(nrow=d,ncol=L)

  p_ik2d_ijkl_by_q_k = (p_ik_array^2)*d_ijkl/q_k_array

  for (j in 1:d) {
    for (l in 1:L) {
      d_jl[j,l] = sum(p_ik2d_ijkl_by_q_k[,l,,j])
    }
  }
  d_jl
}

# To update JDF_i ----------------------------------------------------------
#v1
#v2
#pending

# To update JDF_j ----------------------------------------------------------
#v1
#v2
#pending

# To update JDF_ij ----------------------------------------------------------
#v1
#v2
#pending

# For euclidean distance mu_kl --------------------------------------------
euclidean.params.mu_kl <- function(X, K, L, p_ik, p_jl, d_ik, d_jl, q_k, q_l,
                             assign = c("classify", "cluster"),
                             itr.step = c("block", "row", "col")) {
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
  mu_kl
}







# For chisquare distance mu_kl --------------------------------------------
chisquare.params.mu_kl <- function(X, K, L, p_ik, p_jl, d_ik, d_jl, q_k, q_l,
                             assign = c("classify", "cluster"),
                             itr.step = c("block", "row", "col")) {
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
  mu_kl
}
