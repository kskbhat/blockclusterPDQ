method.PDBQJ <- function(X, K, L, n, d, p_ik_hat, q_k, p_jl_hat, q_l, blockdist, params, threshold, iter.max, convergeby, assign, pdtype) {

  # Create function names for distance and parameter calculations
  distance_blockdist <- paste0(blockdist, ".blockdist")
  blockdist_params <- paste0(blockdist, ".params")
  converge_by_func <- paste0("converged.", convergeby)

  p_ijkl = update_p_ijkl(p_ik_hat, p_jl_hat,K, L, n, d)
  q_kl = update_q_kl(q_k,q_l)
  # Calculate distance matrix
  d_ijkl <- do.call(distance_blockdist, list(X, K, L, n, d, params))

  # Initialize loss function
  JDF_ij = update_JDF_ij(K,L,n,d,p_ijkl,d_ijkl,q_kl)
  JDF_ij_old = JDF_ij + 2 * threshold
  JDF_itr = JDF_ij_old
  diff = abs(JDF_ij - JDF_ij_old)

  converged <- FALSE

  row_label <- apply(p_ik_hat, 1, which.max)
  col_label <- apply(p_jl_hat, 1, which.max)
  KL = length(unique(row_label))*length(unique(col_label))

  # iteration loop
  itr = 0

  while (abs(JDF_ij - JDF_ij_old) > threshold && itr < iter.max) {

    itr = itr + 1
    JDF_itr[itr+1] = JDF_ij
    JDF_ij_old = JDF_ij

    # Row clustering phase ----------------------------------------------------
    # Update distances and membership probabilities
    d_ik <- update_d_ik(K, L, n, d, p_jl_hat, d_ijkl, q_l)

    if (pdtype == "pdq"){
      q_k <- update_q_k(n, K, d_ik, p_ik_hat)
    }

    p_ik <- update_p_ik_bhat(n, K, d_ik, q_k)
    p_ik_hat <- if (assign == "classify") p.tilde(p_ik) else p_ik

    # Column clustering phase ----------------------------------------------------
    d_jl <- update_d_jl(K, L, n, d, p_ik_hat, d_ijkl, q_k)

    if (pdtype == "pdq"){
      q_l <- update_q_l(d, L, d_jl, p_jl_hat)
    }

    p_jl <- update_p_jl_bhat(d, L, d_jl, q_l)
    p_jl_hat <- if (assign == "classify") p.tilde(p_jl) else p_jl

    p_ijkl = update_p_ijkl(p_ik_hat, p_jl_hat,K, L, n, d)
    q_kl = update_q_kl(q_k,q_l)
    params <- do.call(blockdist_params, list(X, K, L, n, d, p_ik_hat, p_jl_hat, d_ijkl, q_k, q_l,params))
    # Calculate distance matrix
    d_ijkl <- do.call(distance_blockdist, list(X, K, L, n, d, params))

    JDF_ij = update_JDF_ij(K,L,n,d,p_ijkl,d_ijkl,q_kl)
    row_label <- apply(p_ik_hat, 1, which.max)
    col_label <- apply(p_jl_hat, 1, which.max)
    KL[itr+1] = length(unique(row_label))*length(unique(col_label))
    diff[itr+1] = abs(JDF_ij - JDF_ij_old)
    converged <- abs(JDF_ij - JDF_ij_old) <= threshold
  }

  # Prepare output
  center_JDF_list <- list(JDF_itr = JDF_itr, diff = round(diff,2) , KL = round(KL))
  out <- list(
    data = X, K = K, L = L, row_mem = row_label, col_mem = col_label,
    row_mem_prob = p_ik_hat, col_mem_prob = p_jl_hat, row_dist = d_ik, col_dist = d_jl,
    rowclust_size = q_k[, 1], colclust_size = q_l[, 1], params = params,
    center_JDF_list = center_JDF_list, iterations = itr+1, converged = converged)
  cat("No. of iterations",itr+1)
  if(!converged){cat("Convergence not reached")}
  return(out)
}
