method.DPDQ <- function(X, K, L, n, d, p_ik_hat, d_ik, q_k, p_jl_hat, d_jl, q_l, blockdist, params, threshold, iter.max, convergeby, assign, pdtype) {

  # Create function names for distance and parameter calculations
  distance_blockdist <- paste0(blockdist, ".blockdist")
  blockdist_params <- paste0(blockdist, ".params")
  converge_by_func <- paste0("converged.", convergeby)

  p_ijkl = update_p_ijkl(p_ik_hat, p_jl_hat,K, L, n, d)
  q_kl = update_q_kl(q_k,q_l)
  # Calculate distance matrix
  d_ijkl <- do.call(distance_blockdist, list(X, K, L, n, d, params))

  # Initialize loss function
  OBJ_ij = update_OBJ_ij(K,L,n,d,p_ijkl,d_ijkl,q_kl)
  OBJ_ij_old = OBJ_ij + 2 * threshold
  OBJ_itr = OBJ_ij_old
  diff = abs(OBJ_ij - OBJ_ij_old)

  converged <- FALSE

  row_label <- apply(p_ik_hat, 1, which.max)
  col_label <- apply(p_jl_hat, 1, which.max)
  KL = length(unique(row_label))*length(unique(col_label))

  # iteration loop
  itr = 0

  while (abs(OBJ_ij - OBJ_ij_old) > threshold && itr < iter.max) {

    itr = itr + 1
    OBJ_itr[itr+1] = OBJ_ij
    OBJ_ij_old = OBJ_ij

    # Row clustering phase ----------------------------------------------------
    # Initialize row loss function
    OBJ_i = update_OBJ_i(K, n, p_ik_hat,d_ik,q_k)
    OBJ_i_old = OBJ_i + 2 * threshold

    # iteration loop
    itr_r = 0

    while (abs(OBJ_i - OBJ_i_old) > threshold && itr_r < iter.max) {

      itr_r = itr_r + 1
      OBJ_i_old = OBJ_i

      # Row clustering phase ----------------------------------------------------
      # Update distances and membership probabilities
      d_ik <- update_d_ik(K, L, n, d, p_jl_hat, d_ijkl, q_l)

      if (pdtype == "pdq"){
        q_k <- update_q_k(n, K, d_ik, p_ik_hat)
      }

      p_ik <- update_p_ik_bhat(n, K, d_ik, q_k)
      p_ik_hat <- if (assign == "classify") p.tilde(p_ik) else p_ik

      params <- do.call(blockdist_params, list(X, K, L, n, d, p_ik_hat, p_jl_hat, d_ik, d_jl, q_k, q_l, assign, itr.step = "block"))
      # Calculate distance matrix
      d_ijkl <- do.call(distance_blockdist, list(X, K, L, n, d, params))


      OBJ_i = update_OBJ_i(K, n, p_ik_hat, d_ik, q_k)
    }
    # Column clustering phase ----------------------------------------------------
    # Initialize column loss function
    OBJ_j = update_OBJ_j(L, d, p_jl_hat,d_jl, q_l)
    OBJ_j_old = OBJ_j + 2 * threshold

    # iteration loop
    itr_c = 0

    while (abs(OBJ_j - OBJ_j_old) > threshold && itr_c < iter.max) {

      itr_c = itr_c + 1
      OBJ_j_old = OBJ_j
      d_jl <- update_d_jl(K, L, n, d, p_ik_hat, d_ijkl, q_k)

      if (pdtype == "pdq"){
        q_l <- update_q_l(d, L, d_jl, p_jl_hat)
      }

      p_jl <- update_p_jl_bhat(d, L, d_jl, q_l)
      p_jl_hat <- if (assign == "classify") p.tilde(p_jl) else p_jl

      params <- do.call(blockdist_params, list(X, K, L, n, d, p_ik_hat, p_jl_hat, d_ik, d_jl, q_k, q_l, assign, itr.step = "block"))
      # Calculate distance matrix
      d_ijkl <- do.call(distance_blockdist, list(X, K, L, n, d, params))

      OBJ_j = update_OBJ_j(L, d, p_jl_hat,d_jl, q_l)
    }

    params <- do.call(blockdist_params, list(X, K, L, n, d, p_ik_hat, p_jl_hat, d_ik, d_jl, q_k, q_l, assign, itr.step = "block"))
    p_ijkl = update_p_ijkl(p_ik_hat, p_jl_hat,K, L, n, d)
    q_kl = update_q_kl(q_k,q_l)

    # Calculate distance matrix
    d_ijkl <- do.call(distance_blockdist, list(X, K, L, n, d, params))

    OBJ_ij = update_OBJ_ij(K,L,n,d,p_ijkl,d_ijkl,q_kl)
    row_label <- apply(p_ik_hat, 1, which.max)
    col_label <- apply(p_jl_hat, 1, which.max)
    KL[itr+1] = length(unique(row_label))*length(unique(col_label))
    diff[itr+1] = abs(OBJ_ij - OBJ_ij_old)
    converged <- abs(OBJ_ij - OBJ_ij_old) <= threshold
  }

  # Prepare output
  center_obj_list <- list(OBJ_itr = OBJ_itr, diff = round(diff,2) , KL = round(KL))
  out <- list(
    data = X, K = K, L = L, row_mem = row_label, col_mem = col_label,
    row_mem_prob = p_ik_hat, col_mem_prob = p_jl_hat, row_dist = d_ik, col_dist = d_jl,
    rowclust_size = q_k[, 1], colclust_size = q_l[, 1], params = params,
    center_obj_list = center_obj_list, iterations = itr+1, converged = converged)
  cat("No. of iterations",itr+1)
  return(out)
}
