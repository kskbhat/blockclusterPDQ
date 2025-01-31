method.FDKM <- function(X, K, L, n, d, p_ik_hat, d_ik, q_k, p_jl_hat, d_jl, q_l, JDF_ij, blockdist, params, threshold, iter.max, convergeby, convergeusing, assign) {
  # Initialize lists and vectors
  center_b_list <- list(params$mu_kl)
  jdf_b <- c(sum(JDF_ij))
  diff = NA

  row_label <- apply(p_ik_hat, 1, which.max)
  col_label <- apply(p_jl_hat, 1, which.max)
  KL = length(unique(row_label))*length(unique(col_label))


  # Create function names for distance and parameter calculations
  distance_blockdist <- paste0(blockdist, ".blockdist")
  blockdist_params <- paste0(blockdist, ".params")
  converge_by_func <- paste0("converged.", convergeby)

  converged <- FALSE

  # Main iteration loop
  for (b in 1:iter.max) {
    # Calculate distance matrix
    d_ijkl <- do.call(distance_blockdist, list(X, K, L, n, d, params))

    # Update distances and membership probabilities
    d_ik <- update_d_ik(K, L, n, d, p_jl_hat, d_ijkl, q_l)

    q_k <- update_q_k(n, K, d_ik, p_ik_hat)

    p_ik <- update_p_ik_bhat(n, K, d_ik, q_k)
    p_ik_hat <- if (assign == "classify") p.tilde(p_ik) else p_ik

    d_jl <- update_d_jl(K, L, n, d, p_ik_hat, d_ijkl, q_k)

    q_l <- update_q_l(d, L, d_jl, p_jl_hat)

    p_jl <- update_p_jl_bhat(d, L, d_jl, q_l)
    p_jl_hat <- if (assign == "classify") p.tilde(p_jl) else p_jl

    # Update JDFs and block distance function
    JDF_i <- update_JDF_i(K, n, p_ik_hat, d_ik, q_k)
    JDF_j <- update_JDF_j(L, d, p_jl_hat, d_jl, q_l)
    jdf_b[b + 1] <- sum(update_JDF_ij_simple(JDF_i, JDF_j))

    params <- do.call(blockdist_params, list(X, K, L, n, d, p_ik_hat, p_jl_hat, d_ik, d_jl, q_k, q_l, assign, itr.step = "block"))
    center_b_list[[b + 1]] <- params$mu_kl

    # Convergence check
    if (convergeusing == "JDF") {
      object <- jdf_b[b + 1]
      object_1 <- jdf_b[b]
      object_2 <- if (b >= 3) jdf_b[b - 1] else NULL
    } else if (convergeusing == "center") {
      object <- center_b_list[[b + 1]]
      object_1 <- center_b_list[[b]]
      object_2 <- if (b >= 3) center_b_list[[b - 1]] else NULL
    }
    con = do.call(converge_by_func, list(b, object, object_1, object_2, threshold))
    diff[b + 1]= con$diff

    # Assign cluster labels
    row_label <- apply(p_ik_hat, 1, which.max)
    col_label <- apply(p_jl_hat, 1, which.max)
    KL[b + 1] = length(unique(row_label))*length(unique(col_label))

    if (con$converged_logic) {
      converged <- TRUE
      break
    }
  }



  # Prepare output
  center_jdf_list <- list(center_itr = center_b_list, jdf_itr = jdf_b, diff = round(diff,2) , KL = round(KL))
  out <- list(
    data = X, K = K, L = L, row_mem = row_label, col_mem = col_label,
    row_mem_prob = p_ik_hat, col_mem_prob = p_jl_hat, row_dist = d_ik, col_dist = d_jl,
    rowclust_size = q_k[, 1], colclust_size = q_l[, 1], params = params,
    center.jdf_list = center_jdf_list, iterations = b, converged = converged)

  return(out)
}

method.PDBQ <- function(X, K, L, n, d, p_ik_hat, d_ik, q_k, p_jl_hat, d_jl, q_l, JDF_ij, blockdist, params, threshold, iter.max, assign) {
  # Initialize lists and vectors
  center_b_list <- list(params$mu_kl)
  jdf_b <- c(sum(JDF_ij))

  row_label <- apply(p_ik_hat, 1, which.max)
  col_label <- apply(p_jl_hat, 1, which.max)
  KL = length(unique(row_label))*length(unique(col_label))


  # Create function names for distance and parameter calculations
  distance_blockdist <- paste0(blockdist, ".blockdist")
  blockdist_params <- paste0(blockdist, ".params")

  converged <- FALSE

  # Main iteration loop
  for (b in 1:iter.max) {
    # Calculate distance matrix
    d_ijkl <- do.call(distance_blockdist, list(X, K, L, n, d, params))

    # Update distances and membership probabilities
    d_ik <- update_d_ik(K, L, n, d, p_jl_hat, d_ijkl, q_l)

    q_k <- update_q_k(n, K, d_ik, p_ik_hat)

    p_ik <- update_p_ik_bhat(n, K, d_ik, q_k)
    p_ik_hat <- if (assign == "classify") p.tilde(p_ik) else p_ik

    d_jl <- update_d_jl(K, L, n, d, p_ik_hat, d_ijkl, q_k)

    q_l <- update_q_l(d, L, d_jl, p_jl_hat)

    p_jl <- update_p_jl_bhat(d, L, d_jl, q_l)
    p_jl_hat <- if (assign == "classify") p.tilde(p_jl) else p_jl

    # Update JDFs and block distance function
    JDF_i <- update_JDF_i(K, n, p_ik_hat, d_ik, q_k)
    JDF_j <- update_JDF_j(L, d, p_jl_hat, d_jl, q_l)
    jdf_b[b + 1] <- sum(update_JDF_ij_simple(JDF_i, JDF_j))

    params <- do.call(blockdist_params, list(X, K, L, n, d, p_ik_hat, p_jl_hat, d_ik, d_jl, q_k, q_l, assign, itr.step = "block"))
    center_b_list[[b + 1]] <- params$mu_kl

    # Assign cluster labels
    row_label <- apply(p_ik_hat, 1, which.max)
    col_label <- apply(p_jl_hat, 1, which.max)
    KL[b + 1] = length(unique(row_label))*length(unique(col_label))

    if (jdf_b[b + 1] < threshold) {
      converged <- TRUE
      break
    }
  }



  # Prepare output
  center_jdf_list <- list(center_itr = center_b_list, jdf_itr = jdf_b, KL = round(KL))
  out <- list(
    data = X, K = K, L = L, row_mem = row_label, col_mem = col_label,
    row_mem_prob = p_ik_hat, col_mem_prob = p_jl_hat, row_dist = d_ik, col_dist = d_jl,
    rowclust_size = q_k[, 1], colclust_size = q_l[, 1], params = params,
    center.jdf_list = center_jdf_list, iterations = b, converged = converged)

  return(out)
}
