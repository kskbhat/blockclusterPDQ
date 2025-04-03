# # Initialize row loss function
# OBJ_i = update_OBJ_i(K, n, p_ik,d_ik,q_k)
# OBJ_i_old = OBJ_i + 2 * threshold
# OBJ_i_itr = OBJ_i_old
# diff = abs(OBJ_i - OBJ_i_old)
#
# # iteration loop
# itr_r = 0
#
# while (abs(OBJ_i - OBJ_i_old) > threshold && itr_r < iter.max) {
#
#   itr_r = itr_r + 1
#   OBJ_i_itr[itr_r+1] = OBJ_i
#   OBJ_i_old = OBJ_i
#
#   # Row clustering phase ----------------------------------------------------
#   # Update distances and membership probabilities
#   d_ik <- update_d_ik(K, L, n, d, p_jl_hat, d_ijkl, q_l)
#
#   if (pdtype == "pdq"){
#     q_k <- update_q_k(n, K, d_ik, p_ik_hat)
#   }
#
#   p_ik <- update_p_ik_bhat(n, K, d_ik, q_k)
#   p_ik_hat <- if (assign == "classify") p.tilde(p_ik) else p_ik
#
#   # # Column clustering phase ----------------------------------------------------
#   # d_jl <- update_d_jl(K, L, n, d, p_ik_hat, d_ijkl, q_k)
#   #
#   # if (pdtype == "pdq"){
#   #   q_l <- update_q_l(d, L, d_jl, p_jl_hat)
#   # }
#   #
#   # p_jl <- update_p_jl_bhat(d, L, d_jl, q_l)
#   # p_jl_hat <- if (assign == "classify") p.tilde(p_jl) else p_jl
#
#   p_ijkl = update_p_ijkl(p_ik_hat, p_jl_hat,K, L, n, d)
#   q_kl = update_q_kl(q_k,q_l)
#   # Calculate distance matrix
#   d_ijkl <- do.call(distance_blockdist, list(X, K, L, n, d, params))
#
#   OBJ_i = update_OBJ_i(K, n, p_ik, d_ik, q_k)
# }
#
#
# while (abs(OBJ_i - OBJ_i_old) > threshold && itr_r < iter.max) {
#
#   itr_r = itr_r + 1
#   OBJ_i_itr[itr_r+1] = OBJ_i
#   OBJ_i_old = OBJ_i
#
#   # Row clustering phase ----------------------------------------------------
#   # Update distances and membership probabilities
#   d_ik <- update_d_ik(K, L, n, d, p_jl_hat, d_ijkl, q_l)
#
#   if (pdtype == "pdq"){
#     q_k <- update_q_k(n, K, d_ik, p_ik_hat)
#   }
#
#   p_ik <- update_p_ik_bhat(n, K, d_ik, q_k)
#   p_ik_hat <- if (assign == "classify") p.tilde(p_ik) else p_ik
#
#   # # Column clustering phase ----------------------------------------------------
#   # d_jl <- update_d_jl(K, L, n, d, p_ik_hat, d_ijkl, q_k)
#   #
#   # if (pdtype == "pdq"){
#   #   q_l <- update_q_l(d, L, d_jl, p_jl_hat)
#   # }
#   #
#   # p_jl <- update_p_jl_bhat(d, L, d_jl, q_l)
#   # p_jl_hat <- if (assign == "classify") p.tilde(p_jl) else p_jl
#
#   p_ijkl = update_p_ijkl(p_ik_hat, p_jl_hat,K, L, n, d)
#   q_kl = update_q_kl(q_k,q_l)
#   # Calculate distance matrix
#   d_ijkl <- do.call(distance_blockdist, list(X, K, L, n, d, params))
#
#   OBJ_i = update_OBJ_i(K, n, p_ik, d_ik, q_k)
# }
