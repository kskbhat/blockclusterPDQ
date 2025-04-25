# initialize using "blockcluster" package
initialize_lbm <- function(X, K, L, blockdist, row_mem, col_mem) {
  if (blockdist %in% c("euclidean", "sqeuclidean", "gaussianpd", "tpd", "mahalanobis", "sqmahalanobis")) {
    coclust_result <- blockcluster::coclusterContinuous(X, nbcocluster = c(K, L))
  } else if (blockdist == "chisquare") {
    coclust_result <- blockcluster::coclusterContingency(X, nbcocluster = c(K, L))
  } else if (blockdist == "nominal") {
    coclust_result <- blockcluster::coclusterCategorical(X, nbcocluster = c(K, L))
  } else if (blockdist == "ordinal") {
    stop("Not Added ordinal Initialisation in l4bm Initialisation")
  } else {
    stop("Invalid blockdist for lbm initialization")
  }
  list(p_ik = coclust_result@rowposteriorprob, p_jl = coclust_result@colposteriorprob)
}

# initialize using "FPDclustering" package
initialize_pdq <- function(X, K, L, blockdist, row_mem, col_mem) {
  if (blockdist %in% c("euclidean", "sqeuclidean", "gaussianpd", "tpd", "mahalanobis", "sqmahalanobis")) {
    row_result <- FPDclustering::PDQ(X, K)
    col_result <- FPDclustering::PDQ(t(X), L)
  } else if (blockdist == "chisquare") {
    row_result <- FPDclustering::PDQ(X, K, dist = "chi")
    col_result <- FPDclustering::PDQ(t(X), L, dist = "chi")
  } else if (blockdist == "nominal") {
    row_result <- FPDclustering::PDQ(X, K, dist = "gower", cat = 1:ncol(X))
    col_result <- FPDclustering::PDQ(t(X), L, dist = "gower", cat = 1:ncol(X))
  } else if (blockdist == "ordinal") {
    row_result <- FPDclustering::PDQ(X, K, dist = "gower", ord = 1:ncol(X))
    col_result <- FPDclustering::PDQ(t(X), L, dist = "gower", ord = 1:ncol(X))
  } else {
    stop("Invalid blockdist for pdq initialization")
  }
  list(p_ik = row_result$probability, p_jl = col_result$probability)
}

initialize_input <- function(X, K, L, blockdist, row_mem, col_mem) {
  # pending class assignment for row_mem and col_mem
  list(p_ik = row_mem, p_jl = col_mem)
}


initialize_random <- function(X, K, L, blockdist, row_mem, col_mem) {
  p_ik <- matrix(runif(nrow(X) * K), nrow(X), K)
  p_ik <- t(apply(p_ik, 1, function(row) row / sum(row)))
  p_jl <- matrix(runif(ncol(X) * L), ncol(X), L)
  p_jl <- t(apply(p_jl, 1, function(row) row / sum(row)))
  list(p_ik = p_ik, p_jl = p_jl)
}
