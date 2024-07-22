#' Latent Block Probabilistic Distance Clustering
#'
#' This function performs Latent Block Probabilistic Distance Clustering on the input data matrix `X`.
#'
#' @param X Input data as a matrix.
#' @param K Integer value specifying the number of row clusters.
#' @param L Integer value specifying the number of column clusters.
#' @param method Character string specifying the algorithm used for clustering. Options are "BEM1", "BEM2", "FDKM".
#' @param distance Character string specifying the distance metric to be used for calculating block cluster distance.
#'                 Options are "euclidean", "chisquare", "guassianpd", "tpd", "ordinal", and "nominal".
#' @param pdtype Character string specifying the pd principle assumption. Options are "pdq" and "pd".
#' @param assign Character string specifying assignment type. Options are "classify" and "cluster".
#' @param threshold Numeric value specifying the threshold to stop iterations in all row, column, and block cluster levels.
#' @param iter.max Integer value specifying the maximum number of iterations in all row, column, and block cluster levels.
#' @param initialize Character string specifying the algorithm used to initialize row and column membership probability matrices.
#'                   Options are "lbm", "pdqclust", and "input".
#' @param row_mem Initial row membership probability matrix when `initialize == "input"`.
#' @param col_mem Initial column membership probability matrix when `initialize == "input"`.
#'
#' @return A list containing:
#' \item{row_membership}{Row membership probability matrix.}
#' \item{col_membership}{Column membership probability matrix.}
#' \item{block_distances}{Block cluster distances.}
#' \item{iterations}{Number of iterations performed.}
#' \item{converged}{Logical indicating if the algorithm converged.}
#'
#' @references
#' Author, A. A., Author, B. B., & Author, C. C. (Year). Title of the paper. \emph{Journal Name}, \bold{Volume(Issue)}, pages. \url{https://doi.org/xx.xxx/yyyy}
#'
#' @export
#'
#' @examples
#' # Example usage:
#' X <- matrix(runif(100), nrow = 10, ncol = 10)
#' result <- LBPDQ(X, K = 3, L = 2, distance = "euclidean", pdtype = "pdq", assign = "cluster")
#' print(result)
LBPDQ <- function(X,
                  K,
                  L,
                  method = c("BEM1","BEM2","FDKM"),
                  distance = c("euclidean", "chisquare", "guassianpd", "tpd", "ordinal", "nominal"), # Blcok distance
                  pdtype = c("pdq", "pd"),
                  assign = c("classify", "cluster"),
                  threshold = 0.01,
                  iter.max = 100,
                  initialize = c("lbm", "pdqclust", "input"),
                  row_mem = NULL,
                  col_mem = NULL) {
  # START

  # Importing subsidiary R scripts -------------------------------------------
  # source("R/params.R") # has functions for updates block distances
  # source("R/blockdist.R") # has functions for updates block distance parameters
  # source("R/helpers.R") # has other helpful functions for this algorithm

  # Variable Information used in algorithm ----------------------------------------------------
  # p_ijkl = block cluster membership probability i.e., p_kl(x_ij)
  # p_ik = row cluster membership probability i.e., p_k.(x_i.)
  # p_jl = column cluster membership probability i.e., p_.l(x_.j)
  # d_ijkl = block cluster distance i.e., d_kl(x_ij)
  # d_ik = row cluster distance i.e., d_k.(x_i.)
  # d_jl = column cluster distance i.e., d_.l(x_.j)
  # q_k = row cluster size i.e., q_k.
  # q_l = column cluster size i.e., q_.l

  # install and Load the required packages ----------------------------------
  # Packages Details
  # "FPDclustering","blockcluster" packages used for initialisation
  # "rootSolve" packages used for solving [ADD]

  # list.of.packages <- c("FPDclustering","blockcluster","rootSolve")
  # new.packages <- list.of.packages[!(list.of.packages %in% installed.packages()[,"Package"])]
  # if(length(new.packages)) {install.packages(new.packages)}
  #
  # invisible(lapply(list.of.packages, require, character.only = TRUE))

  # Checking input arguments ------------------------------------------------

  # Check if X is a matrix
  if (!is.matrix(X)) {
    stop("Input 'X' is not a matrix. Please provide a data matrix for LBPDQ.")
  }

  # Get the number of rows and columns of the data
  n <- nrow(X)
  d <- ncol(X)

  # Check if K is a positive integer less than n and greater than 2
  if (K < 2 || K >= n || K - round(K) != 0) {
    stop("Invalid value for K. K must be a positive integer less than the number of rows.")
  }

  # Check if L is a positive integer less than d and greater than 2
  if (L < 2 || L >= d || L - round(L) != 0) {
    stop("Invalid value for L. L must be a positive integer less than the number of columns.")
  }

  # Valid method
  method <- match.arg(method)


  # Valid distance
  blockdist <- match.arg(distance)
  blockdist <- distance
  # Check if all values in X are positive integers when distance is chi, ordinal amd nominal
  if (blockdist %in% c("chisquare", "ordinal", "nominal") && (any(X < 0) || any(X - round(X) != 0))) {
    stop("All values in 'X' must be positive integers when distance is 'chisquare', 'ordinal', 'nominal'.")
  }

  # Valid pdtype
  pdtype <- match.arg(pdtype)

  # Valid assign
  assign <- match.arg(assign)

  # Ensure threshold is numeric
  if (!is.numeric(threshold)) {
    stop("Invalid threshold value. Please provide a numeric value.")
  }

  # Ensure iter.max is a positive integer
  if (iter.max <= 0 || iter.max != as.integer(iter.max)) {
    stop("Invalid iter.max value. Please provide a positive integer value.")
  }

  # Valid initialize
  initialize <- match.arg(initialize)

  # Check input values if initialize is "input"
  if (initialize == "input") {
    # Check if row_mem and col_mem are provided and have the correct dimensions
    if (is.null(row_mem) || is.null(col_mem) || nrow(row_mem) != n || ncol(row_mem) != K || nrow(col_mem) != d || ncol(col_mem) != L) {
      stop("When initialize is 'input', row_mem should be an n [row in X] x K matrix and col_mem should be a d [col in X] x L matrix.")
    }

    # Check if the sum of all elements in each row of row_mem is equal to 1
    if (!all(round(rowSums(row_mem)) == 1)) {
      stop("The sum of elements in each row of row_mem should be equal to 1.")
    }

    # Check if the sum of all elements in each row of col_mem is equal to 1
    if (!all(round(rowSums(col_mem)) == 1)) {
      stop("The sum of elements in each row of col_mem should be equal to 1.")
    }
  }

  eps <- .Machine$double.xmin
  rmax <- .Machine$double.xmax

  name.distance <- paste(noquote(blockdist))
  name.K <- paste(deparse(K))
  name.L <- paste(deparse(L))
  name.assign <- paste(noquote(assign))
  cat("-------------------------------------------------------------------------------------")
  cat("\nLBPDQ:", name.assign, name.distance, "distance with", name.K, "row clusters and", name.L, "column clusters\n")
  cat("-------------------------------------------------------------------------------------\n")


  # Initialisation of parameters based on initialize method -----------------
  # Example usage of the initialize_parameters function
  initialize_method <- paste0("initialize_", initialize)
  initialize_result  <- do.call(initialize_method, list(X, K, L, blockdist, row_mem, col_mem))

  # Extract the initialized parameters
  p_ik_hat <- initialize_result$p_ik
  p_jl_hat <- initialize_result$p_jl

  #pending: is matrix needed _label
  row_label <- matrix(apply(p_ik, 1, which.max), ncol = 1)
  col_label <- matrix(apply(p_jl, 1, which.max), ncol = 1)

  if (pdtype == "pd") {
    q_k <- as.matrix(rep(1, K))
    q_l <- as.matrix(rep(1, L))
  } else if (pdtype == "pdq") {
    q_k <- as.matrix(table(row_label))
    q_l <- as.matrix(table(col_label))
  }

  # Validity of Initialization
  if (nrow(q_k) < K || nrow(q_l) < L) {
    stop(paste(noquote(initialize), "Initialize method producing empty block clusters. Use another method or input the values of row_mem and col_mem in the function."))
  }

  # Fixing row column marginal distances as 1
  d_ik <- matrix(1, nrow = n, ncol = K)
  d_jl <- matrix(1, nrow = d, ncol = L)

  if (assign == "classify") {
    p_ik_hat <- p.tilde(p_ik)
    p_jl_hat <- p.tilde(p_jl)
  } else {
    p_ik_hat <- p_ik
    p_jl_hat <- p_jl
  }

  # Update theta_kl_b -------------------------------------------------------
  blockdist = "euclidean"
  blockdist.params <- paste0(blockdist, ".params")

  params <- do.call(blockdist.params, list(X, K, L, n, d, p_ik_hat, p_jl_hat, d_ik, d_jl, q_k, q_l, assign, itr.step = "block"))

  mu_kl_b = params$mu_kl


  # Algorithm Method --------------------------------------------------------


  # some empty arrays and lists to store outputs
  mu_kl_b_list <- list()
  mu_kl_r_masterlist <- list()
  mu_kl_r_list <- list()
  mu_kl_c_masterlist <- list()
  mu_kl_c_list <- list()

  # Block clustering --------------------------------------------------------
  for (block.itr in 1:iter.max) {
    mu_kl_b_list[block.itr] <- mu_kl_b

    #initial row iteration block centre matrix theta_kl_b
    mu_kl_r = mu_kl_b

    # Row clustering ----------------------------------------------------------
    for (row.itr in 1:iter.max) {

      mu_kl_r_list[row.itr] <- mu_kl_r


    }

  }











    # Repeat block clustering until converges ---------------------------------

    block.itr <- block.itr + 1
    if (block.itr > iter.max || ADD) {
      break
    }

  # END
}





























# my_clustering_function <- function(data, n_clusters, method = c("algorithm1", "algorithm2", "algorithm3"), ...) {
#   method <- match.arg(method)
#
#   result <- switch(method,
#                    algorithm1 = {
#                      # Code for algorithm 1
#                      structure(list(clusters = clusters, additional_info = info1), class = "clustering_algorithm1")
#                    },
#                    algorithm2 = {
#                      # Code for algorithm 2
#                      structure(list(clusters = clusters, additional_info = info2), class = "clustering_algorithm2")
#                    },
#                    algorithm3 = {
#                      # Code for algorithm 3
#                      structure(list(clusters = clusters, additional_info = info3), class = "clustering_algorithm3")
#                    },
#                    stop("Invalid method selected."))
#
#   return(result)
# }
#
# # Example methods to handle different output classes
# print.clustering_algorithm1 <- function(x) {
#   print("Output from algorithm 1")
#   print(x$clusters)
# }
#
# print.clustering_algorithm2 <- function(x) {
#   print("Output from algorithm 2")
#   print(x$clusters)
# }
#
# print.clustering_algorithm3 <- function(x) {
#   print("Output from algorithm 3")
#   print(x$clusters)
# }
