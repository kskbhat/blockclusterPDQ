#' Latent Block Probabilistic Distance Clustering
#'
#' @param X Input data as matrix.
#' @param K Integer value specifying the number of column clusters.
#' @param L Integer value specifying the number of column clusters.
#' @param distance Character string specifying the distance metric to be used for calculating block cluster distance.
#' @param pdtype Character string specifying pd principle assumption.
#' @param assign Character string specifying assignment type.
#' @param threshold Numeric value specifying the threshold to stop iterations in all row, column and block cluster levels.
#' @param iter.max Integer value specifying the maximum number of iterations in all row, column and block cluster levels.
#' @param initialize 	Character string specifying algorithm used to initialize row and column membership probability matrix.
#' @param row_mem.prob Initial row membership probability matrix when initialize == "input".
#' @param col_mem.prob Initial column membership probability matrix when initialize == "input".
#'
#' @return
#' @export
#'
#' @examples
LBPDQ <- function(X,
                  K,
                  L,
                  distance = c("euclidean", "chisquare", "guassianpd", "tpd", "ordinal", "nominal"), # Blcok distance
                  pdtype = c("pdq", "pd"),
                  assign = c("classify", "cluster"),
                  threshold = 0.01,
                  iter.max = 100,
                  initialize = c("lbm", "pdqclust", "input"),
                  row_mem.prob = NULL,
                  col_mem.prob = NULL) {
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
    cat("Invalid value for K. K must be a positive integer less than n.\n")
    K <- as.integer(readline("Enter a new value for K: "))
  }

  # Check if L is a positive integer less than d and greater than 2
  if (L < 2 || L >= d || L - round(L) != 0) {
    cat("Invalid value for L. L must greater than 1 less than d.\n")
    L <- as.integer(readline("Enter a new value for L: "))
  }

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

  # Check if threshold is a numeric value
  if (!is.numeric(threshold)) {
    cat("Invalid threshold value. Please provide a numeric value.\n")
    threshold <- as.numeric(readline("Enter a valid threshold: "))
  }

  # Check if iter.max is positive integer
  if (iter.max < 0 || iter.max - round(iter.max) != 0) {
    cat("Invalid iter.max value. Please provide a positive integer value.\n")
    iter.max <- as.integer(readline("Enter a valid iter.max: "))
  }

  # Valid initialize
  initialize <- match.arg(initialize)

  # Check input values if initialize is "input"
  if (initialize == "input") {
    # Check if row_mem.prob and col_mem.prob are provided and have the correct dimensions
    if (is.null(row_mem.prob) || is.null(col_mem.prob) || nrow(row_mem.prob) != n || ncol(row_mem.prob) != K || nrow(col_mem.prob) != d || ncol(col_mem.prob) != L) {
      stop("When initialize is 'input', row_mem.prob should be an n [row in X] x K matrix and col_mem.prob should be a d [col in X] x L matrix.")
    }

    # Check if the sum of all elements in each row of row_mem.prob is equal to 1
    if (!all(round(rowSums(row_mem.prob)) == 1)) {
      stop("The sum of elements in each row of row_mem.prob should be equal to 1.")
    }

    # Check if the sum of all elements in each row of col_mem.prob is equal to 1
    if (!all(round(rowSums(col_mem.prob)) == 1)) {
      stop("The sum of elements in each row of col_mem.prob should be equal to 1.")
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
  if (initialize == "lbm") {
    if (blockdist %in% c("euclidean", "guassianpd", "tpd")) {
      coclust_result <- coclusterContinuous(X, nbcocluster = c(K, L))
    } else if (blockdist == "chisquare") {
      coclust_result <- coclusterContingency(X, nbcocluster = c(K, L))
    } else if (blockdist == "nominal") {
      coclust_result <- coclusterCategorical(X, nbcocluster = c(K, L))
    } else if (blockdist == "ordinal") {
      stop("Not Added ordinal Initialisation in lbm Initialisation")
    }
    p_ik <- coclust_result@rowposteriorprob
    p_jl <- coclust_result@colposteriorprob
  } else if (initialize == "pdqclust") {
    if (blockdist %in% c("euclidean", "guassianpd", "tpd")) {
      row_result <- PDQ(X, K)
      col_result <- PDQ(t(X), L)
    } else if (blockdist == "chisquare") {
      row_result <- PDQ(X, K, dist = "chi")
      col_result <- PDQ(t(X), L, dist = "chi")
    } else if (blockdist == "nominal") {
      row_result <- PDQ(X, K, dist = "gower", cat = 1:d)
      col_result <- PDQ(t(X), L, dist = "gower", cat = 1:d)
    } else if (blockdist == "ordinal") {
      row_result <- PDQ(X, K, dist = "gower", ord = 1:d)
      col_result <- PDQ(t(X), L, dist = "gower", ord = 1:d)
    }
    p_ik <- row_result$probability
    p_jl <- col_result$probability
  } else if (initialize == "pdqclust") {
    p_ik <- row_mem.prob
    p_jl <- col_mem.prob
  }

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
    stop(paste(noquote(assign), "Initialize method producing empty block clusters. Use another method or input the values of row_mem.prob and col_mem.prob in the function."))
  }

  # Fixing row column marginal distances as 1
  d_ik <- matrix(1, nrow = n, ncol = K)
  d_jl <- matrix(1, nrow = d, ncol = L)


  # Update theta_kl_b -------------------------------------------------------

  blockdist.params <- paste0(blockdist, ".params.mu_kl")

  mu_kl_b <- do.call(blockdist.params, list(X, K, L, p_ik, p_jl, d_ik, d_jl, q_k, q_l, assign, itr.step = "block"))


  # Block clustering --------------------------------------------------------

  # some empty arrays and lists to store outputs

  mu_kl_r_masterlist <- list()
  mu_kl_c_list <- list()
  mu_kl_c_masterlist <- list()


  # block iteration counter
  block.itr <- 1

  repeat {
    # Updating initial theta_kl_r ---------------------------------------------
    # block iteration counter
    row.itr <- 1

    mu_kl_b <- mu_kl_r

    mu_kl_r_list <- list(mu_kl_r)










    # Repeat block clustering until converges ---------------------------------

    block.itr <- block.itr + 1
    if (block.itr > iter.max || ADD) {
      break
    }
  }

  # END
}
