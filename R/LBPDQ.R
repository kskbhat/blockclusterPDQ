#' Latent Block Probabilistic Distance Clustering
#'
#' This function performs Latent Block Probabilistic Distance Clustering on the input data matrix `X`.
#'
#' @param X Input numeric data as a matrix or any classed \strong{R} objects that can be coerced to a matrix using \link[base]{as.matrix}.
#' @param K Integer value specifying the number of row clusters.
#' @param L Integer value specifying the number of column clusters.
#' @param method Character string specifying the algorithm used for clustering. Options are "FDKM" (default), "BEM1", "BEM2".
#' @param blockdist Character string specifying the distance metric to be used for calculating block cluster distance.
#'                 Options are "euclidean" (default), "chisquare", "gaussianpd", "tpd", "ordinal", and "nominal".
#' @param pdtype Character string specifying the pd principle assumption. Options are "pdq" (default) and "pd".
#' @param assign Character string specifying assignment type. Options are "cluster" (default) and "classify".
#' @param threshold Numeric value specifying the threshold to stop iterations in all row, column, and block cluster levels.
#' @param iter.max Integer value specifying the maximum number of iterations in all row, column, and block cluster levels.
#' @param convergeusing Parameter or Objective used to test convergence. Options are "JDF" (default) and "center".
#' @param convergeby How convergence is evaluated. Options are "diff" (squared difference, default) and "aitken" (Aitken acceleration).
#' @param initialize Character string specifying the algorithm used to initialize row and column membership probability matrices.
#'                   Options are "pdq" (using \link[FPDclustering]{PDQ} from the \strong{FPDclustering} package), "lbm" (using \link[blockcluster]{blockcluster} package), and "input".
#' @param row_mem Initial row membership probability matrix when `initialize == "input"`.
#' @param col_mem Initial column membership probability matrix when `initialize == "input"`.
#'
#' @return A list containing:
#' \item{data}{Input data matrix.}
#' \item{K}{Number of row clusters.}
#' \item{L}{Number of column clusters.}
#' \item{row_mem}{Row membership probability matrix.}
#' \item{col_mem}{Column membership probability matrix.}
#' \item{row_mem_prob}{Row membership probability matrix.}
#' \item{col_mem_prob}{Column membership probability matrix.}
#' \item{row_dist}{Row distances.}
#' \item{col_dist}{Column distances.}
#' \item{rowclust_size}{Row cluster sizes.}
#' \item{colclust_size}{Column cluster sizes.}
#' \item{params}{Blockdist estimated parameters.}
#' \item{center.jdf_list}{List of JDFs and centers.}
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
#' row.size <- c(0.4, 0.6)
#' col.size <- c(0.3, 0.3, 0.4)
#' meanmat <- matrix(c(-0, 0, 10, -10, -10, 10), nrow = 2)
#' sigmamat <- matrix(c(20, 10, 10, 20, 10, 20), nrow = 2)
#' data <- rblocknorm(1000, 100, row.size, col.size, meanmat, sigmamat)
#' X <- data$data
#' result <- LBPDQ(X, K = 2, L = 3, blockdist = "euclidean", pdtype = "pdq", assign = "cluster")
#' print(result)
LBPDQ <- function(X,
                  K,
                  L,
                  method = c("FDKM", "BEM1", "BEM2"),
                  blockdist = c("euclidean", "chisquare", "guassianpd", "tpd", "ordinal", "nominal"), # Blcok distance
                  pdtype = c("pdq", "pd"),
                  assign = c("cluster", "classify"),
                  threshold = 0.01,
                  iter.max = 100,
                  convergeusing = c("JDF", "center"),
                  convergeby = c("diff", "aitken"),
                  initialize = c("pdq", "lbm", "input"),
                  row_mem = NULL,
                  col_mem = NULL) {
  # START
  require(FPDclustering)
  require(blockcluster)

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

  # Check if X is a matrix or dataframe
  X <- as.matrix(X)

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

  # Ensure that the correct method is selected
  method <- match.arg(method)

  # Ensure that the correct block distance is selected
  blockdist <- match.arg(blockdist)

  # Ensure that the correct pd type is selected
  pdtype <- match.arg(pdtype)

  # Ensure that the correct assignment type is selected
  assign <- match.arg(assign)

  # Ensure that the correct convergence method is selected
  convergeusing <- match.arg(convergeusing)

  # Ensure that the correct method for evaluating convergence is selected
  convergeby <- match.arg(convergeby)

  # Ensure that the correct initialization method is selected
  initialize <- match.arg(initialize)

  # Check if all values in X are positive integers when distance is chi, ordinal amd nominal
  if (blockdist %in% c("chisquare", "ordinal", "nominal") && (any(X < 0) || any(X - round(X) != 0))) {
    stop("All values in 'X' must be positive integers when distance is 'chisquare', 'ordinal', 'nominal'.")
  }

  # Ensure threshold is numeric
  if (!is.numeric(threshold)) {
    stop("Invalid threshold value. Please provide a numeric value.")
  }

  # Ensure iter.max is a positive integer
  if (iter.max <= 0 || iter.max != as.integer(iter.max)) {
    stop("Invalid iter.max value. Please provide a positive integer value.")
  }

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

  name.blockdist <- paste(noquote(blockdist))
  name.K <- paste(deparse(K))
  name.L <- paste(deparse(L))
  name.assign <- paste(noquote(assign))
  cat("-------------------------------------------------------------------------------------")
  cat("\nLBPDQ:", name.assign, name.blockdist, "distance with", name.K, "row clusters and", name.L, "column clusters\n")
  cat("-------------------------------------------------------------------------------------\n")


  # Initialisation of parameters based on initialize method -----------------
  # Example usage of the initialize_parameters function
  initialize_method <- paste0("initialize_", initialize)
  initialize_result <- do.call(initialize_method, list(X, K, L, blockdist, row_mem, col_mem))

  # Extract the initialized parameters
  p_ik <- initialize_result$p_ik
  p_jl <- initialize_result$p_jl

  # pending: is matrix needed *_label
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


  # Calculate Initail JDF ---------------------------------------------------

  JDF_i <- update_JDF_i(K, n, p_ik_hat, d_ik, q_k)

  JDF_j <- update_JDF_j(L, d, p_jl_hat, d_jl, q_l)

  JDF_ij <- update_JDF_ij_simple(JDF_i, JDF_j)

  # Update theta_kl_b -------------------------------------------------------

  blockdist.params <- paste0(blockdist, ".params")

  params <- do.call(blockdist.params, list(X, K, L, n, d, p_ik_hat, p_jl_hat, d_ik, d_jl, q_k, q_l, assign, itr.step = "block"))


  # Algorithm Method --------------------------------------------------------
  method.algo <- paste0("method.", method)
  out <- do.call(method.algo, list(X, K, L, n, d, p_ik_hat, d_ik, q_k, p_jl_hat, d_jl, q_l, JDF_ij, blockdist, params, threshold, iter.max, convergeby, convergeusing, assign, pdtype))

  structure(out, class = "LBPDQ")
}

#' @rdname LBPDQ
#' @export
#' @method plot LBPDQ
#'
#' @param x An object of class 'LBPDQ'.
#' @param type A character string specifying the type of plot. Options are `"blockcluster"` (default) and `"distribution"`.
#' @param asp Logical value indicating whether to maintain the aspect ratio of the plot. Default is `FALSE`.
#' @param ... Additional arguments passed to the `plot` function.
#'
#' @details
#' The `plot.LBPDQ` function offers two types of visualizations:
#' \describe{
#'   \item{`"blockcluster"`}{This plot displays the original data matrix alongside the block-clustered data. It includes a color scale for reference.}
#'   \item{`"distribution"`}{This plot shows histograms of data values within each block and a final mixture density histogram.}
#' }
#'
#' @return
#' The function does not return a value but generates one or more plots as a side effect.
#'
#' @examples
#' # 'result' is an object of class 'LBPDQ'
#' plot(result, type = "blockcluster")
#' plot(result, type = "distribution")
# plot.LBPDQ <- function(x, type = c("blockcluster", "distribution"), asp = FALSE, ...) {
#   if (!inherits(x, "LBPDQ")) {
#     stop("The object is not of class 'LBPDQ'")
#   }
#
#   # Valid method
#   type <- match.arg(type)
#
#   data <- x$data
#   rowclust_size <- x$rowclust_size
#   colclust_size <- x$colclust_size
#
#
#   blockclusterplot <- type == "blockcluster"
#   min_val <- min(data)
#   max_val <- max(data)
#
#   if (blockclusterplot) {
#     layout(matrix(data = c(1, 2, 3), nrow = 1, ncol = 3), widths = c(6, 6, 1))
#     Color <- gray((0:256) / 256)
#     ColorLevels <- seq(min_val, max_val, length = length(Color))
#
#     # Original Data
#     par(mar = c(1, 1, 1, 1))
#     if (asp == FALSE) {
#       image(t(data), col = Color, axes = FALSE, xaxt='n', yaxt='n')
#     } else {
#       image(t(data), col = Color, axes = FALSE, xaxt='n', yaxt='n', asp = nrow(data) / ncol(data))
#     }
#     title("Original Data")
#
#     # Blockclustered Data
#     par(mar = c(1, 1, 1, 1))
#     if (asp == FALSE) {
#       image(t(data)[order(x$col_mem), order(x$row_mem)], col = Color, axes = FALSE, xaxt='n', yaxt='n')
#     } else {
#       image(t(data)[order(x$col_mem), order(x$row_mem)], col = Color, axes = FALSE, xaxt='n', yaxt='n', asp = nrow(data) / ncol(data))
#     }
#
#     abline(h=cumsum(table(x$row_mem)/nrow(x$data))[-length(unique(x$row_mem))])
#     abline(v=cumsum(table(x$col_mem)/ncol(x$data))[-length(unique(x$row_mem))])
#     title("Blockclustered Data")
#
#     # Scale
#     par(mar = c(1, 2, 1.5, 1))
#     image(1, ColorLevels, matrix(data = ColorLevels, ncol = length(ColorLevels), nrow = 1), col = Color, xaxt = "n")
#     title("Scale")
#   } else {
#     # Distribution plot
#     par(mfrow = c(x$K + 1, x$L + 1))
#     cumSample <- 0
#
#     for (i in 1:x$K) {
#       cumVar <- 0
#       for (j in 1:x$L) {
#         block_data <- data[(cumSample + 1):(cumSample + rowclust_size[i]), (cumVar + 1):(cumVar + colclust_size[j])]
#         hist(block_data, xlab = paste("Data values of block (", i, ",", j, ")"), col = "lightblue", ylab = "Frequency", main = paste("Block (", i, ",", j, ")"), prob = TRUE)
#         cumVar <- cumVar + colclust_size[j]
#       }
#       cumSample <- cumSample + rowclust_size[i]
#     }
#
#     # Mixture of rows and columns
#     hist(data, xlab = "Data values", ylab = "Frequency", col = "lightblue", main = "Final mixture density", prob = TRUE)
#     title(main = "Histograms and densities of each block", outer = TRUE, line = -1)
#   }
# }
plot.LBPDQ <- function(x, type = c("blockcluster", "distribution"), asp = FALSE, ...) {
  if (!inherits(x, "LBPDQ")) {
    stop("The object is not of class 'LBPDQ'")
  }

  # Valid method
  type <- match.arg(type)

  data <- x$data
  rowclust_size <- x$rowclust_size
  colclust_size <- x$colclust_size
  row_mem <- x$row_mem
  col_mem <- x$col_mem

  if (type == "blockcluster") {
    # Blockcluster plot code (already working)
    layout(matrix(data = c(1, 2, 3), nrow = 1, ncol = 3), widths = c(6, 6, 1))
    Color <- gray((0:256) / 256)
    ColorLevels <- seq(min(data), max(data), length = length(Color))

    par(mar = c(1, 1, 1, 1))
    if (!asp) {
      image(t(data), col = Color, axes = FALSE, xaxt = 'n', yaxt = 'n')
    } else {
      image(t(data), col = Color, axes = FALSE, xaxt = 'n', yaxt = 'n', asp = nrow(data) / ncol(data))
    }
    title("Original Data")

    par(mar = c(1, 1, 1, 1))
    ordered_data <- data[order(row_mem), order(col_mem)]
    if (!asp) {
      image(t(ordered_data), col = Color, axes = FALSE, xaxt = 'n', yaxt = 'n')
    } else {
      image(t(ordered_data), col = Color, axes = FALSE, xaxt = 'n', yaxt = 'n', asp = nrow(data) / ncol(data))
    }
    abline(h=cumsum(table(x$row_mem)/nrow(x$data))[-length(unique(x$row_mem))], col = "blue")
    abline(v=cumsum(table(x$col_mem)/ncol(x$data))[-length(unique(x$row_mem))], col = "blue")
    title("Blockclustered Data")

    par(mar = c(1, 2, 1.5, 1))
    image(1, ColorLevels, matrix(data = ColorLevels, ncol = length(ColorLevels), nrow = 1), col = Color, xaxt = "n")
    title("Scale")

  } else if (type == "distribution") {
    # Distribution plot
    num_plots <- x$K * x$L
    layout(matrix(seq_len(num_plots), nrow = x$K, ncol = x$L))
    par(mar = c(4, 4, 2, 1))

    for (i in 1:x$K) {
      for (j in 1:x$L) {
        # Extract the block of data corresponding to the current row and column cluster
        rows_in_cluster <- which(row_mem == i)
        cols_in_cluster <- which(col_mem == j)
        if (length(rows_in_cluster) > 0 && length(cols_in_cluster) > 0) {
          block_data <- data[rows_in_cluster, cols_in_cluster]

          # Flatten the block data for histogram plotting
          block_data_flat <- as.vector(block_data)

          hist(block_data_flat, xlab = paste("Block (", i, ",", j, ")"), col = "lightblue", ylab = "Frequency", main = paste("Block (", i, ",", j, ")"), prob = TRUE)
        } else {
          plot.new()  # Placeholder for empty blocks
          title(main = paste("Block (", i, ",", j, ") - Empty"))
        }
      }
    }
    }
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
