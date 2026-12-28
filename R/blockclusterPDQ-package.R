#' blockclusterPDQ: Block Probabilistic Distance Clustering
#'
#' Block clustering partitions the rows and the columns of a data matrix
#' simultaneously into homogeneous blocks. This package implements the Block
#' Probabilistic Distance (BPD) and Block PDQ (BPDQ) clustering of Bhat Kapu
#' and Kiruthika (2025), its Bayesian version, and its exponential version.
#'
#' \itemize{
#'   \item [BPDQ()] performs BPD and BPDQ clustering with five block distances.
#'   \item [BBPDQ()] performs Bayesian BPDQ clustering for Gaussian blocks.
#'   \item [cari()] compares two block clusterings.
#'   \item [rblocknorm()] and [rblockbinom()] simulate Gaussian and binomial
#'     block data.
#' }
#'
#' @references
#' Bhat Kapu, S. and Kiruthika, C. (2025). Block Probabilistic Distance
#' Clustering: A Unified Framework and Evaluation. Research Square, preprint.
#' \doi{10.21203/rs.3.rs-6973596/v1}
#'
#' @keywords internal
"_PACKAGE"
