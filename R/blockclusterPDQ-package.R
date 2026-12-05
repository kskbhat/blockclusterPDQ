#' blockclusterPDQ: Block Probabilistic Distance Clustering
#'
#' Simultaneous row and column clustering by block probabilistic distance
#' (PD) and PDQ clustering, and a Gibbs-posterior Bayesian extension.
#'
#' Main functions:
#' \itemize{
#'   \item [BPDQ()] fits BPD/BPDQ (`method = "PDBQ"` or `"PDBQJ"`) and
#'     Bayesian BPDQ (`method = "BBPDQ"`).
#'   \item [bpdq_strategy()] sets initialization, multi-start (xem/XEM) and
#'     stopping rules.
#'   \item [bayes_control()] sets priors, learning rate and sampler for BBPDQ.
#'   \item [cari()] computes the co-clustering adjusted Rand index.
#'   \item [rblocknorm()], [rblockpois()] simulate Gaussian and Poisson block
#'     data.
#' }
#'
#' @section Block collapse:
#' With fuzzy memberships following the PD principle exactly (`gamma = 1`,
#' `assign = "cluster"`), the extremal function is minimized by a partition in
#' which all block centers coincide once the algorithm runs to convergence on
#' matrices with many columns (the high-dimensional fuzzy c-means effect of
#' Winkler, Klawonn and Kruse, 2011). The default therefore uses hard
#' memberships inside the iterations (`assign = "classify"`, a CEM-type
#' version) and returns PD membership probabilities at the solution.
#' `assign = "cluster"` reproduces the original fuzzy algorithm; with it,
#' `gamma > 1` sharpens memberships and reduces the collapse.
#'
#' @references
#' Winkler, R., Klawonn, F. and Kruse, R. (2011). Fuzzy c-means in high
#' dimensional spaces. \emph{International Journal of Fuzzy System
#' Applications}, 1(1), 1--16.
#' @keywords internal
"_PACKAGE"
