#' Block PDQ clustering
#'
#' Performs Block Probabilistic Distance (BPD) clustering and Block
#' Probabilistic Distance clustering adjusted for block cluster size (BPDQ) of
#' Bhat Kapu and Kiruthika (2025). The rows and the columns of a data matrix
#' are clustered simultaneously.
#'
#' @section BPDQ clustering:
#' Let \eqn{X = [x_{ij}]} be an \eqn{n \times d} data matrix whose rows are
#' grouped into \eqn{K} row clusters and whose columns are grouped into
#' \eqn{L} column clusters. The PDQ block clustering principle states that,
#' for a given entry \eqn{x_{ij}},
#' \deqn{\frac{p_{kl}(x_{ij})\, d_{kl}(x_{ij})}{q_{kl}} = D(x_{ij})}
#' is the same constant for every block cluster \eqn{(k, l)}. Here
#' \eqn{p_{kl}(x_{ij})} is the membership probability, \eqn{d_{kl}(x_{ij})} is
#' the block distance, \eqn{q_{kl} = q_{k\cdot} q_{\cdot l}} is the block
#' cluster size and \eqn{D(x_{ij})} is the joint distance function (JDF). The
#' row and column clusters are independent, so that \eqn{p_{kl}(x_{ij}) \approx
#' p_{k\cdot}(x_{i\cdot})\, p_{\cdot l}(x_{\cdot j})}, and the extremal function
#' \deqn{F = \sum_{i,j,k,l} \frac{p_{k\cdot}(x_{i\cdot})^2\,
#'   p_{\cdot l}(x_{\cdot j})^2\, d_{kl}(x_{ij})}{q_{k\cdot}\, q_{\cdot l}}}
#' is minimized by alternating between the rows and the columns.
#'
#' Given the column memberships, the marginal row distances, the row cluster
#' sizes and the row membership probabilities are
#' \deqn{d_{k\cdot}(x_{i\cdot}) = \sum_{j,l}
#'   \frac{p_{\cdot l}(x_{\cdot j})^2}{q_{\cdot l}}\, d_{kl}(x_{ij}),}
#' \deqn{q_{k\cdot} = n\, \frac{\{\sum_i p_{k\cdot}(x_{i\cdot})^2\,
#'   d_{k\cdot}(x_{i\cdot})\}^{1/2}}{\sum_a \{\sum_i p_{a\cdot}(x_{i\cdot})^2\,
#'   d_{a\cdot}(x_{i\cdot})\}^{1/2}}, \qquad
#'   p_{k\cdot}(x_{i\cdot}) = \frac{q_{k\cdot} / d_{k\cdot}(x_{i\cdot})}{\sum_a
#'   q_{a\cdot} / d_{a\cdot}(x_{i\cdot})}.}
#' The columns are updated in the same way, and then the block parameters.
#' The steps are repeated until the extremal function changes by less than
#' `tol`. With `size_adjust = FALSE` all the cluster sizes are equal to one,
#' which gives BPD clustering.
#'
#' @section Block distances:
#' \describe{
#'   \item{`"gaussian"`, `"t"`, `"binomial"`}{The probabilistic distance
#'     \deqn{d_{kl}(x_{ij}) = \ln \frac{M(x_{ij})}{f(x_{ij}; \theta_{kl})},}
#'     where \eqn{f(\cdot; \theta_{kl})} is the density of block \eqn{(k, l)}
#'     and \eqn{M(x_{ij})} is the maximum of \eqn{f(x_{ij}; \theta_{kl})} over
#'     all the blocks. The density is Gaussian with mean \eqn{\mu_{kl}} and
#'     variance \eqn{\sigma^2_{kl}}, location-scale \eqn{t} with \eqn{v_{kl}}
#'     degrees of freedom, or binomial. A block with a large variance has a
#'     small density everywhere and therefore a large distance.}
#'   \item{`"sqeuclidean"`}{The squared Euclidean distance
#'     \eqn{(x_{ij} - \mu_{kl})^2}.}
#'   \item{`"sqmahalanobis"`}{The squared Mahalanobis distance
#'     \eqn{(x_{ij} - \mu_{kl})^2 / \sigma^2_{kl}}. It is, up to a factor of
#'     two, the Gaussian probabilistic distance with \eqn{M} taken as the
#'     maximum of the density of block \eqn{(k, l)} alone.}
#' }
#' The parameters \eqn{\mu_{kl}} and \eqn{\sigma^2_{kl}} are the mean and the
#' variance of the data with weights \eqn{p_{k\cdot}(x_{i\cdot})^2\,
#' p_{\cdot l}(x_{\cdot j})^2}. For the \eqn{t} distance these weights are
#' multiplied by \eqn{(v_{kl} + 1)/(v_{kl} + \delta_{kl})}, with
#' \eqn{\delta_{kl} = (x_{ij} - \mu_{kl})^2 / \sigma^2_{kl}}, and
#' \eqn{v_{kl}} solves a digamma equation.
#'
#' The Gaussian distance is recommended for general use and the \eqn{t}
#' distance for data with outliers. The binomial distance is meant for ordered
#' categories \eqn{1, \ldots, m}, with \eqn{x_{ij} - 1} binomial with
#' \eqn{m - 1} trials.
#'
#' @section Block Cluster Collapse:
#' When the blocks overlap, the algorithm with fuzzy memberships can converge
#' to fewer clusters than requested, or to clusters with the same block
#' centers. This is called Block Cluster Collapse. It affects the squared
#' Euclidean and squared Mahalanobis distances more than the probabilistic
#' distances. The package has two corrections:
#' \itemize{
#'   \item `membership = "hard"` (default). Every row and column is assigned to
#'     its most probable cluster inside the iterations, and the membership
#'     probabilities are calculated at the solution. The algorithm is run first
#'     with equal sizes and then with the size update. If the size update
#'     empties a cluster, the equal-size solution is kept and the result has
#'     `size_adjust = FALSE`.
#'   \item `rule = "exp"`, the exponential rule given below, with hard or fuzzy
#'     memberships. It is suitable when the block variances are very large.
#' }
#' `membership = "fuzzy"` with `rule = "pd"` is the algorithm as given in Bhat
#' Kapu and Kiruthika (2025). It starts from the partition obtained with hard
#' memberships, and it should be used when the blocks are well separated. A
#' small `tol` then allows more iterations towards the collapsed solution, and
#' for this reason its default is not very small.
#'
#' A start that collapses is discarded and drawn again. A warning is given
#' when every start collapses.
#'
#' @section Membership rules:
#' \describe{
#'   \item{`rule = "pd"`}{\eqn{p_{k\cdot} \propto q_{k\cdot} /
#'     d_{k\cdot}^{\gamma}}. With \eqn{\gamma = 1} this is the BPDQ principle
#'     given above. In the size update \eqn{d_{k\cdot}} is replaced by
#'     \eqn{d_{k\cdot}^{\gamma}}.}
#'   \item{`rule = "exp"`}{Exponential BPDQ clustering, \eqn{p_{k\cdot} \propto
#'     q_{k\cdot} \exp(-\gamma\, d_{k\cdot})}, where the cluster size
#'     \eqn{q_{k\cdot}} is the mean membership probability of the cluster and
#'     the marginal distance is \eqn{\sum_{j,l} p_{\cdot l}(x_{\cdot j})\,
#'     d_{kl}(x_{ij})}. The function minimized is \eqn{\gamma \sum p_{k\cdot}
#'     p_{\cdot l} d_{kl} + \sum p_{k\cdot} \ln(p_{k\cdot} / q_{k\cdot}) +
#'     \sum p_{\cdot l} \ln(p_{\cdot l} / q_{\cdot l})}. The block parameters
#'     have the weights \eqn{p_{k\cdot} p_{\cdot l}}, and \eqn{M(x_{ij})}
#'     cancels from the memberships.}
#' }
#'
#' @section Known clusters:
#' The known clusters of some rows or columns can be given in `row_labels` and
#' `col_labels`. For a row with known cluster \eqn{r} the membership
#' probability is \eqn{t\, 1(k = r) + (1 - t)\, p_{k\cdot}(x_{i\cdot})}, where
#' \eqn{t} is `trust`. With `trust = 1` the known clusters are fixed, and with
#' `trust < 1` the data can change them. The known clusters are also used to
#' form the starting partitions.
#'
#' @param X A numeric data matrix, or an object that can be converted to one.
#'   For `"binomial"`, the category codes \eqn{1, \ldots, m} or factors with
#'   common levels.
#' @param K,L Numbers of row clusters and column clusters (at least 2).
#' @param blockdist Block distance: `"gaussian"` (default), `"t"`,
#'   `"sqeuclidean"`, `"sqmahalanobis"` or `"binomial"`. See *Block distances*.
#' @param size_adjust Logical. If `TRUE` (default) the cluster sizes are
#'   estimated (BPDQ). If `FALSE` they are kept equal (BPD).
#' @param membership `"hard"` (default) assigns every row and column to its most
#'   probable cluster inside the iterations, which avoids Block Cluster
#'   Collapse. `"fuzzy"` uses the membership probabilities. See *Block Cluster
#'   Collapse*.
#' @param rule Membership rule, `"pd"` (default) or `"exp"`. See *Membership
#'   rules*.
#' @param gamma A positive number, the exponent (`"pd"`) or the rate (`"exp"`)
#'   of the membership rule. Default is 1.
#' @param init Method for the starting partitions, applied to the rows and to
#'   the columns separately: `"pdq"` (default, one-way PDQ clustering),
#'   `"kmeanspp"` (k-means++ seeding) or `"kmeans"`. With fuzzy memberships the
#'   partition is first improved by the algorithm with hard memberships.
#' @param nstart Number of starts. The start with the largest classification
#'   log-likelihood (smallest extremal function for `rule = "exp"`) is
#'   returned.
#' @param maxit Maximum number of iterations.
#' @param tol The iterations stop when the extremal function changes by less
#'   than `tol`. With hard memberships the partition should also remain the
#'   same. By default 0.5 for `rule = "pd"` with fuzzy memberships, and 0.001
#'   otherwise.
#' @param std Logical. If `TRUE` (default) the data are centered and scaled by
#'   the overall mean and standard deviation of the matrix. The block
#'   parameters are returned on the original scale. Not used for `"binomial"`.
#' @param row_mem,col_mem Optional starting partitions of the rows and the
#'   columns, as label vectors or membership matrices. Both should be given
#'   together, and the algorithm is then run once from them.
#' @param row_labels,col_labels Optional known clusters of the rows and the
#'   columns: whole numbers or a factor, with `NA` for unknown. See *Known
#'   clusters*.
#' @param trust A number between 0 and 1, the reliability of the known
#'   clusters. Default is 1.
#' @param verbose Logical. If `TRUE` the progress of each start is reported.
#'
#' @return An object of class `"BPDQ"`, which is a list with the following
#' components:
#' \item{data}{The data matrix.}
#' \item{K, L}{Numbers of row and column clusters.}
#' \item{blockdist, size_adjust, membership, rule, gamma}{The settings used.}
#' \item{row_mem, col_mem}{Row and column clusters.}
#' \item{row_prob, col_prob}{Membership probabilities of the rows
#'   (\eqn{n \times K}) and of the columns (\eqn{d \times L}).}
#' \item{row_dist, col_dist}{Marginal distances of the rows
#'   (\eqn{n \times K}) and of the columns (\eqn{d \times L}).}
#' \item{row_size, col_size}{Row and column cluster sizes. They are
#'   proportions for `rule = "exp"`.}
#' \item{params}{Block parameters as \eqn{K \times L} matrices: `mu`, and where
#'   applicable `sigma2`, `df` and `prob`. For `"binomial"`, `levels` has the
#'   categories.}
#' \item{objective, objective_trace}{Extremal function at the solution and at
#'   every iteration.}
#' \item{jdf}{Total JDF, \eqn{\sum_{i,j} D(x_{ij})}, where \eqn{D(x_{ij})} is
#'   averaged over the blocks. `NA` for `rule = "exp"`.}
#' \item{iterations, converged}{Number of iterations and whether the algorithm
#'   converged.}
#' \item{collapsed}{`TRUE` in the case of Block Cluster Collapse.}
#' \item{scores}{Score of every start that did not collapse.}
#' \item{row_labels, col_labels, trust}{The known clusters and their
#'   reliability.}
#' \item{scaling}{Center and scale used by `std`.}
#' \item{call}{The call.}
#'
#' @references
#' Bhat Kapu, S. and Kiruthika, C. (2025). Block Probabilistic Distance
#' Clustering: A Unified Framework and Evaluation. Research Square, preprint.
#' \doi{10.21203/rs.3.rs-6973596/v1}
#'
#' @seealso [summary.BPDQ()] and [plot.BPDQ()] for the results, [BBPDQ()] for
#'   Bayesian BPDQ clustering, [cari()] to compare two block clusterings.
#' @export
#' @examples
#' set.seed(1)
#' sim <- rblocknorm(60, 40, c(0.4, 0.6), c(0.3, 0.3, 0.4),
#'   meanmat = matrix(c(0, 3, -3, 0, 3, -3), nrow = 2)
#' )
#'
#' # Gaussian BPDQ clustering
#' fit <- BPDQ(sim$data, K = 2, L = 3)
#' fit
#' cari(sim$rowclass, sim$colclass, fit$row_mem, fit$col_mem)
#'
#' # Squared Euclidean BPD clustering
#' BPDQ(sim$data, K = 2, L = 3, blockdist = "sqeuclidean", size_adjust = FALSE)
#'
#' # Exponential BPDQ clustering
#' BPDQ(sim$data, K = 2, L = 3, rule = "exp")
#'
#' # Fuzzy memberships
#' BPDQ(sim$data, K = 2, L = 3, membership = "fuzzy")
BPDQ <- function(X, K, L,
                 blockdist = c("gaussian", "t", "sqeuclidean", "sqmahalanobis",
                               "binomial"),
                 size_adjust = TRUE, membership = c("hard", "fuzzy"),
                 rule = c("pd", "exp"), gamma = 1,
                 init = c("pdq", "kmeanspp", "kmeans"),
                 nstart = 10, maxit = 200, tol = NULL, std = TRUE,
                 row_mem = NULL, col_mem = NULL,
                 row_labels = NULL, col_labels = NULL, trust = 1,
                 verbose = FALSE) {
  set <- list(
    K = K, L = L, blockdist = match.arg(blockdist),
    size_adjust = isTRUE(size_adjust), membership = match.arg(membership),
    rule = match.arg(rule), gamma = gamma, init = match.arg(init),
    nstart = nstart, maxit = maxit, tol = tol, trust = trust,
    verbose = isTRUE(verbose)
  )
  prep <- .prepare(X, set, std, row_mem, col_mem, row_labels, col_labels)
  fit <- .fit(prep$X, prep$set, prep$z0, prep$w0)
  out <- .result(fit, prep)
  out$call <- match.call()
  out
}

# Assemble the "BPDQ" object. The memberships are those of the last iteration;
# with hard memberships the probabilities are computed at the solution.
.result <- function(fit, prep) {
  set <- prep$set
  rule <- set$rule
  if (fit$collapsed) {
    warning("Block Cluster Collapse: fewer distinct clusters than requested. ",
            if (set$membership == "fuzzy" && rule == "pd") {
              "Use membership = \"hard\" or rule = \"exp\"."
            } else {
              "Try more starts or smaller K and L."
            }, call. = FALSE)
  }
  dr <- .row_dist(fit$D, .dist_weight(fit$R, fit$qc, rule), set$K)
  dc <- .col_dist(fit$D, .dist_weight(fit$P, fit$qr, rule), set$L)
  P <- fit$P
  R <- fit$R
  if (set$membership == "hard") {
    P <- .use_labels(.update_prob(dr, fit$qr, rule, set$gamma), set$rl, set$trust)
    R <- .use_labels(.update_prob(dc, fit$qc, rule, set$gamma), set$cl, set$trust)
  }
  jdf <- if (rule == "exp") {
    NA_real_
  } else {
    d <- .row_dist(fit$D, sweep(R, 2, fit$qc, "/"), set$K)
    sum(sweep(P, 2, fit$qr, "/") * d) / (set$K * set$L)
  }
  known <- !is.null(set$rl) || !is.null(set$cl)
  dimnames(P) <- list(rownames(prep$original), NULL)
  dimnames(R) <- list(colnames(prep$original), NULL)
  structure(list(
    data = prep$original, K = set$K, L = set$L,
    blockdist = set$blockdist, size_adjust = fit$size_adjust,
    membership = set$membership, rule = rule, gamma = set$gamma,
    row_mem = fit$z, col_mem = fit$w, row_prob = P, col_prob = R,
    row_dist = dr, col_dist = dc, row_size = fit$qr, col_size = fit$qc,
    params = .to_data_scale(fit$theta, prep$scaling),
    objective = fit$objective, objective_trace = fit$objective_trace,
    jdf = jdf, iterations = fit$iterations, converged = fit$converged,
    collapsed = fit$collapsed, scores = fit$scores,
    row_labels = set$rl, col_labels = set$cl, trust = if (known) set$trust,
    scaling = prep$scaling
  ), class = "BPDQ")
}

.to_data_scale <- function(theta, scaling) {
  out <- list(mu = theta$mu * scaling[["scale"]] + scaling[["center"]])
  if (!is.null(theta$sigma2)) out$sigma2 <- theta$sigma2 * scaling[["scale"]]^2
  out$df <- theta$df
  out$prob <- theta$prob
  out$levels <- theta$levels
  out
}
