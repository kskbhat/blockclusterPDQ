#' Block Probabilistic Distance Clustering
#'
#' Simultaneous clustering of the rows and columns of a data matrix by Block
#' Probabilistic Distance (BPD) and Block PDQ clustering (Kapu and Kiruthika,
#' 2025), and its Gibbs-posterior Bayesian extension (BBPDQ).
#'
#' The algorithm alternates between the row step (marginal row distances, row
#' sizes and row memberships; paper eq. 11a, 12b, 12a), the column step
#' (eq. 11b, 12d, 12c) and the block parameter step. It is run inside the
#' multi-start `xem`/`XEM` strategy of [bpdq_strategy()].
#'
#' @param X Numeric data matrix, or an object coercible with [as.matrix()].
#' @param K Number of row clusters (at least 2).
#' @param L Number of column clusters (at least 2).
#' @param method `"PDBQ"` (default; stops on the extremal function),
#'   `"PDBQJ"` (stops on the joint distance function) or `"BBPDQ"` (Bayesian
#'   block PDQ with Gaussian probabilistic distance; see [bayes_control()]).
#' @param blockdist Block distance: `"sqeuclidean"` (default),
#'   `"euclidean"`, `"sqmahalanobis"`, `"mahalanobis"`, `"gaussianpd"`
#'   (Gaussian probabilistic distance), `"tpd"` (Student-t probabilistic
#'   distance, with block-specific degrees of freedom) or `"chisquare"`
#'   (non-negative count data). `method = "BBPDQ"` always uses `"gaussianpd"`.
#' @param pdtype `"pdq"` (default, cluster sizes estimated) or `"pd"` (all
#'   sizes equal to 1).
#' @param assign `"classify"` (default: hard memberships inside the
#'   iterations, a classification/CEM-type version of the algorithm) or
#'   `"cluster"` (fuzzy memberships throughout, as in the paper). With fuzzy
#'   memberships the extremal function tends to be minimized by a collapsed
#'   partition on wide matrices (see [blockclusterPDQ-package]); use `gamma > 1`
#'   with `"cluster"`. In both cases the returned `row_mem_prob` and
#'   `col_mem_prob` are PD membership probabilities.
#' @param strategy Initialization, multi-start and stopping settings; see
#'   [bpdq_strategy()].
#' @param bayes Settings for `method = "BBPDQ"`; see [bayes_control()].
#' @param std Logical. If `TRUE` (default) continuous data are standardized by
#'   the overall mean and standard deviation of the matrix. A single global
#'   transformation keeps the block structure intact; column-wise
#'   standardization would remove the column-cluster mean differences.
#' @param row_mem,col_mem Starting row (n x K) and column (d x L) membership
#'   matrices, used when the initialization is `"input"`. Supplying them
#'   without changing the strategy switches the initialization to `"input"`.
#' @param threshold,iter.max,convergeby,initialize Deprecated shortcuts for
#'   `strategy$eps_XEM`, `strategy$nbiter_XEM`, `strategy$stopcriteria`
#'   (`"diff"` = `"objective"`, `"aitken"` = `"aitken"`) and `strategy$init`.
#' @param gamma Membership sharpening exponent: memberships are
#'   proportional to \eqn{(q/d)^\gamma}. `gamma = 1` (default) is the PD
#'   principle of the paper; values above 1 make memberships crisper (an
#'   anti-collapse device for `assign = "cluster"`, comparable to lowering the
#'   fuzzifier of fuzzy c-means).
#' @param verbose Print progress.
#'
#' @return An object of class `"BPDQ"`, a list with
#' \item{data}{The (standardized) data matrix used.}
#' \item{K, L}{Numbers of row and column clusters.}
#' \item{row_mem, col_mem}{Hard row and column labels.}
#' \item{row_mem_prob, col_mem_prob}{Row and column membership probabilities
#'   (posterior means for BBPDQ).}
#' \item{row_dist, col_dist}{Marginal row and column distances.}
#' \item{rowclust_size, colclust_size}{Row and column cluster sizes.}
#' \item{params}{Block parameters on the scale of `data` (`mu`, and `sigma2`
#'   / `v` where relevant).}
#' \item{params_original}{Block parameters on the original data scale.}
#' \item{objective, jdf}{Final extremal function and summed JDF.}
#' \item{objective_trace}{Extremal function at each iteration of the
#'   selected run.}
#' \item{iterations, converged}{Iterations used and convergence flag.}
#' \item{score}{Selection score of the chosen run.}
#' \item{history}{Objective and score of every short (xem) and long (XEM) run.}
#' \item{bayes}{For BBPDQ: draws (standardized scale), posterior summary
#'   with ESS and R-hat (`posterior`, standardized; `posterior_original`,
#'   data scale), membership credible intervals, learning rates and the
#'   acceptance rate.}
#' \item{scaling}{Center and scale used by `std`.}
#' \item{call, settings}{The call and the settings used.}
#'
#' @references
#' Kapu, S. B. and Kiruthika, C. (2025). Block probabilistic distance
#' clustering. Preprint.
#'
#' Iyigun, C. and Ben-Israel, A. (2008). Probabilistic distance clustering
#' adjusted for cluster size. \emph{Probability in the Engineering and
#' Informational Sciences}, 22(4), 603--621.
#'
#' Tortora, C., McNicholas, P. D. and Palumbo, F. (2020). A probabilistic
#' distance clustering algorithm using Gaussian and Student-t multivariate
#' density distributions. \emph{SN Computer Science}, 1, 65.
#'
#' Bhatia, P. S., Iovleff, S. and Govaert, G. (2017). blockcluster: An R
#' package for model-based co-clustering. \emph{Journal of Statistical
#' Software}, 76(9), 1--24.
#'
#' @export
#' @examples
#' set.seed(1)
#' sim <- rblocknorm(60, 40, c(0.4, 0.6), c(0.3, 0.3, 0.4),
#'                   meanmat = matrix(c(0, 3, -3, 0, 3, -3), nrow = 2),
#'                   sigmamat = matrix(1, 2, 3))
#' fit <- BPDQ(sim$data, K = 2, L = 3, blockdist = "gaussianpd",
#'             strategy = bpdq_strategy(nbtry = 1, nbxem = 3))
#' fit
#' cari(sim$rowclass, sim$colclass, fit$row_mem, fit$col_mem)
#' \donttest{
#' bfit <- BPDQ(sim$data, K = 2, L = 3, method = "BBPDQ",
#'              strategy = bpdq_strategy(nbtry = 1, nbxem = 3),
#'              bayes = bayes_control(n_iter = 600, burnin = 200))
#' summary(bfit)
#' }
BPDQ <- function(X, K, L,
                 method = c("PDBQ", "PDBQJ", "BBPDQ"),
                 blockdist = c("sqeuclidean", "euclidean", "sqmahalanobis",
                               "mahalanobis", "gaussianpd", "tpd", "chisquare"),
                 pdtype = c("pdq", "pd"),
                 assign = c("classify", "cluster"),
                 strategy = bpdq_strategy(),
                 bayes = bayes_control(),
                 std = TRUE,
                 row_mem = NULL, col_mem = NULL,
                 threshold = NULL, iter.max = NULL, convergeby = NULL,
                 initialize = NULL,
                 gamma = 1,
                 verbose = FALSE) {
  cl <- match.call()
  blockdist_given <- !missing(blockdist)
  X <- as.matrix(X)
  storage.mode(X) <- "double"
  if (anyNA(X)) stop("X contains missing values.")
  method <- match.arg(method)
  unimplemented <- blockdist_given && length(blockdist) == 1 &&
    blockdist %in% c("ordinal", "nominal")
  if (unimplemented) {
    stop("blockdist '", blockdist, "' is not implemented yet.")
  }
  blockdist <- match.arg(blockdist)
  pdtype <- match.arg(pdtype)
  assign <- match.arg(assign)
  if (!is.numeric(gamma) || length(gamma) != 1 || gamma <= 0) stop("gamma must be positive.")
  if (!inherits(strategy, "bpdq_strategy")) stop("strategy must come from bpdq_strategy().")
  if (!inherits(bayes, "bbpdq_control")) stop("bayes must come from bayes_control().")

  if (method == "BBPDQ" && blockdist != "gaussianpd") {
    if (blockdist_given)
      message(
        "method = 'BBPDQ' uses the Gaussian probabilistic distance; ",
        "blockdist set to 'gaussianpd'."
      )
    blockdist <- "gaussianpd"
  }

  n <- nrow(X)
  d <- ncol(X)
  if (length(K) != 1 || K < 2 || K >= n || K != round(K))
    stop("K must be an integer with 2 <= K < nrow(X).")
  if (length(L) != 1 || L < 2 || L >= d || L != round(L))
    stop("L must be an integer with 2 <= L < ncol(X).")
  if (blockdist == "chisquare" && (any(X < 0) || any(X != round(X))))
    stop("blockdist = 'chisquare' needs non-negative integer counts.")

  # Deprecated arguments -> strategy
  if (!is.null(initialize)) {
    strategy$init <- match.arg(initialize, c("lbm", "pdq", "input", "random",
                                             "emInit", "cemInit", "kmeans"))
  } else if (!is.null(row_mem) && !is.null(col_mem)) {
    strategy$init <- "input"
  }
  if (!is.null(threshold)) {
    if (!is.numeric(threshold) || threshold <= 0) stop("threshold must be positive.")
    strategy$eps_XEM <- threshold
  }
  if (!is.null(iter.max)) {
    if (iter.max < 1 || iter.max != round(iter.max)) stop("iter.max must be a positive integer.")
    strategy$nbiter_XEM <- iter.max
  }
  if (!is.null(convergeby)) {
    strategy$stopcriteria <- switch(match.arg(convergeby, c("diff", "aitken")),
                                    diff = NULL, aitken = "aitken")
  }
  if (strategy$init == "input") {
    bad_input <- is.null(row_mem) || is.null(col_mem) ||
      !all(dim(row_mem) == c(n, K)) || !all(dim(col_mem) == c(d, L))
    if (bad_input) {
      stop("With 'input' initialization, row_mem must be n x K and col_mem d x L.")
    }
    if (any(abs(rowSums(row_mem) - 1) > 1e-6) || any(abs(rowSums(col_mem) - 1) > 1e-6))
      stop("Each row of row_mem and col_mem must sum to 1.")
  }

  stopcriteria <- strategy$stopcriteria %||%
    switch(method, PDBQJ = "jdf",
           if (blockdist == "tpd") "parameter" else "objective")
  select <- strategy$select %||%
    if (blockdist %in% c("sqeuclidean", "euclidean", "chisquare")) "objective" else "loglik"

  scaling <- c(center = 0, scale = 1)
  if (std && blockdist != "chisquare") {
    s <- stats::sd(as.vector(X))
    if (s > 0) {
      scaling <- c(center = mean(X), scale = s)
      X <- (X - scaling[["center"]]) / scaling[["scale"]]
    }
  }

  ctrl <- list(blockdist = blockdist, pdtype = pdtype, assign = assign,
               stopcriteria = stopcriteria, select = select,
               min_size = if (pdtype == "pdq") strategy$min_size else 0,
               gamma = gamma)

  if (verbose) message(sprintf("BPDQ (%s, %s, %s): K = %d, L = %d", method, blockdist,
                               pdtype, K, L))
  fit <- .fit_strategy(X, K, L, ctrl, strategy, row_mem, col_mem, verbose)

  bayes_out <- NULL
  if (method == "BBPDQ") {
    bayes_out <- .fit_bayes(X, fit, ctrl, bayes, verbose)
    fit$pr <- bayes_out$pr
    fit$pc <- bayes_out$pc
    fit$theta <- list(mu = bayes_out$mu_hat, sigma2 = bayes_out$sigma2_hat)
    fit$D <- .dist_array(X, fit$theta, blockdist)
    fit$dr <- .row_dist(fit$D, fit$pc, fit$qc)
    fit$dc <- .col_dist(fit$D, fit$pr, fit$qr)
    fit$objective <- .objective(fit$D, fit$pr, fit$pc, fit$qr, fit$qc)
    fit$jdf <- .jdf(fit$D, fit$qr, fit$qc)
  }

  if (!is.null(bayes_out)) {
    po <- bayes_out$posterior
    is_mu <- grepl("^mu", po$parameter)
    for (cn in c("mean", "q2.5", "q97.5")) {
      po[[cn]] <- ifelse(
        is_mu,
        po[[cn]] * scaling[["scale"]] + scaling[["center"]],
        po[[cn]] * scaling[["scale"]]^2
      )
    }
    po$sd <- po$sd * ifelse(is_mu, scaling[["scale"]], scaling[["scale"]]^2)
    bayes_out$posterior_original <- po
  }

  row_lab <- max.col(fit$pr, "first")
  col_lab <- max.col(fit$pc, "first")
  # PD membership probabilities at the final parameters (eq. 12a, 12c);
  # their arg-max reproduces the classification step of the last iteration.
  if (assign == "classify" && method != "BBPDQ") {
    fit$pr <- .update_p(.row_dist(fit$D, fit$pc, fit$qc), fit$qr, gamma)
    fit$pc <- .update_p(.col_dist(fit$D, .onehot(row_lab, K), fit$qr), fit$qc, gamma)
  }

  th <- fit$theta
  th_orig <- th
  th_orig$mu <- th$mu * scaling[["scale"]] + scaling[["center"]]
  if (!is.null(th$sigma2)) th_orig$sigma2 <- th$sigma2 * scaling[["scale"]]^2

  if (length(unique(row_lab)) < K || length(unique(col_lab)) < L)
    warning("Some row or column clusters are empty (block cluster collapse). ",
            "Try a larger strategy$min_size, more starts, or another blockdist.")

  out <- list(
    data = X, K = K, L = L,
    row_mem = row_lab, col_mem = col_lab,
    row_mem_prob = fit$pr, col_mem_prob = fit$pc,
    row_dist = fit$dr, col_dist = fit$dc,
    rowclust_size = fit$qr, colclust_size = fit$qc,
    params = .named_params(th), params_original = .named_params(th_orig),
    objective = fit$objective, jdf = fit$jdf,
    objective_trace = fit$objective_trace,
    iterations = fit$iterations, converged = fit$converged,
    score = fit$score, history = fit$history,
    bayes = bayes_out, scaling = scaling,
    call = cl,
    settings = list(method = method, blockdist = blockdist, pdtype = pdtype,
                    assign = assign, gamma = gamma, stopcriteria = stopcriteria, select = select,
                    strategy = strategy)
  )
  # backwards-compatible names
  out$params$mu_kl <- out$params$mu
  structure(out, class = "BPDQ")
}

`%||%` <- function(a, b) if (is.null(a)) b else a

.named_params <- function(th) {
  out <- list(mu = th$mu)
  if (!is.null(th$sigma2)) out$sigma2 <- th$sigma2
  if (!is.null(th$v)) out$v <- th$v
  out
}
