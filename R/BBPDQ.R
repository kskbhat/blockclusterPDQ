#' Bayesian Block PDQ clustering
#'
#' Performs Bayesian BPDQ clustering for Gaussian blocks. The rows and the
#' columns are clustered by [BPDQ()] with the Gaussian distance and hard
#' memberships, so that Block Cluster Collapse is avoided. The block means and variances are then drawn from their Gibbs
#' posterior distribution, which gives credible intervals for the block
#' parameters and assignment probabilities for the rows and the columns.
#'
#' @section Gibbs posterior:
#' For given \eqn{M(x_{ij})}, the part of the extremal function of [BPDQ()]
#' that depends on the parameters of block \eqn{(k, l)} is
#' \deqn{\ell_{kl}(\mu_{kl}, \sigma^2_{kl}) = \sum_{i,j} w_{ij}^{(kl)}
#'   \left\{\frac{1}{2} \ln \sigma^2_{kl} + \frac{(x_{ij} - \mu_{kl})^2}{2
#'   \sigma^2_{kl}}\right\}, \qquad w_{ij}^{(kl)} =
#'   \frac{p_{k\cdot}(x_{i\cdot})^2\, p_{\cdot l}(x_{\cdot j})^2}{q_{k\cdot}\,
#'   q_{\cdot l}}.}
#' It is taken as the loss function, and the Gibbs posterior is proportional to
#' the prior times \eqn{\exp(-\sum_{k,l} \lambda_{kl} \ell_{kl})}. The learning
#' rate \eqn{\lambda_{kl}} is chosen such that the total weight of the block is
#' equal to its number of entries \eqn{N_{kl}}. With the priors
#' \eqn{\sigma^2_{kl} \sim \mathrm{IG}(\alpha, \beta_{kl})} and
#' \eqn{\mu_{kl} \mid \sigma^2_{kl} \sim N(\xi, \sigma^2_{kl} / \tau)}, the
#' posterior is
#' \deqn{\sigma^2_{kl} \mid X \sim \mathrm{IG}(\alpha + N_{kl}/2,\,
#'   \tilde\beta_{kl}), \qquad \mu_{kl} \mid \sigma^2_{kl}, X \sim
#'   N\left(\tilde\mu_{kl},\, \frac{\sigma^2_{kl}}{\tau + N_{kl}}\right),}
#' where \eqn{\tilde\mu_{kl} = (\tau \xi + N_{kl} \bar x_{kl}) / (\tau +
#' N_{kl})} and \eqn{\tilde\beta_{kl} = \beta_{kl} + \{\tau \xi^2 + \sum
#' x_{ij}^2 - (\tau + N_{kl}) \tilde\mu_{kl}^2\} / 2}. The row and column
#' clusters are kept at the BPDQ solution while the parameters are drawn. The
#' draws are therefore exact and independent, and no burn-in is needed.
#'
#' @section Assignment probabilities:
#' For a posterior draw of the block parameters, every row is assigned to the
#' row cluster with the largest membership probability, given the column
#' clusters, and every column is assigned in the same way. The proportions of
#' the draws are returned in `row_prob` and `col_prob`. At most 1000 draws,
#' equally spaced over all the draws, are used for this purpose.
#'
#' @inheritParams BPDQ
#' @param size_adjust Logical. If `TRUE` (default) the cluster sizes are
#'   estimated. If `FALSE` they are kept equal.
#' @param ndraws Number of posterior draws in each chain.
#' @param nchains Number of chains.
#' @param prior A named list of the prior parameters, on the scale of the data:
#'   \describe{
#'     \item{`alpha`}{Shape \eqn{\alpha} of the inverse-gamma prior, greater
#'       than 1. Default is 2.}
#'     \item{`beta`}{Scale \eqn{\beta_{kl}} of the inverse-gamma prior. By
#'       default \eqn{(\alpha - 1)} times the block variance of the BPDQ
#'       solution.}
#'     \item{`tau`}{Precision parameter \eqn{\tau} of the prior of the means.
#'       Default is 0.05.}
#'     \item{`mean`}{Prior mean \eqn{\xi}. By default the overall mean of the
#'       data.}
#'   }
#'
#' @return An object of class `c("BBPDQ", "BPDQ")`. It has the components of
#'   [BPDQ()], where `params` has the posterior means and `row_prob` and
#'   `col_prob` have the assignment probabilities, and in addition:
#' \item{draws}{A list with the arrays `mu` and `sigma2` (draws \eqn{\times K
#'   \times L}) and the vector `chain`.}
#' \item{posterior}{A data frame with the posterior mean, standard deviation,
#'   95\% credible interval, effective sample size and split R-hat of every
#'   block mean and variance.}
#' \item{prior}{The prior parameters used.}
#'
#' @references
#' Bhat Kapu, S. and Kiruthika, C. (2025). Block Probabilistic Distance
#' Clustering: A Unified Framework and Evaluation. Research Square, preprint.
#' \doi{10.21203/rs.3.rs-6973596/v1}
#'
#' @seealso [summary.BBPDQ()] and [plot.BBPDQ()] for the posterior summaries
#'   and plots, [BPDQ()] for BPDQ clustering without a prior.
#' @export
#' @examples
#' set.seed(1)
#' sim <- rblocknorm(60, 40, c(0.4, 0.6), c(0.3, 0.3, 0.4),
#'   meanmat = matrix(c(0, 3, -3, 0, 3, -3), nrow = 2)
#' )
#' bfit <- BBPDQ(sim$data, K = 2, L = 3, ndraws = 500)
#' bfit
#' summary(bfit)$posterior
BBPDQ <- function(X, K, L, size_adjust = TRUE, ndraws = 2000, nchains = 2,
                  prior = list(), init = c("pdq", "kmeanspp", "kmeans"),
                  nstart = 10, maxit = 200, tol = 0.001, std = TRUE,
                  row_mem = NULL, col_mem = NULL,
                  row_labels = NULL, col_labels = NULL, trust = 1,
                  verbose = FALSE) {
  .check_count(ndraws, "ndraws")
  .check_count(nchains, "nchains")
  set <- list(
    K = K, L = L, blockdist = "gaussian", size_adjust = isTRUE(size_adjust),
    membership = "hard", rule = "pd", gamma = 1, init = match.arg(init),
    nstart = nstart, maxit = maxit, tol = tol, trust = trust,
    verbose = isTRUE(verbose)
  )
  prep <- .prepare(X, set, std, row_mem, col_mem, row_labels, col_labels)
  fit <- .fit(prep$X, prep$set, prep$z0, prep$w0)
  out <- .result(fit, prep)
  hp <- .prior(prior, fit$theta, prep$scaling, K, L)
  draws <- .draw_posterior(.posterior(prep$X, fit, hp), ndraws, nchains)
  prob <- .assignment(prep$X, fit, draws, prep$set)

  center <- prep$scaling[["center"]]
  scale <- prep$scaling[["scale"]]
  mu <- draws$mu * scale + center
  sigma2 <- draws$sigma2 * scale^2
  out$params <- list(mu = apply(mu, 2:3, mean), sigma2 = apply(sigma2, 2:3, mean))
  dimnames(prob$row) <- dimnames(out$row_prob)
  dimnames(prob$col) <- dimnames(out$col_prob)
  out$row_prob <- prob$row
  out$col_prob <- prob$col
  out$draws <- list(mu = mu, sigma2 = sigma2, chain = draws$chain)
  out$posterior <- .posterior_table(mu, sigma2, draws$chain)
  out$prior <- list(alpha = hp$alpha, beta = hp$beta * scale^2, tau = hp$tau,
                    mean = hp$xi * scale + center)
  out$call <- match.call()
  class(out) <- c("BBPDQ", "BPDQ")
  out
}

# Prior parameters on the standardized scale.
.prior <- function(prior, theta, scaling, K, L) {
  if (!is.list(prior)) stop("prior must be a list.")
  bad <- setdiff(names(prior), c("alpha", "beta", "tau", "mean"))
  if (length(bad)) stop("Unknown prior parameter(s): ", paste(bad, collapse = ", "))
  use <- function(value, default) matrix(if (is.null(value)) default else value, K, L)
  alpha <- use(prior$alpha, 2)
  tau <- use(prior$tau, 0.05)
  if (any(alpha <= 1)) stop("prior$alpha must be greater than 1.")
  if (any(tau <= 0)) stop("prior$tau must be positive.")
  if (any(prior$beta <= 0)) stop("prior$beta must be positive.")
  scale <- scaling[["scale"]]
  beta <- if (is.null(prior$beta)) (alpha - 1) * theta$sigma2 else use(prior$beta / scale^2)
  xi <- use(if (is.null(prior$mean)) 0 else (prior$mean - scaling[["center"]]) / scale)
  list(alpha = alpha, beta = beta, tau = tau, xi = xi)
}

# Normal-inverse-gamma posterior of every block given the row and column
# clusters.
.posterior <- function(X, fit, hp) {
  Z <- .label_matrix(fit$z, ncol(fit$P))
  W <- .label_matrix(fit$w, ncol(fit$R))
  N <- outer(colSums(Z), colSums(W))
  A <- hp$tau + N
  mean <- (hp$tau * hp$xi + crossprod(Z, X %*% W)) / A
  ss <- hp$tau * hp$xi^2 + crossprod(Z, X^2 %*% W) - A * mean^2
  list(A = A, mean = mean, shape = hp$alpha + N / 2, rate = hp$beta + pmax(ss, 0) / 2)
}

# Exact independent draws of all chains: arrays (draws x K x L).
.draw_posterior <- function(post, ndraws, nchains) {
  m <- ndraws * nchains
  dims <- c(m, dim(post$mean))
  each <- function(a) rep(as.vector(a), each = m)
  s2 <- 1 / stats::rgamma(prod(dims), shape = each(post$shape), rate = each(post$rate))
  mu <- stats::rnorm(prod(dims), each(post$mean), sqrt(s2 / each(post$A)))
  list(mu = array(mu, dims), sigma2 = array(s2, dims),
       chain = rep(seq_len(nchains), each = ndraws))
}

# Proportion of the draws in which every row (column) is assigned to each
# cluster, given the column (row) clusters and the cluster sizes.
.assignment <- function(X, fit, draws, set, max_draws = 1000) {
  m <- dim(draws$mu)[1]
  use <- unique(round(seq(1, m, length.out = min(m, max_draws))))
  B <- .dist_weight(fit$R, fit$qc, "pd")
  A <- .dist_weight(fit$P, fit$qr, "pd")
  row <- 0 * fit$P
  col <- 0 * fit$R
  for (t in use) {
    theta <- list(mu = draws$mu[t, , ], sigma2 = draws$sigma2[t, , ])
    D <- .block_dist(X, theta, "gaussian")
    p <- .use_labels(.update_prob(.row_dist(D, B, set$K), fit$qr), set$rl, set$trust)
    r <- .use_labels(.update_prob(.col_dist(D, A, set$L), fit$qc), set$cl, set$trust)
    row <- row + .harden(p)
    col <- col + .harden(r)
  }
  list(row = row / length(use), col = col / length(use))
}

# Posterior summary with effective sample size and split R-hat.
.posterior_table <- function(mu, s2, chain) {
  K <- dim(mu)[2]
  L <- dim(mu)[3]
  out <- vector("list", 2 * K * L)
  i <- 0
  for (k in seq_len(K)) for (l in seq_len(L)) for (par in c("mu", "sigma2")) {
    x <- if (par == "mu") mu[, k, l] else s2[, k, l]
    by_chain <- split(x, chain)
    i <- i + 1
    out[[i]] <- data.frame(
      parameter = sprintf("%s[%d,%d]", par, k, l),
      mean = mean(x), sd = stats::sd(x),
      q2.5 = unname(stats::quantile(x, 0.025)),
      q97.5 = unname(stats::quantile(x, 0.975)),
      ess = sum(vapply(by_chain, .ess, numeric(1))),
      rhat = .rhat(do.call(cbind, by_chain))
    )
  }
  do.call(rbind, out)
}

# Effective sample size from the initial positive sequence of
# autocorrelations.
.ess <- function(x) {
  m <- length(x)
  if (m < 4 || stats::var(x) == 0) return(m)
  ac <- stats::acf(x, lag.max = min(m - 1, 200), plot = FALSE)$acf[-1]
  s <- 0
  for (h in seq(1, length(ac) - 1, by = 2)) {
    pair <- ac[h] + ac[h + 1]
    if (!is.finite(pair) || pair < 0) break
    s <- s + pair
  }
  m / (1 + 2 * s)
}

# Split R-hat; x is a matrix of draws x chains.
.rhat <- function(x) {
  m <- nrow(x) %/% 2
  if (m < 2) return(NA_real_)
  xs <- cbind(x[seq_len(m), , drop = FALSE], x[m + seq_len(m), , drop = FALSE])
  B <- m * stats::var(colMeans(xs))
  W <- mean(apply(xs, 2, stats::var))
  if (W == 0) return(1)
  sqrt(((m - 1) / m * W + B / m) / W)
}
