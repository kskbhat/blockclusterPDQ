#' Bayesian block probabilistic distance clustering
#'
#' Bayesian version of [BPDQ()] for Gaussian blocks. The rows and columns are
#' first partitioned by [BPDQ()] with the Gaussian distance; the block means and
#' variances are then drawn from a calibrated Gibbs posterior, and the
#' uncertainty of the block parameters is carried to the row and column
#' assignments.
#'
#' The Gibbs posterior (Bissiri, Holmes and Walker, 2016) of block \eqn{(k, l)}
#' is proportional to the prior times \eqn{\exp(-\lambda_{kl}\ell_{kl})}, where
#' \eqn{\ell_{kl}} is the Gaussian negative log-likelihood of the block entries
#' weighted by the BPDQ memberships. The learning rate \eqn{\lambda_{kl}} is set
#' so that the total weight of the block equals its number of entries
#' \eqn{N_{kl}}; the posterior is then the normal-inverse-gamma posterior of a
#' Gaussian block given the partition:
#' \deqn{\sigma^2_{kl} \mid X \sim \mathrm{Inv\text{-}Gamma}(\alpha + N_{kl}/2,\;
#'   \tilde\beta_{kl}), \qquad
#'   \mu_{kl} \mid \sigma^2_{kl}, X \sim N(\tilde\mu_{kl},\;
#'   \sigma^2_{kl}/(\tau + N_{kl})),}
#' with \eqn{\tilde\mu_{kl} = (\tau\xi + N_{kl}\bar x_{kl})/(\tau + N_{kl})} and
#' \eqn{\tilde\beta_{kl} = \beta_{kl} + \{\tau\xi^2 + \sum x^2 -
#' (\tau + N_{kl})\tilde\mu_{kl}^2\}/2}. The partition is held at the BPDQ
#' estimate while the parameters are drawn, as in a cut posterior (Plummer,
#' 2015), so the draws are exact and independent: no burn-in or thinning is
#' needed.
#'
#' For every draw, each row is assigned to the row cluster with the largest
#' membership probability given the drawn parameters and the estimated column
#' partition, and each column likewise given the estimated row partition. The
#' proportions of draws give the assignment probabilities `row_prob` and
#' `col_prob`. Known labels (`row_labels`, `col_labels`) are used in the point
#' estimate and in every posterior assignment draw, as in [BPDQ()].
#'
#' @inheritParams BPDQ
#' @param ndraws Number of posterior draws per chain.
#' @param nchains Number of chains. With two or more, the summary reports the
#'   split R-hat across chains.
#' @param prior Named list of prior settings, on the scale of the data:
#'   \describe{
#'     \item{`alpha`}{Inverse-gamma shape (default 2; must exceed 1).}
#'     \item{`beta`}{Inverse-gamma scale; by default \eqn{(\alpha-1)} times
#'       the block variance of the BPDQ fit, so the prior mean of each variance
#'       is that estimate.}
#'     \item{`tau`}{Prior precision multiplier of the means (default 0.05, a
#'       weak prior).}
#'     \item{`mean`}{Prior mean \eqn{\xi} of the block means (default: the
#'       overall mean of the data).}
#'   }
#'
#' @return An object of class `c("BBPDQ", "BPDQ")`: the components of
#'   [BPDQ()], with `params` holding posterior means, `row_prob` and
#'   `col_prob` holding assignment probabilities, and in addition
#' \item{draws}{List with arrays `mu` and `sigma2` of dimension
#'   (draws x K x L) on the data scale, and the vector `chain`.}
#' \item{posterior}{Data frame with the posterior mean, standard deviation,
#'   95\% credible interval, effective sample size and R-hat of every block
#'   mean and variance.}
#' \item{prior}{The prior settings used, on the data scale.}
#'
#' @references
#' Bissiri, P. G., Holmes, C. C. and Walker, S. G. (2016). A general framework
#' for updating belief distributions. \emph{Journal of the Royal Statistical
#' Society: Series B}, 78(5), 1103--1130.
#'
#' Plummer, M. (2015). Cuts in Bayesian graphical models. \emph{Statistics and
#' Computing}, 25(1), 37--43.
#'
#' @seealso [summary.BBPDQ()] and [plot.BBPDQ()] for posterior summaries and
#'   plots; [BPDQ()] for the point estimate.
#' @export
#' @examples
#' set.seed(1)
#' sim <- rblocknorm(60, 40, c(0.4, 0.6), c(0.3, 0.3, 0.4),
#'   meanmat = matrix(c(0, 3, -3, 0, 3, -3), nrow = 2)
#' )
#' bfit <- BBPDQ(sim$data, K = 2, L = 3, ndraws = 500)
#' bfit
#' head(summary(bfit)$posterior)
BBPDQ <- function(X, K, L, size_adjust = TRUE, ndraws = 2000, nchains = 2,
                  prior = list(), init = c("kmeanspp", "kmeans"), nstart = 10,
                  maxit = 200, tol = 1e-6, std = TRUE,
                  row_mem = NULL, col_mem = NULL,
                  row_labels = NULL, col_labels = NULL, trust = 1,
                  verbose = FALSE) {
  init <- match.arg(init)
  .check_positive_int(ndraws, "ndraws")
  .check_positive_int(nchains, "nchains")
  prep <- .prepare(X, K, L, "gaussian", nstart, maxit, tol, std, row_mem, col_mem,
                   row_labels, col_labels, trust)
  fit <- .fit(prep$X, K, L, "gaussian", isTRUE(size_adjust), init, nstart, maxit, tol,
              prep$z0, prep$w0, verbose, rl = prep$rl, cl = prep$cl, trust = prep$trust)
  out <- .result(fit, prep, K, L, "gaussian", isTRUE(size_adjust))
  hp <- .prior(prior, fit, prep$scaling, K, L)
  post <- .nig_posterior(prep$X, fit, hp, K, L)
  draws <- .draw_nig(post, ndraws, nchains)
  asg <- .assignment_probs(prep$X, fit, draws, K, L, prep$rl, prep$cl, prep$trust)

  sc <- prep$scaling
  mu <- draws$mu * sc[["scale"]] + sc[["center"]]
  s2 <- draws$sigma2 * sc[["scale"]]^2
  out$params <- list(mu = apply(mu, c(2, 3), mean), sigma2 = apply(s2, c(2, 3), mean))
  out$row_prob <- asg$row
  out$col_prob <- asg$col
  out$row_mem <- max.col(asg$row, ties.method = "first")
  out$col_mem <- max.col(asg$col, ties.method = "first")
  out$draws <- list(mu = mu, sigma2 = s2, chain = draws$chain)
  out$posterior <- .posterior_table(mu, s2, draws$chain)
  out$prior <- list(alpha = hp$alpha, beta = hp$beta * sc[["scale"]]^2, tau = hp$tau,
                    mean = hp$xi * sc[["scale"]] + sc[["center"]])
  out$call <- match.call()
  class(out) <- c("BBPDQ", "BPDQ")
  out
}

# Prior settings on the standardized scale.
.prior <- function(prior, fit, sc, K, L) {
  if (!is.list(prior)) stop("prior must be a list.")
  bad <- setdiff(names(prior), c("alpha", "beta", "tau", "mean"))
  if (length(bad)) stop("Unknown prior setting(s): ", paste(bad, collapse = ", "))
  alpha <- prior$alpha %||% 2
  tau <- prior$tau %||% 0.05
  if (any(alpha <= 1)) stop("prior$alpha must exceed 1.")
  if (any(tau <= 0)) stop("prior$tau must be positive.")
  beta <- if (is.null(prior$beta)) {
    (alpha - 1) * fit$theta$sigma2
  } else {
    if (any(prior$beta <= 0)) stop("prior$beta must be positive.")
    matrix(prior$beta / sc[["scale"]]^2, K, L)
  }
  xi <- if (is.null(prior$mean)) 0 else (prior$mean - sc[["center"]]) / sc[["scale"]]
  list(alpha = matrix(alpha, K, L), beta = matrix(beta, K, L),
       tau = matrix(tau, K, L), xi = matrix(xi, K, L))
}

`%||%` <- function(a, b) if (is.null(a)) b else a

# Normal-inverse-gamma posterior of every block given the partition.
.nig_posterior <- function(X, fit, hp, K, L) {
  rows <- .groups(fit$z, K)
  cols <- .groups(fit$w, L)
  N <- outer(lengths(rows), lengths(cols))
  S1 <- S2 <- matrix(0, K, L)
  for (k in seq_len(K)) for (l in seq_len(L)) {
    x <- X[rows[[k]], cols[[l]]]
    S1[k, l] <- sum(x)
    S2[k, l] <- sum(x^2)
  }
  A <- hp$tau + N
  m <- (hp$tau * hp$xi + S1) / A
  b <- hp$beta + pmax(hp$tau * hp$xi^2 + S2 - A * m^2, 0) / 2
  list(A = A, mean = m, shape = hp$alpha + N / 2, rate = b)
}

# Exact independent draws, all chains at once: arrays (draws x K x L).
.draw_nig <- function(post, ndraws, nchains) {
  m <- ndraws * nchains
  dims <- c(m, dim(post$mean))
  rep_draws <- function(a) rep(as.vector(a), each = m)
  s2 <- 1 / stats::rgamma(prod(dims), shape = rep_draws(post$shape), rate = rep_draws(post$rate))
  mu <- stats::rnorm(prod(dims), rep_draws(post$mean), sqrt(s2 / rep_draws(post$A)))
  list(mu = array(mu, dims), sigma2 = array(s2, dims),
       chain = rep(seq_len(nchains), each = ndraws))
}

# Proportion of draws in which every row (column) is assigned to each cluster,
# given the drawn parameters and the estimated column (row) partition. For the
# Gaussian distance the marginal distances are quadratic in the data, so they
# come from sums computed once.
.assignment_probs <- function(X, fit, draws, K, L, rl = NULL, cl = NULL, trust = 1) {
  rows <- .groups(fit$z, K)
  cols <- .groups(fit$w, L)
  X2 <- X^2
  A1 <- A2 <- matrix(0, nrow(X), L)
  for (l in seq_len(L)) {
    A1[, l] <- rowSums(X[, cols[[l]], drop = FALSE]) / fit$qc[l]
    A2[, l] <- rowSums(X2[, cols[[l]], drop = FALSE]) / fit$qc[l]
  }
  B1 <- B2 <- matrix(0, ncol(X), K)
  for (k in seq_len(K)) {
    B1[, k] <- colSums(X[rows[[k]], , drop = FALSE]) / fit$qr[k]
    B2[, k] <- colSums(X2[rows[[k]], , drop = FALSE]) / fit$qr[k]
  }
  sl <- lengths(cols) / fit$qc
  rk <- lengths(rows) / fit$qr
  row_count <- matrix(0, nrow(X), K)
  col_count <- matrix(0, ncol(X), L)
  ri <- seq_len(nrow(X))
  ci <- seq_len(ncol(X))
  for (t in seq_len(dim(draws$mu)[1])) {
    M <- draws$mu[t, , ]
    C <- 1 / (2 * draws$sigma2[t, , ])
    dim(M) <- dim(C) <- c(K, L)
    CM <- C * M
    CM2 <- CM * M
    dr <- A2 %*% t(C) - 2 * A1 %*% t(CM) + rep(drop(CM2 %*% sl), each = nrow(X))
    dc <- B2 %*% C - 2 * B1 %*% CM + rep(drop(rk %*% CM2), each = ncol(X))
    zi <- .assign_known(pmax(dr, .tiny), fit$qr, "pd", 1, rl, trust)
    wj <- .assign_known(pmax(dc, .tiny), fit$qc, "pd", 1, cl, trust)
    row_count[cbind(ri, zi)] <- row_count[cbind(ri, zi)] + 1
    col_count[cbind(ci, wj)] <- col_count[cbind(ci, wj)] + 1
  }
  m <- dim(draws$mu)[1]
  list(row = row_count / m, col = col_count / m)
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
# autocorrelations (Geyer, 1992).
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

# Split R-hat (Gelman et al., 2013); x is a matrix of draws x chains.
.rhat <- function(x) {
  m <- nrow(x) %/% 2
  if (m < 2) return(NA_real_)
  xs <- cbind(x[seq_len(m), , drop = FALSE], x[m + seq_len(m), , drop = FALSE])
  B <- m * stats::var(colMeans(xs))
  W <- mean(apply(xs, 2, stats::var))
  if (W == 0) return(1)
  sqrt(((m - 1) / m * W + B / m) / W)
}
