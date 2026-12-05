#' Control parameters for Bayesian Block PDQ (BBPDQ)
#'
#' Hyperparameters and sampler settings for `method = "BBPDQ"` in [BPDQ()],
#' the Gibbs-posterior (generalized Bayes) extension of Gaussian block PDQ.
#' For block \eqn{(k,l)} the generalized posterior is
#' \deqn{\pi(\mu_{kl},\sigma^2_{kl}\mid X) \propto \pi(\mu_{kl}\mid\sigma^2_{kl})
#'   \pi(\sigma^2_{kl}) \exp\{-\lambda_{kl}\,\ell_{kl}(\mu_{kl},\sigma^2_{kl})\},}
#' with \eqn{\sigma^2_{kl}\sim \mathrm{Inv\text{-}Gamma}(\alpha,\beta_{kl})},
#' \eqn{\mu_{kl}\mid\sigma^2_{kl}\sim N(\xi_{kl},\sigma^2_{kl}/\tau)} and
#' block loss \eqn{\ell_{kl}=\sum_{ij} w^{(kl)}_{ij}\{c\,\tfrac12\log\sigma^2_{kl}
#'   + \tfrac12(x_{ij}-\mu_{kl})^2/\sigma^2_{kl}\}},
#' \eqn{w^{(kl)}_{ij}=p_{k\cdot}(x_{i\cdot})^2 p_{\cdot l}(x_{\cdot j})^2/(q_{k\cdot}q_{\cdot l})}.
#'
#' @param n_iter Total number of MCMC iterations \eqn{T}.
#' @param burnin Number of initial draws discarded \eqn{B}.
#' @param thin Keep every `thin`-th draw after burn-in.
#' @param nchains Number of independent chains (needed for R-hat).
#' @param lambda Learning rate. A positive number gives the fixed \eqn{\lambda}
#'   of the paper (1 for simulated, 0.5 for real data). `"auto"` (default)
#'   calibrates one \eqn{\lambda_{kl}} per block by information matching:
#'   \eqn{\lambda_{kl}W_{kl}=N_{kl}}, where \eqn{W_{kl}=\sum_{ij}w^{(kl)}_{ij}}
#'   and \eqn{N_{kl}=\sum_i p_{k\cdot}(x_{i\cdot})\sum_j p_{\cdot l}(x_{\cdot j})}
#'   is the effective number of entries in the block, so that the posterior
#'   of \eqn{\mu_{kl}} has the spread of a conjugate posterior based on
#'   \eqn{N_{kl}} observations instead of collapsing or staying at the prior.
#'   It is computed once from the starting fit and then held fixed.
#' @param loss `"distance"` (paper, \eqn{c=0}: the Gaussian probabilistic
#'   distance of eq. 17, giving \eqn{\sigma^2_{kl}\sim\mathrm{IG}(\alpha,\tilde\beta_{kl})})
#'   or `"likelihood"` (default, \eqn{c=1}: the Gaussian negative
#'   log-density, giving \eqn{\mathrm{IG}(\alpha+\lambda_{kl}W_{kl}/2,\tilde\beta_{kl})}).
#'   With `"distance"` the loss decreases monotonically in \eqn{\sigma^2_{kl}},
#'   so the variance posterior never concentrates as the data grow.
#' @param alpha Inverse-gamma shape \eqn{\alpha_{kl}} (scalar or K x L).
#' @param beta Inverse-gamma scale \eqn{\beta_{kl}}; `NULL` sets
#'   \eqn{\beta_{kl}=(\alpha-1)s^2_{kl}} from the starting blocks.
#' @param tau Prior precision \eqn{\tau_{kl}} of the means.
#' @param xi Prior means \eqn{\xi_{kl}}: `"global"` (overall mean, paper),
#'   `"block"` (starting block means) or a number / K x L matrix.
#' @param sampler How memberships and sizes enter the sampler:
#'   \describe{
#'   \item{`"cut"`}{(default) memberships and sizes are fixed at the BPDQ
#'     estimate \eqn{(\hat p,\hat q)} while drawing \eqn{\theta}, as in a cut
#'     (modular) posterior (Plummer, 2015). The conditionals of the paper
#'     (eq. 35, 38) are then exact, draws are independent, and membership
#'     uncertainty is obtained by re-solving \eqn{p(\theta)} at every draw.}
#'   \item{`"alternating"`}{Algorithm 1 of the paper: one membership sweep,
#'     then one conjugate draw, repeated. Memberships and sizes are treated as
#'     constants inside each draw, so the chain has no explicit target
#'     distribution.}
#'   \item{`"mh"`}{the conjugate draw is used as a Metropolis-Hastings
#'     proposal and accepted with the profiled ratio
#'     \eqn{\pi(\theta)\exp\{-\lambda\ell(p(\theta),q(\theta),\theta)\}}, where
#'     \eqn{p(\theta),q(\theta)} are re-solved at the proposal. This targets a
#'     well-defined distribution, but acceptance can be very low when
#'     \eqn{\lambda W} is large; the acceptance rate is reported.}
#'   }
#' @param mh Deprecated; `mh = TRUE` is `sampler = "mh"`.
#' @param inner Number of membership sweeps used to re-solve \eqn{(p, q)}
#'   at a new \eqn{\theta} (samplers `"cut"` and `"mh"`).
#' @param keep_memberships Store thinned membership draws (for credible
#'   intervals of memberships). Requires memory `n*K + d*L` per kept draw.
#'
#' @return An object of class `bbpdq_control`.
#' @export
#' @examples
#' bayes_control()
#' bayes_control(lambda = 1, loss = "distance", sampler = "alternating") # as in the paper
bayes_control <- function(n_iter = 4000, burnin = 1000, thin = 1, nchains = 1,
                          lambda = "auto",
                          loss = c("likelihood", "distance"),
                          alpha = 2, beta = NULL, tau = 0.05, xi = "global",
                          sampler = c("cut", "alternating", "mh"),
                          inner = 5, keep_memberships = TRUE, mh = NULL) {
  loss <- match.arg(loss)
  sampler <- match.arg(sampler)
  if (!is.null(mh)) sampler <- if (isTRUE(mh)) "mh" else "alternating"
  if (burnin >= n_iter) stop("burnin must be smaller than n_iter.")
  if (!(identical(lambda, "auto") || (is.numeric(lambda) && all(lambda > 0))))
    stop("lambda must be 'auto' or positive.")
  if (any(alpha <= 1)) stop("alpha must exceed 1 so that the prior variance mean is finite.")
  structure(list(n_iter = n_iter, burnin = burnin, thin = thin, nchains = nchains,
                 lambda = lambda, loss = loss, alpha = alpha, beta = beta,
                 tau = tau, xi = xi, sampler = sampler, mh = sampler == "mh",
                 inner = inner,
                 keep_memberships = keep_memberships),
            class = "bbpdq_control")
}

#' @export
print.bbpdq_control <- function(x, ...) {
  cat("BBPDQ control\n")
  for (nm in names(x)) {
    val <- x[[nm]]
    cat(sprintf("  %-17s %s\n", nm,
                if (is.null(val)) "(auto)" else paste(format(val), collapse = " ")))
  }
  invisible(x)
}

# Sufficient statistics of the weighted block loss (paper eq. 27)
.bayes_stats <- function(X, st) {
  a <- sweep(st$pr^2, 2, st$qr, "/")
  b <- sweep(st$pc^2, 2, st$qc, "/")
  W <- outer(colSums(a), colSums(b))
  S1 <- .blocksum(a, b, X)
  S2 <- .blocksum(a, b, X^2)
  list(W = W, xbar = S1 / pmax(W, .tiny), S = S2)
}

# Conjugate (normal-inverse-gamma) parameters, paper eq. 31-33 and 38
.nig_params <- function(stats, hp, lambda) {
  At <- hp$tau + lambda * stats$W
  mut <- (hp$tau * hp$xi + lambda * stats$W * stats$xbar) / At
  Ct <- 2 * hp$beta + hp$tau * hp$xi^2 + lambda * stats$S - At * mut^2
  bt <- pmax(Ct / 2, 1e-12)
  at <- hp$alpha + if (hp$loss == "likelihood") lambda * stats$W / 2 else 0
  list(A = At, mu = mut, alpha = at, beta = bt)
}

.ldinvgamma <- function(x, a, b) a * log(b) - lgamma(a) - (a + 1) * log(x) - b / x

.ldnig <- function(mu, s2, nig) {
  sum(.ldinvgamma(s2, nig$alpha, nig$beta) +
        stats::dnorm(mu, nig$mu, sqrt(s2 / nig$A), log = TRUE))
}

.ldprior <- function(mu, s2, hp) {
  sum(.ldinvgamma(s2, hp$alpha, hp$beta) +
        stats::dnorm(mu, hp$xi, sqrt(s2 / hp$tau), log = TRUE))
}

# Profiled block loss l*(theta) weighted by lambda
.loss_value <- function(X, st, lambda, hp) {
  s <- .bayes_stats(X, st)
  quad <- 0.5 * (s$S - 2 * st$theta$mu * s$xbar * s$W + st$theta$mu^2 * s$W) / st$theta$sigma2
  lv <- quad + if (hp$loss == "likelihood") 0.5 * s$W * log(st$theta$sigma2) else 0
  sum(lambda * lv)
}

.solve_memberships <- function(st, ctrl, inner) {
  for (i in seq_len(inner)) st <- .sweep_memberships(st, ctrl)
  st
}

.one_chain <- function(X, st, ctrl, hp, lambda, bc, chain) {
  K <- ncol(st$pr)
  L <- ncol(st$pc)
  n <- nrow(X)
  d <- ncol(X)
  keep <- seq(bc$burnin + 1, bc$n_iter, by = bc$thin)
  nk <- length(keep)
  mu_draws <- s2_draws <- array(NA_real_, c(nk, K, L))
  pr_sum <- matrix(0, n, K)
  pc_sum <- matrix(0, d, L)
  pr_draws <- if (bc$keep_memberships) array(NA_real_, c(nk, n, K)) else NULL
  pc_draws <- if (bc$keep_memberships) array(NA_real_, c(nk, d, L)) else NULL
  loss_trace <- numeric(bc$n_iter)
  accepted <- 0
  st_hat <- st
  if (bc$sampler == "cut") nig_cut <- .nig_params(.bayes_stats(X, st_hat), hp, lambda)
  if (bc$sampler == "mh") {
    st <- .solve_memberships(st, ctrl, bc$inner)
    cur_lp <- .ldprior(st$theta$mu, st$theta$sigma2, hp) - .loss_value(X, st, lambda, hp)
  }
  j <- 0
  for (t in seq_len(bc$n_iter)) {
    if (bc$sampler == "alternating") st <- .sweep_memberships(st, ctrl)  # Algorithm 1, lines 6-11
    nig <- if (bc$sampler == "cut") nig_cut else .nig_params(.bayes_stats(X, st), hp, lambda)
    s2 <- 1 / matrix(stats::rgamma(K * L, shape = nig$alpha, rate = nig$beta), K, L)
    mu <- matrix(stats::rnorm(K * L, nig$mu, sqrt(s2 / nig$A)), K, L)
    if (bc$sampler == "mh") {
      prop <- st
      prop$theta <- list(mu = mu, sigma2 = s2)
      prop$D <- .dist_array(X, prop$theta, "gaussianpd")
      prop <- .solve_memberships(prop, ctrl, bc$inner)
      prop_lp <- .ldprior(mu, s2, hp) - .loss_value(X, prop, lambda, hp)
      nig_rev <- .nig_params(.bayes_stats(X, prop), hp, lambda)
      log_r <- prop_lp - cur_lp +
        .ldnig(st$theta$mu, st$theta$sigma2, nig_rev) - .ldnig(mu, s2, nig)
      if (is.finite(log_r) && log(stats::runif(1)) < log_r) {
        st <- prop
        cur_lp <- prop_lp
        accepted <- accepted + 1
      }
    } else if (bc$sampler == "cut") {
      st <- st_hat
      st$theta <- list(mu = mu, sigma2 = s2)
      st$D <- .dist_array(X, st$theta, "gaussianpd")
      if (t %in% keep) st <- .solve_memberships(st, ctrl, bc$inner)
    } else {
      st$theta <- list(mu = mu, sigma2 = s2)
      st$D <- .dist_array(X, st$theta, "gaussianpd")          # line 17
    }
    loss_trace[t] <- .loss_value(X, st, lambda, hp)
    if (t %in% keep) {
      j <- j + 1
      mu_draws[j, , ] <- st$theta$mu
      s2_draws[j, , ] <- st$theta$sigma2
      pr_sum <- pr_sum + st$pr
      pc_sum <- pc_sum + st$pc
      if (bc$keep_memberships) {
        pr_draws[j, , ] <- st$pr
        pc_draws[j, , ] <- st$pc
      }
    }
  }
  list(mu = mu_draws, sigma2 = s2_draws, pr_mean = pr_sum / nk, pc_mean = pc_sum / nk,
       pr_draws = pr_draws, pc_draws = pc_draws, loss_trace = loss_trace,
       acceptance = if (bc$sampler == "mh") accepted / bc$n_iter else NA_real_,
       last = if (bc$sampler == "cut") st_hat else st)
}

# MCMC diagnostics ------------------------------------------------------------

# Effective sample size from the initial positive sequence of autocorrelations
# (Geyer, 1992).
.ess <- function(x) {
  m <- length(x)
  if (m < 4 || stats::var(x) == 0) return(m)
  ac <- stats::acf(x, lag.max = min(m - 1, 1000), plot = FALSE)$acf[-1]
  s <- 0
  for (h in seq(1, length(ac) - 1, by = 2)) {
    pair <- ac[h] + ac[h + 1]
    if (!is.finite(pair) || pair < 0) break
    s <- s + pair
  }
  m / (1 + 2 * s)
}

# Split-R-hat (Gelman et al., 2013) for a matrix of draws (iterations x chains).
.rhat <- function(x) {
  x <- as.matrix(x)
  m <- nrow(x) %/% 2
  if (m < 2) return(NA_real_)
  xs <- cbind(x[seq_len(m), , drop = FALSE], x[m + seq_len(m), , drop = FALSE])
  B <- m * stats::var(colMeans(xs))
  Wv <- mean(apply(xs, 2, stats::var))
  if (Wv == 0) return(1)
  sqrt(((m - 1) / m * Wv + B / m) / Wv)
}

.fit_bayes <- function(X, st0, ctrl, bc, verbose) {
  K <- ncol(st0$pr)
  L <- ncol(st0$pc)
  # Starting memberships and block moments for the hyperparameters
  s2_0 <- st0$theta$sigma2
  xi <- if (is.numeric(bc$xi)) matrix(bc$xi, K, L) else if (bc$xi == "block")
    st0$theta$mu else matrix(mean(X), K, L)
  beta <- if (is.null(bc$beta)) (bc$alpha - 1) * s2_0 else matrix(bc$beta, K, L)
  hp <- list(alpha = matrix(bc$alpha, K, L), beta = beta, tau = matrix(bc$tau, K, L),
             xi = xi, loss = bc$loss)
  s0 <- .bayes_stats(X, st0)
  lambda <- if (identical(bc$lambda, "auto")) {
    outer(colSums(st0$pr), colSums(st0$pc)) / pmax(s0$W, .tiny)
  } else {
    matrix(bc$lambda, K, L)
  }

  chains <- vector("list", bc$nchains)
  for (ch in seq_len(bc$nchains)) {
    if (verbose) message("BBPDQ chain ", ch, " of ", bc$nchains)
    chains[[ch]] <- .one_chain(X, st0, ctrl, hp, lambda, bc, ch)
  }
  acc <- sapply(chains, `[[`, "acceptance")
  if (bc$sampler == "mh" && mean(acc) < 0.05) {
    warning(
      sprintf("Metropolis-Hastings acceptance rate is %.3f; ", mean(acc)),
      "the chain barely moves. Use sampler = 'cut' or a smaller lambda."
    )
  }
  mu_all <- do.call(abind_first, lapply(chains, `[[`, "mu"))
  s2_all <- do.call(abind_first, lapply(chains, `[[`, "sigma2"))
  nk <- dim(chains[[1]]$mu)[1]

  diag_tab <- expand.grid(k = seq_len(K), l = seq_len(L))
  diag_tab <- diag_tab[order(diag_tab$k, diag_tab$l), ]
  rows <- list()
  for (r in seq_len(nrow(diag_tab))) {
    k <- diag_tab$k[r]
    l <- diag_tab$l[r]
    for (par in c("mu", "sigma2")) {
      arr <- if (par == "mu") mu_all else s2_all
      x <- arr[, k, l]
      xm <- sapply(chains, function(c) c[[par]][, k, l])
      rows[[length(rows) + 1]] <- data.frame(
        parameter = sprintf("%s[%d,%d]", par, k, l),
        mean = mean(x),
        sd = stats::sd(x),
        q2.5 = unname(stats::quantile(x, 0.025)),
        q97.5 = unname(stats::quantile(x, 0.975)),
        ess = sum(apply(as.matrix(xm), 2, .ess)),
        rhat = if (bc$nchains > 1) .rhat(xm) else .rhat(as.matrix(x))
      )
    }
  }
  post <- do.call(rbind, rows)
  pr_mean <- Reduce(`+`, lapply(chains, `[[`, "pr_mean")) / bc$nchains
  pc_mean <- Reduce(`+`, lapply(chains, `[[`, "pc_mean")) / bc$nchains
  mem_ci <- NULL
  if (bc$keep_memberships) {
    prd <- do.call(abind_first, lapply(chains, `[[`, "pr_draws"))
    pcd <- do.call(abind_first, lapply(chains, `[[`, "pc_draws"))
    mem_ci <- list(row_lower = apply(prd, c(2, 3), stats::quantile, 0.025),
                   row_upper = apply(prd, c(2, 3), stats::quantile, 0.975),
                   col_lower = apply(pcd, c(2, 3), stats::quantile, 0.025),
                   col_upper = apply(pcd, c(2, 3), stats::quantile, 0.975))
  }
  # Closed-form posterior expectations at the final memberships (eq. 39-40)
  last <- chains[[1]]$last
  nig <- .nig_params(.bayes_stats(X, last), hp, lambda)
  list(draws = list(mu = mu_all, sigma2 = s2_all), chains = chains,
       posterior = post,
       mu_hat = apply(mu_all, c(2, 3), mean), sigma2_hat = apply(s2_all, c(2, 3), mean),
       mu_closed = nig$mu, sigma2_closed = nig$beta / pmax(nig$alpha - 1, .tiny),
       pr = pr_mean, pc = pc_mean, membership_ci = mem_ci,
       lambda = lambda, hyper = hp,
       acceptance = sapply(chains, `[[`, "acceptance"),
       loss_trace = sapply(chains, `[[`, "loss_trace"),
       control = bc, kept_per_chain = nk)
}

abind_first <- function(...) {
  xs <- list(...)
  dims <- dim(xs[[1]])
  out <- array(NA_real_, c(sum(sapply(xs, function(x) dim(x)[1])), dims[-1]))
  pos <- 0
  for (x in xs) {
    m <- dim(x)[1]
    idx <- pos + seq_len(m)
    if (length(dims) == 3) out[idx, , ] <- x
    pos <- pos + m
  }
  out
}
