#' Print and summarize Bayesian BPDQ clustering
#'
#' Methods for the objects returned by [BBPDQ()].
#'
#' @param x,object An object returned by [BBPDQ()] or, for
#'   `print.summary.BBPDQ()`, its summary.
#' @param digits Number of significant digits printed.
#' @param ... Further arguments passed to the methods of [BPDQ()].
#' @return `summary()` returns an object of class
#'   `c("summary.BBPDQ", "summary.BPDQ")`: the components of
#'   [summary.BPDQ()], where the block parameters are posterior means and the
#'   silhouette is calculated from the assignment probabilities, and
#'   `posterior`, a data frame with the posterior mean, standard deviation,
#'   95\% credible interval, effective sample size and split R-hat of every
#'   block mean and variance. The `print()` methods return their argument
#'   invisibly.
#' @seealso [plot.BBPDQ()].
#' @examples
#' set.seed(1)
#' sim <- rblocknorm(60, 30, c(0.5, 0.5), c(0.3, 0.3, 0.4),
#'   meanmat = matrix(c(-2, 2, 0, 0, 2, -2), nrow = 2)
#' )
#' bfit <- BBPDQ(sim$data, K = 2, L = 3, ndraws = 500)
#' bfit
#' summary(bfit)
#' @name summary.BBPDQ
NULL

#' @rdname summary.BBPDQ
#' @export
print.BBPDQ <- function(x, ...) {
  NextMethod()
  cat(sprintf("%d posterior draws in %d chain(s); summary() gives the credible intervals\n",
              length(x$draws$chain), max(x$draws$chain)))
  invisible(x)
}

#' @rdname summary.BBPDQ
#' @export
summary.BBPDQ <- function(object, ...) {
  out <- NextMethod()
  out$posterior <- object$posterior
  out$ndraws <- length(object$draws$chain)
  out$nchains <- max(object$draws$chain)
  class(out) <- c("summary.BBPDQ", class(out))
  out
}

#' @rdname summary.BBPDQ
#' @export
print.summary.BBPDQ <- function(x, digits = 4, ...) {
  NextMethod()
  cat(sprintf("\nPosterior summary (%d draws in %d chain(s)):\n",
              x$ndraws, x$nchains))
  print(format(x$posterior, digits = digits), row.names = FALSE)
  invisible(x)
}

#' Plot Bayesian BPDQ clustering
#'
#' Plots of the posterior distribution obtained by [BBPDQ()]. All the plots of
#' [plot.BPDQ()] are also available.
#'
#' @param x An object returned by [BBPDQ()].
#' @param type Type of plot:
#'   \describe{
#'     \item{`"intervals"`}{Posterior means and 95\% credible intervals of the
#'       block means and variances (default).}
#'     \item{`"density"`}{Histograms of the posterior draws of the block
#'       means.}
#'     \item{`"trace"`}{Posterior draws of the block means and variances in the
#'       order in which they are drawn.}
#'     \item{`"blockcluster"`, `"distribution"`, `"convergence"`,
#'       `"uncertainty"`}{The plots of [plot.BPDQ()]. The `"uncertainty"` plot
#'       uses the assignment probabilities.}
#'   }
#' @param ... Further arguments passed to [plot.BPDQ()].
#' @return `x`, invisibly. The function is called for the plot.
#' @seealso [summary.BBPDQ()], [plot.BPDQ()].
#' @examples
#' set.seed(1)
#' sim <- rblocknorm(60, 30, c(0.5, 0.5), c(0.3, 0.3, 0.4),
#'   meanmat = matrix(c(-2, 2, 0, 0, 2, -2), nrow = 2)
#' )
#' bfit <- BBPDQ(sim$data, K = 2, L = 3, ndraws = 500)
#' plot(bfit)
#' plot(bfit, type = "density")
#' plot(bfit, type = "trace")
#' plot(bfit, type = "blockcluster")
#' @export
plot.BBPDQ <- function(x, type = c("intervals", "density", "trace", "blockcluster",
                                   "distribution", "convergence", "uncertainty"),
                       ...) {
  type <- match.arg(type)
  if (!type %in% c("intervals", "density", "trace")) return(plot.BPDQ(x, type = type, ...))
  op <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(op))
  switch(
    type,
    intervals = .plot_intervals(x),
    density = .plot_density(x),
    trace = .plot_trace(x)
  )
  invisible(x)
}

.block_labels <- function(K, L) {
  as.vector(outer(seq_len(K), seq_len(L), function(k, l) sprintf("(%d,%d)", k, l)))
}

.plot_intervals <- function(x) {
  graphics::par(mfrow = c(1, 2), mar = c(4, 5, 2, 1))
  lab <- .block_labels(x$K, x$L)
  for (par in c("mu", "sigma2")) {
    d <- x$draws[[par]]
    est <- apply(d, c(2, 3), mean)
    lo <- apply(d, c(2, 3), stats::quantile, 0.025)
    hi <- apply(d, c(2, 3), stats::quantile, 0.975)
    y <- rev(seq_along(lab))
    graphics::plot(as.vector(est), y, xlim = range(lo, hi), yaxt = "n", pch = 19,
                   col = "#0054AD", ylab = "",
                   xlab = if (par == "mu") "Block mean" else "Block variance",
                   main = if (par == "mu") "Block means" else "Block variances")
    graphics::segments(as.vector(lo), y, as.vector(hi), y, col = "#0054AD", lwd = 2)
    graphics::axis(2, at = y, labels = lab, las = 1)
  }
}

.plot_density <- function(x) {
  graphics::par(mfrow = c(x$K, x$L), mar = c(4, 4, 2, 1), oma = c(0, 0, 2, 0))
  for (k in seq_len(x$K)) for (l in seq_len(x$L)) {
    d <- x$draws$mu[, k, l]
    graphics::hist(d, prob = TRUE, col = "lightblue", border = "white",
                   main = sprintf("Block (%d, %d)", k, l), xlab = "Block mean")
    graphics::abline(v = stats::quantile(d, c(0.025, 0.975)), lty = 2, col = "#A6081A")
  }
  graphics::mtext("Posterior draws of the block means", outer = TRUE, cex = 1.2)
}

.plot_trace <- function(x) {
  graphics::par(mfrow = c(2, 1), mar = c(4, 4, 2, 1))
  m <- length(x$draws$chain)
  cols <- grDevices::hcl.colors(x$K * x$L, "Dark 3")
  graphics::matplot(matrix(x$draws$mu, m), type = "l", lty = 1, col = cols,
                    xlab = "Draw", ylab = "Block mean", main = "Block means")
  graphics::matplot(matrix(x$draws$sigma2, m), type = "l", lty = 1, col = cols,
                    xlab = "Draw", ylab = "Block variance", main = "Block variances")
}
