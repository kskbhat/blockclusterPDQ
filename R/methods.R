#' @export
print.BPDQ <- function(x, ...) {
  s <- x$settings
  cat(sprintf("Block %s clustering (%s, %s distance, %s): %d x %d data, K = %d, L = %d\n",
              toupper(s$pdtype), s$method, s$blockdist, s$assign,
              nrow(x$data), ncol(x$data), x$K, x$L))
  cat(sprintf("Objective = %.6g   JDF = %.6g   iterations = %d   converged = %s\n",
              x$objective, x$jdf, x$iterations, x$converged))
  cat("Row cluster counts:    ", tabulate(x$row_mem, x$K), "\n")
  cat("Column cluster counts: ", tabulate(x$col_mem, x$L), "\n")
  cat("Block centers (data scale):\n")
  print(round(x$params_original$mu, 4))
  if (!is.null(x$bayes)) {
    cat(sprintf("BBPDQ (%s sampler): %d kept draws per chain, %d chain(s)",
                x$bayes$control$sampler, x$bayes$kept_per_chain, x$bayes$control$nchains))
    if (x$bayes$control$sampler == "mh")
      cat(sprintf(", acceptance rate %.2f", mean(x$bayes$acceptance)))
    cat("\n")
  }
  invisible(x)
}

#' Summarize a BPDQ fit
#'
#' @param object An object of class `"BPDQ"`.
#' @param ... Unused.
#' @return An object of class `summary.BPDQ` with cluster sizes, block
#'   parameters, run history and, for BBPDQ, the posterior summary (mean, sd,
#'   95% credible interval, effective sample size and R-hat for every block
#'   mean and variance).
#' @examples
#' set.seed(1)
#' sim <- rblocknorm(60, 30, c(0.5, 0.5), c(0.3, 0.3, 0.4),
#'   meanmat = matrix(c(-2, 2, 0, 0, 2, -2), nrow = 2)
#' )
#' fit <- BPDQ(sim$data, K = 2, L = 3)
#' summary(fit)
#' @export
summary.BPDQ <- function(object, ...) {
  K <- object$K
  L <- object$L
  blocks <- expand.grid(row_cluster = seq_len(K), col_cluster = seq_len(L))
  blocks$n_rows <- tabulate(object$row_mem, K)[blocks$row_cluster]
  blocks$n_cols <- tabulate(object$col_mem, L)[blocks$col_cluster]
  for (nm in names(object$params_original)) {
    if (nm == "mu_kl") next
    blocks[[nm]] <- as.vector(object$params_original[[nm]])
  }
  out <- list(settings = object$settings, blocks = blocks,
              objective = object$objective, jdf = object$jdf,
              iterations = object$iterations, converged = object$converged,
              history = object$history,
              row_uncertainty = 1 - apply(object$row_mem_prob, 1, max),
              col_uncertainty = 1 - apply(object$col_mem_prob, 1, max),
              posterior = if (!is.null(object$bayes)) object$bayes$posterior_original else NULL,
              acceptance = if (!is.null(object$bayes)) object$bayes$acceptance else NULL,
              lambda = if (!is.null(object$bayes)) object$bayes$lambda else NULL)
  class(out) <- "summary.BPDQ"
  out
}

#' @export
print.summary.BPDQ <- function(x, digits = 4, ...) {
  s <- x$settings
  cat(sprintf("BPDQ summary: method %s, distance %s, %s, stop rule '%s', selection '%s'\n",
              s$method, s$blockdist, s$pdtype, s$stopcriteria, s$select))
  cat(sprintf("Objective %.6g, JDF %.6g, %d iterations, converged: %s\n\n",
              x$objective, x$jdf, x$iterations, x$converged))
  cat("Blocks (parameters on the original data scale):\n")
  print(format(x$blocks, digits = digits), row.names = FALSE)
  cat(sprintf("\nMean membership uncertainty (1 - max p): rows %.3f, columns %.3f\n",
              mean(x$row_uncertainty), mean(x$col_uncertainty)))
  if (!is.null(x$posterior)) {
    cat("\nPosterior summary (original data scale):\n")
    print(format(x$posterior, digits = digits), row.names = FALSE)
    if (!all(is.na(x$acceptance)))
      cat(sprintf("\nMetropolis-Hastings acceptance rate: %s\n",
                  paste(round(x$acceptance, 3), collapse = ", ")))
    cat("Learning rate lambda_kl (standardized scale):\n")
    print(round(x$lambda, 4))
  }
  invisible(x)
}

#' Plot a BPDQ fit
#'
#' @param x An object of class `"BPDQ"`.
#' @param type `"blockcluster"` (original and reordered data),
#'   `"distribution"` (histograms of every block), `"convergence"`
#'   (extremal function by iteration), `"trace"` (MCMC traces of block means
#'   and variances, BBPDQ only) or `"uncertainty"` (histograms of
#'   1 - max membership probability for rows and columns).
#' @param dec Number of decimals of the block center in the distribution plot.
#' @param asp Logical; keep the aspect ratio of the data in the image plot.
#' @param grayscale Logical; gray (default) or color scale for the image plot.
#' @param ... Further graphical arguments.
#' @return Called for its side effect; returns `x` invisibly.
#' @examples
#' set.seed(1)
#' sim <- rblocknorm(60, 30, c(0.5, 0.5), c(0.3, 0.3, 0.4),
#'   meanmat = matrix(c(-2, 2, 0, 0, 2, -2), nrow = 2)
#' )
#' fit <- BPDQ(sim$data, K = 2, L = 3)
#' plot(fit, type = "blockcluster")
#' plot(fit, type = "distribution")
#' @export
plot.BPDQ <- function(x, type = c("blockcluster", "distribution", "convergence",
                                  "trace", "uncertainty"),
                      dec = 4, asp = FALSE, grayscale = TRUE, ...) {
  type <- match.arg(type)
  data <- x$data
  op <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(op))
  if (type == "blockcluster") {
    graphics::layout(matrix(1:3, nrow = 1), widths = c(6, 6, 1))
    Color <- if (grayscale) grDevices::gray((0:256) / 256) else
      grDevices::hcl.colors(256, "YlOrRd", rev = TRUE)
    lev <- seq(min(data), max(data), length.out = length(Color))
    img <- function(m, main) {
      graphics::par(mar = c(1, 1, 2, 1))
      if (asp) graphics::image(t(m), col = Color, axes = FALSE, asp = nrow(m) / ncol(m))
      else graphics::image(t(m), col = Color, axes = FALSE)
      graphics::title(main)
    }
    img(data, "Original data")
    img(data[order(x$row_mem), order(x$col_mem)], "Block-clustered data")
    rc <- cumsum(tabulate(x$row_mem, x$K)) / nrow(data)
    cc <- cumsum(tabulate(x$col_mem, x$L)) / ncol(data)
    graphics::abline(h = rc[-x$K], col = "blue", lwd = 2)
    graphics::abline(v = cc[-x$L], col = "blue", lwd = 2)
    graphics::par(mar = c(1, 2, 2, 1))
    graphics::image(1, lev, matrix(lev, nrow = 1), col = Color, xaxt = "n", xlab = "", ylab = "")
    graphics::title("Scale")
  } else if (type == "distribution") {
    graphics::par(mfrow = c(x$K, x$L), mar = c(4, 4, 2, 1), oma = c(0, 0, 2, 0))
    for (k in seq_len(x$K)) for (l in seq_len(x$L)) {
      b <- as.vector(data[x$row_mem == k, x$col_mem == l])
      if (length(b) == 0) {
        graphics::plot.new()
        next
      }
      graphics::hist(b, prob = TRUE, col = "lightblue",
                     xlab = sprintf("Block (%d, %d)", k, l), ylab = "Density",
                     main = paste("Block center:", round(x$params$mu[k, l], dec)))
    }
    graphics::mtext("Histograms of each block", outer = TRUE, cex = 1.25)
  } else if (type == "convergence") {
    graphics::plot(x$objective_trace, type = "b", pch = 20, xlab = "Iteration",
                   ylab = "Extremal function F", main = "Convergence of BPDQ", ...)
  } else if (type == "trace") {
    if (is.null(x$bayes)) stop("Trace plots need method = 'BBPDQ'.")
    mu <- x$bayes$draws$mu
    s2 <- x$bayes$draws$sigma2
    graphics::par(mfrow = c(2, 1), mar = c(4, 4, 2, 1))
    cols <- grDevices::hcl.colors(x$K * x$L, "Dark 3")
    m1 <- matrix(mu, dim(mu)[1])
    m2 <- matrix(s2, dim(s2)[1])
    graphics::matplot(m1, type = "l", lty = 1, col = cols, xlab = "Kept draw",
                      ylab = expression(mu[kl]), main = "Block means")
    graphics::matplot(m2, type = "l", lty = 1, col = cols, xlab = "Kept draw",
                      ylab = expression(sigma[kl]^2), main = "Block variances")
  } else {
    graphics::par(mfrow = c(1, 2))
    graphics::hist(1 - apply(x$row_mem_prob, 1, max), main = "Rows",
                   xlab = "1 - max membership", col = "grey80")
    graphics::hist(1 - apply(x$col_mem_prob, 1, max), main = "Columns",
                   xlab = "1 - max membership", col = "grey80")
  }
  invisible(x)
}

#' Co-clustering Adjusted Rand Index
#'
#' CARI of Robert, Vasseur and Brault (2021): the adjusted Rand index between
#' two block partitions, where the block contingency table is the Kronecker
#' product of the row and column contingency tables.
#'
#' @param row1,col1 Row and column labels of the first co-clustering.
#' @param row2,col2 Row and column labels of the second co-clustering.
#' @return The CARI value (1 for identical block partitions).
#' @references Robert, V., Vasseur, Y. and Brault, V. (2021). Comparing
#'   high-dimensional partitions with the co-clustering adjusted Rand index.
#'   \emph{Journal of Classification}, 38, 158--186.
#' @export
#' @examples
#' cari(c(1, 1, 2, 2), c(1, 2, 2), c(2, 2, 1, 1), c(1, 2, 2))
cari <- function(row1, col1, row2, col2) {
  tr <- table(row1, row2)
  tc <- table(col1, col2)
  nn <- kronecker(unclass(tr), unclass(tc))
  N <- length(row1) * length(col1)
  ch <- function(x) x * (x - 1) / 2
  sij <- sum(ch(nn))
  a <- sum(ch(rowSums(nn)))
  b <- sum(ch(colSums(nn)))
  expct <- a * b / ch(N)
  mx <- (a + b) / 2
  if (mx == expct) return(1)
  (sij - expct) / (mx - expct)
}
