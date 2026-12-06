.fit_label <- function(x) {
  paste0(if (inherits(x, "BBPDQ")) "Bayesian block " else "Block ",
         if (x$size_adjust) "PDQ" else "PD", " clustering",
         if (identical(x$rule, "exp")) " (exponential rule)" else "")
}

#' Print and summarize a block clustering
#'
#' Methods for fits from [BPDQ()]. For fits from [BBPDQ()], see
#' [summary.BBPDQ()].
#'
#' @param x,object A fit from [BPDQ()], or for `print.summary.BPDQ()`, its
#'   summary.
#' @param digits Number of significant digits in the printed tables.
#' @param ... Unused.
#' @return `summary()` returns an object of class `"summary.BPDQ"`: a list with
#'   the settings, a table of the blocks (numbers of rows and columns and the
#'   block parameters) and the membership uncertainty of every row and column
#'   (one minus the largest membership probability). The `print()` methods
#'   return their argument invisibly.
#' @seealso [plot.BPDQ()].
#' @examples
#' set.seed(1)
#' sim <- rblocknorm(60, 30, c(0.5, 0.5), c(0.3, 0.3, 0.4),
#'   meanmat = matrix(c(-2, 2, 0, 0, 2, -2), nrow = 2)
#' )
#' fit <- BPDQ(sim$data, K = 2, L = 3)
#' fit
#' summary(fit)
#' @name summary.BPDQ
NULL

#' @rdname summary.BPDQ
#' @export
print.BPDQ <- function(x, ...) {
  cat(sprintf("%s, %s distance: %d x %d data, K = %d, L = %d\n",
              .fit_label(x), x$blockdist, nrow(x$data), ncol(x$data), x$K, x$L))
  cat(sprintf("Objective %.6g after %d iterations (%s)\n", x$objective, x$iterations,
              if (x$converged) "converged" else "not converged"))
  cat("Row cluster counts:   ", tabulate(x$row_mem, x$K), "\n")
  cat("Column cluster counts:", tabulate(x$col_mem, x$L), "\n")
  cat(if (inherits(x, "BBPDQ")) "Posterior mean block centers:\n" else "Block centers:\n")
  print(round(x$params$mu, 4))
  invisible(x)
}

#' @rdname summary.BPDQ
#' @export
summary.BPDQ <- function(object, ...) {
  K <- object$K
  L <- object$L
  blocks <- expand.grid(row_cluster = seq_len(K), col_cluster = seq_len(L))
  blocks$n_rows <- tabulate(object$row_mem, K)[blocks$row_cluster]
  blocks$n_cols <- tabulate(object$col_mem, L)[blocks$col_cluster]
  for (nm in names(object$params)) {
    v <- object$params[[nm]]
    if (is.matrix(v) && all(dim(v) == c(K, L))) blocks[[nm]] <- as.vector(v)
  }
  structure(list(
    label = .fit_label(object), blockdist = object$blockdist,
    dims = dim(object$data), objective = object$objective,
    iterations = object$iterations, converged = object$converged,
    blocks = blocks,
    row_uncertainty = 1 - apply(object$row_prob, 1, max),
    col_uncertainty = 1 - apply(object$col_prob, 1, max)
  ), class = "summary.BPDQ")
}

#' @rdname summary.BPDQ
#' @export
print.summary.BPDQ <- function(x, digits = 4, ...) {
  cat(sprintf("%s, %s distance, %d x %d data\n", x$label, x$blockdist,
              x$dims[1], x$dims[2]))
  cat(sprintf("Objective %.6g after %d iterations (%s)\n\n", x$objective, x$iterations,
              if (x$converged) "converged" else "not converged"))
  cat("Blocks:\n")
  print(format(x$blocks, digits = digits), row.names = FALSE)
  cat(sprintf("\nMean membership uncertainty: rows %.3f, columns %.3f\n",
              mean(x$row_uncertainty), mean(x$col_uncertainty)))
  invisible(x)
}

#' Plot a block clustering
#'
#' Plots for fits from [BPDQ()]. Fits from [BBPDQ()] have further plots of the
#' posterior draws; see [plot.BBPDQ()].
#'
#' @param x A fit from [BPDQ()].
#' @param type Type of plot:
#'   \describe{
#'     \item{`"blocks"`}{the data before and after reordering the rows and
#'       columns by cluster (default);}
#'     \item{`"distribution"`}{a histogram of the entries of every block, with
#'       its center;}
#'     \item{`"convergence"`}{the extremal function at every iteration of the
#'       selected start;}
#'     \item{`"uncertainty"`}{histograms of one minus the largest membership
#'       probability of the rows and of the columns.}
#'   }
#' @param grayscale Logical; gray (default) or color scale in the `"blocks"`
#'   plot.
#' @param digits Number of decimals of the block center in the
#'   `"distribution"` plot.
#' @param ... Further graphical arguments for the `"convergence"` plot.
#' @return Called for its side effect; returns `x` invisibly.
#' @seealso [summary.BPDQ()], [plot.BBPDQ()].
#' @examples
#' set.seed(1)
#' sim <- rblocknorm(60, 30, c(0.5, 0.5), c(0.3, 0.3, 0.4),
#'   meanmat = matrix(c(-2, 2, 0, 0, 2, -2), nrow = 2)
#' )
#' fit <- BPDQ(sim$data, K = 2, L = 3)
#' plot(fit)
#' plot(fit, type = "distribution")
#' plot(fit, type = "convergence")
#' plot(fit, type = "uncertainty")
#' @export
plot.BPDQ <- function(x, type = c("blocks", "distribution", "convergence", "uncertainty"),
                      grayscale = TRUE, digits = 2, ...) {
  type <- match.arg(type)
  op <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(op))
  switch(
    type,
    blocks = .plot_blocks(x, grayscale),
    distribution = .plot_distribution(x, digits),
    convergence = graphics::plot(
      x$objective_trace, type = "b", pch = 20, xlab = "Iteration",
      ylab = "Extremal function", main = "Convergence", ...
    ),
    uncertainty = {
      graphics::par(mfrow = c(1, 2))
      graphics::hist(1 - apply(x$row_prob, 1, max), main = "Rows",
                     xlab = "1 - largest membership probability", col = "grey80")
      graphics::hist(1 - apply(x$col_prob, 1, max), main = "Columns",
                     xlab = "1 - largest membership probability", col = "grey80")
    }
  )
  invisible(x)
}

.plot_blocks <- function(x, grayscale) {
  data <- x$data
  cols <- if (grayscale) {
    grDevices::gray((0:255) / 255)
  } else {
    grDevices::hcl.colors(256, "YlOrRd", rev = TRUE)
  }
  zlim <- range(data)
  graphics::layout(matrix(1:3, nrow = 1), widths = c(6, 6, 1))
  img <- function(m, main) {
    graphics::par(mar = c(1, 1, 2, 1))
    graphics::image(t(m[rev(seq_len(nrow(m))), , drop = FALSE]), col = cols, zlim = zlim,
                    axes = FALSE)
    graphics::title(main)
  }
  img(data, "Original data")
  img(data[order(x$row_mem), order(x$col_mem), drop = FALSE], "Reordered by cluster")
  rc <- 1 - cumsum(tabulate(x$row_mem, x$K)) / nrow(data)
  cc <- cumsum(tabulate(x$col_mem, x$L)) / ncol(data)
  graphics::abline(h = rc[-x$K], v = cc[-x$L], col = "#0054AD", lwd = 2)
  graphics::par(mar = c(1, 2, 2, 1))
  lev <- seq(zlim[1], zlim[2], length.out = length(cols))
  graphics::image(1, lev, matrix(lev, nrow = 1), col = cols, xaxt = "n",
                  xlab = "", ylab = "")
  graphics::title("Scale")
}

.plot_distribution <- function(x, digits) {
  graphics::par(mfrow = c(x$K, x$L), mar = c(4, 4, 2, 1), oma = c(0, 0, 2, 0))
  for (k in seq_len(x$K)) for (l in seq_len(x$L)) {
    b <- as.vector(x$data[x$row_mem == k, x$col_mem == l])
    if (!length(b)) {
      graphics::plot.new()
      next
    }
    if (!is.null(x$params$levels)) {
      lev <- x$params$levels
      tab <- tabulate(b, length(lev)) / length(b)
      graphics::barplot(tab, names.arg = lev, col = "lightblue", ylim = c(0, 1),
                        xlab = sprintf("Block (%d, %d)", k, l), ylab = "Proportion",
                        main = paste("Center:", round(x$params$mu[k, l], digits)))
      next
    }
    graphics::hist(b, prob = TRUE, col = "lightblue",
                   xlab = sprintf("Block (%d, %d)", k, l), ylab = "Density",
                   main = paste("Center:", round(x$params$mu[k, l], digits)))
  }
  graphics::mtext(if (is.null(x$params$levels)) "Entries of each block" else "Categories of each block",
                  outer = TRUE, cex = 1.2)
}
