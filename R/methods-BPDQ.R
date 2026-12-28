.fit_label <- function(x) {
  paste0(if (inherits(x, "BBPDQ")) "Bayesian ",
         if (x$rule == "exp") "Exponential ",
         if (x$size_adjust) "Block PDQ (BPDQ)" else "Block PD (BPD)",
         " clustering, ", x$blockdist, " distance, ", x$membership, " memberships")
}

.status <- function(x) {
  sprintf("Extremal function: %.6g after %d iterations (%s)%s\n", x$objective, x$iterations,
          if (x$converged) "converged" else "not converged",
          if (x$collapsed) "\nBlock Cluster Collapse occurred" else "")
}

# Extended silhouette index of the row and column clusters from the membership
# probabilities, with the probability of the alternative class (PAC) width
# (p_own - p_other) / (p_own + p_other).
.ext_silhouette <- function(P, z, R, w) {
  pac <- function(P, z) {
    i <- cbind(seq_along(z), z)
    own <- P[i]
    P[i] <- -Inf
    other <- apply(P, 1, max)
    (own - other) / (own + other)
  }
  s <- c(row = mean(pac(P, z)), col = mean(pac(R, w)))
  c(s, extended = (nrow(P) * s[["row"]] + nrow(R) * s[["col"]]) / (nrow(P) + nrow(R)))
}

#' Print and summarize BPDQ clustering
#'
#' Methods for the objects returned by [BPDQ()]. For [BBPDQ()] see
#' [summary.BBPDQ()].
#'
#' @details
#' The summary has the extended silhouette index of Bhat Kapu and Kiruthika
#' (2025), which measures the quality of a block clustering when the true
#' clusters are not known. The silhouette width of row \eqn{i} in row cluster
#' \eqn{k} is
#' \deqn{S(x_{i\cdot}) = \frac{p_{k\cdot}(x_{i\cdot}) - \max_{a \neq k}
#'   p_{a\cdot}(x_{i\cdot})}{p_{k\cdot}(x_{i\cdot}) + \max_{a \neq k}
#'   p_{a\cdot}(x_{i\cdot})},}
#' and the width of a column is defined in the same way. The extended
#' silhouette index is the average of the mean row width and the mean column
#' width with weights \eqn{n} and \eqn{d}. A higher value indicates better
#' separated block clusters.
#'
#' @param x,object An object returned by [BPDQ()] or, for
#'   `print.summary.BPDQ()`, its summary.
#' @param digits Number of significant digits printed.
#' @param ... Not used.
#' @return `summary()` returns an object of class `"summary.BPDQ"`, which is a
#'   list with the settings, `blocks` (a data frame with the size and the
#'   parameters of every block), `silhouette` (mean row width, mean column
#'   width and extended silhouette index), `jdf` (total JDF) and
#'   `row_uncertainty` and `col_uncertainty` (one minus the largest membership
#'   probability). The `print()` methods return their argument invisibly.
#' @references
#' Bhat Kapu, S. and Kiruthika, C. (2025). Block Probabilistic Distance
#' Clustering: A Unified Framework and Evaluation. Research Square, preprint.
#' \doi{10.21203/rs.3.rs-6973596/v1}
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
print.BPDQ <- function(x, digits = 4, ...) {
  cat(.fit_label(x), "\n", sep = "")
  cat(sprintf("Data: %d rows, %d columns; K = %d, L = %d\n", nrow(x$data), ncol(x$data),
              x$K, x$L))
  cat(.status(x))
  cat("Rows in each row cluster:       ", tabulate(x$row_mem, x$K), "\n")
  cat("Columns in each column cluster: ", tabulate(x$col_mem, x$L), "\n")
  cat("Block means", if (inherits(x, "BBPDQ")) " (posterior mean)", ":\n", sep = "")
  mu <- x$params$mu
  dimnames(mu) <- list(paste("row", seq_len(x$K)), paste("col", seq_len(x$L)))
  print(mu, digits = digits)
  invisible(x)
}

#' @rdname summary.BPDQ
#' @export
summary.BPDQ <- function(object, ...) {
  K <- object$K
  L <- object$L
  blocks <- expand.grid(row_cluster = seq_len(K), col_cluster = seq_len(L))
  blocks$rows <- tabulate(object$row_mem, K)[blocks$row_cluster]
  blocks$columns <- tabulate(object$col_mem, L)[blocks$col_cluster]
  for (nm in setdiff(names(object$params), "levels")) {
    blocks[[nm]] <- as.vector(object$params[[nm]])
  }
  structure(list(
    label = .fit_label(object), status = .status(object), dims = dim(object$data),
    blocks = blocks, objective = object$objective, jdf = object$jdf,
    silhouette = .ext_silhouette(object$row_prob, object$row_mem,
                                 object$col_prob, object$col_mem),
    row_uncertainty = 1 - apply(object$row_prob, 1, max),
    col_uncertainty = 1 - apply(object$col_prob, 1, max)
  ), class = "summary.BPDQ")
}

#' @rdname summary.BPDQ
#' @export
print.summary.BPDQ <- function(x, digits = 4, ...) {
  cat(x$label, "\n", sep = "")
  cat(sprintf("Data: %d rows, %d columns\n", x$dims[1], x$dims[2]))
  cat(x$status, "\nBlocks:\n", sep = "")
  print(format(x$blocks, digits = digits), row.names = FALSE)
  if (!is.na(x$jdf)) cat(sprintf("\nTotal JDF: %.*g", digits, x$jdf))
  cat(sprintf("\nExtended silhouette index: %.4f (rows %.4f, columns %.4f)\n",
              x$silhouette[["extended"]], x$silhouette[["row"]], x$silhouette[["col"]]))
  invisible(x)
}

#' Plot BPDQ clustering
#'
#' Plots of the block clusters obtained by [BPDQ()]. For the plots of the
#' posterior draws of [BBPDQ()] see [plot.BBPDQ()].
#'
#' @param x An object returned by [BPDQ()].
#' @param type Type of plot:
#'   \describe{
#'     \item{`"blockcluster"`}{Blockcluster plot (default): the data matrix
#'       before and after arranging the rows and the columns by cluster.}
#'     \item{`"distribution"`}{Distribution plot: histogram of the entries of
#'       every block with its center.}
#'     \item{`"convergence"`}{Extremal function at every iteration.}
#'     \item{`"uncertainty"`}{Histograms of one minus the largest membership
#'       probability of the rows and of the columns.}
#'   }
#' @param grayscale Logical. If `TRUE` (default) the blockcluster plot is in
#'   gray, otherwise in color.
#' @param digits Number of decimals of the block centers in the distribution
#'   plot.
#' @param ... Further graphical parameters for the `"convergence"` plot.
#' @return `x`, invisibly. The function is called for the plot.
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
plot.BPDQ <- function(x, type = c("blockcluster", "distribution", "convergence", "uncertainty"),
                      grayscale = TRUE, digits = 2, ...) {
  type <- match.arg(type)
  op <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(op))
  switch(
    type,
    blockcluster = .plot_blockcluster(x, grayscale),
    distribution = .plot_distribution(x, digits),
    convergence = graphics::plot(
      x$objective_trace, type = "b", pch = 20, xlab = "Iteration",
      ylab = "Extremal function",
      main = "Convergence", ...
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

.plot_blockcluster <- function(x, grayscale) {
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
  img(data, "Original Data")
  img(data[order(x$row_mem), order(x$col_mem), drop = FALSE], "Blockclustered Data")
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
  graphics::mtext("Distribution of the block clusters", outer = TRUE, cex = 1.2)
}
