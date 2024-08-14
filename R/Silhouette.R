#' Calculate Silhouette Width for Clustering
#'
#' This function calculates the silhouette width for each observation based on the clustering results.
#' The silhouette width is used to measure how similar an observation is to its own cluster compared
#' to other clusters.
#'
#' @param p A matrix where each row represents an observation and each column represents a distance
#'   to other observations. Typically, this matrix would be a membership matrix from clustering results.
#'
#' @return A list with the following components:
#' \itemize{
#'   \item \code{widths}: A data frame containing the cluster assignments, nearest neighbor, and silhouette widths.
#'   \item \code{clus.avg.widths}: A named vector of average silhouette widths for each cluster.
#'   \item \code{avg.width}: The overall average silhouette width across all observations.
#' }
#'
#' @examples
#' # Example usage:
#' library(cluster)
#' out <- fanny(iris[,-5], 3)
#' sil.obj <- sil.obj(out$membership)
#' print(sil.obj)
#'
#' @export
sil.obj <- function(p) {
  maxn <- function(n) function(x) order(x, decreasing = TRUE)[n]

  cluster <- apply(p, 1, maxn(1))
  neighbor <- apply(p, 1, maxn(2))
  sil_width <- numeric(nrow(p))  # Vector for silhouette width

  for (i in 1:nrow(p)) {
    sil_width[i] <- 1 - 2 * (p[i, neighbor[i]] / (p[i, cluster[i]] + p[i, neighbor[i]]))
  }

  widths <- data.frame(cluster = cluster, neighbor = neighbor, sil_width = sil_width)
  avg.width <- mean(sil_width, na.rm = TRUE)
  clus.avg.widths <- tapply(sil_width, cluster, mean, na.rm = TRUE)

  list(widths = widths, clus.avg.widths = clus.avg.widths, avg.width = avg.width)
}


#' Plot Silhouette Widths for Clustering
#'
#' This function creates a bar plot of the silhouette widths for each observation in the clustering results.
#' It provides a visualization of how well each observation fits into its cluster compared to other clusters.
#'
#' @param sil.obj A list returned by the \code{sil.obj} function containing silhouette widths and cluster information.
#' @param label A logical value indicating whether to label the x-axis with observation names. Defaults to FALSE.
#' @param print.summary A logical value indicating whether to print a summary of average silhouette widths for each cluster. Defaults to TRUE.
#' @param ... Additional arguments passed to \code{ggpubr::ggpar}.
#'
#' @return A ggplot2 object representing the silhouette plot.
#'
#' @examples
#' # Example usage:
#' library(cluster)
#' out <- fanny(iris[,-5], 3)
#' sil.obj <- sil.obj(out$membership)
#' p <- ppsilh(sil.obj)
#' print(p)
#'
#' @export
ppsilh <- function(sil.obj, label = FALSE, print.summary = TRUE, ...) {
  df <- as.data.frame(sil.obj$widths)

  # Order by cluster and silhouette width using dplyr
  df <- df %>%
    dplyr::arrange(cluster, dplyr::desc(sil_width)) %>%
    dplyr::mutate(name = factor(row.names(df), levels = row.names(df)),
                  cluster = factor(cluster))

  p <- ggplot2::ggplot(df, ggplot2::aes(x = name, y = sil_width, color = cluster, fill = cluster)) +
    ggplot2::geom_bar(stat = "identity") +
    ggplot2::labs(y = "Silhouette width Si", x = "",
                  title = paste0("Clusters silhouette plot",
                                 "\n Average silhouette width: ",
                                 round(mean(df$sil_width), 2))) +
    ggplot2::ylim(c(NA, 1)) +
    ggplot2::geom_hline(yintercept = mean(df$sil_width), linetype = "dashed", color = "red")

  p <- ggpubr::ggpar(p, ...)

  # Labels
  if (!label) {
    p <- p + ggplot2::theme(axis.text.x = ggplot2::element_blank(),
                            axis.ticks.x = ggplot2::element_blank())
  } else {
    p <- p + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45))
  }

  # Print summary
  if (print.summary) {
    ave <- tapply(df$sil_width, df$cluster, mean)
    n <- table(df$cluster)
    sil.sum <- data.frame(cluster = names(ave), size = n,
                          ave.sil.width = round(ave, 2))
    print(sil.sum)
  }

  p
}

# sil.obj.block = funcrion()
