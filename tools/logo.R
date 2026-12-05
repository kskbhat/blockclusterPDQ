# Hex logo for blockclusterPDQ, styled after the Silhouette package logo.
# Run from the package root: Rscript tools/logo.R

library(grid)

hex_xy <- function(r = 1) {
  a <- pi / 2 + (0:5) * pi / 3
  list(x = r * cos(a), y = r * sin(a))
}

block_image <- function() {
  set.seed(7)
  row_h <- c(0.40, 0.25, 0.35)
  col_w <- c(0.30, 0.40, 0.30)
  hue <- c("#FF6B6B", "#00A65A", "#5B8DEF")
  shade <- matrix(c(1.00, 0.55, 0.25,
                    0.35, 1.00, 0.60,
                    0.70, 0.30, 1.00), 3, byrow = TRUE)
  nr <- 18
  nc <- 18
  ry <- cumsum(c(0, row_h))
  cx <- cumsum(c(0, col_w))
  for (k in 1:3) {
    for (l in 1:3) {
      ni <- max(2, round(nr * row_h[k]))
      nj <- max(2, round(nc * col_w[l]))
      for (i in seq_len(ni)) {
        for (j in seq_len(nj)) {
          a <- min(1, max(0.15, shade[k, l] + rnorm(1, 0, 0.08)))
          grid.rect(
            x = cx[l] + (j - 0.5) * col_w[l] / nj,
            y = 1 - ry[k] - (i - 0.5) * row_h[k] / ni,
            width = col_w[l] / nj, height = row_h[k] / ni,
            gp = gpar(fill = adjustcolor(hue[l], alpha.f = a), col = "white", lwd = 0.6)
          )
        }
      }
    }
  }
  for (b in cx[2:3]) grid.lines(c(b, b), c(0, 1), gp = gpar(col = "white", lwd = 5))
  for (b in ry[2:3]) grid.lines(c(0, 1), 1 - c(b, b), gp = gpar(col = "white", lwd = 5))
}

draw_logo <- function(file = "man/figures/logo.png", width = 1040) {
  height <- round(width * 2 / sqrt(3))
  png(file, width = width, height = height, bg = "transparent", res = 300)
  grid.newpage()
  pushViewport(viewport(xscale = c(-sqrt(3) / 2, sqrt(3) / 2) * 1.05,
                        yscale = c(-1, 1) * 1.05))
  h <- hex_xy(1)
  grid.polygon(h$x, h$y, default.units = "native",
               gp = gpar(fill = "white", col = "#007ACC", lwd = 9))
  grid.text("blockclusterPDQ", x = 0, y = 0.56, default.units = "native",
            gp = gpar(col = "#005F9E", fontsize = 16, fontface = "bold"))
  pushViewport(viewport(x = unit(0, "native"), y = unit(-0.10, "native"),
                        width = unit(1.30, "native"), height = unit(1.02, "native")))
  block_image()
  popViewport(2)
  invisible(dev.off())
}

draw_logo()
