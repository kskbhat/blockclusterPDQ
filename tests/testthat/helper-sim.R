sim_easy <- function(seed = 1) {
  set.seed(seed)
  rblocknorm(60, 40, c(0.5, 0.5), c(0.3, 0.3, 0.4),
    meanmat = matrix(c(-2, 2, 0, -2, 2, 0), nrow = 2),
    sigmamat = matrix(0.7, 2, 3)
  )
}

agree <- function(sim, fit) cari(sim$rowclass, sim$colclass, fit$row_mem, fit$col_mem)
