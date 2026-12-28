sim_easy <- function(seed = 1) {
  set.seed(seed)
  rblocknorm(60, 40, c(0.5, 0.5), c(0.3, 0.3, 0.4),
    meanmat = matrix(c(-2, 2, 0, -2, 2, 0), nrow = 2),
    sigmamat = 0.7
  )
}

sim_binom <- function(seed = 1) {
  set.seed(seed)
  rblockbinom(80, 30, c(0.5, 0.5), c(0.5, 0.5),
    probmat = matrix(c(0.2, 0.7, 0.8, 0.4), 2), m = 5
  )
}

agree <- function(sim, fit) cari(sim$rowclass, sim$colclass, fit$row_mem, fit$col_mem)

# Order the true block parameters like the estimated clusters
match_truth <- function(sim, fit, truth) {
  major <- function(est, true, G, H) {
    vapply(seq_len(G), function(g) which.max(tabulate(true[est == g], H)), 1L)
  }
  truth[major(fit$row_mem, sim$rowclass, fit$K, nrow(truth)),
        major(fit$col_mem, sim$colclass, fit$L, ncol(truth))]
}
