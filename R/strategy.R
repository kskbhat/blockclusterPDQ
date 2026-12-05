#' Estimation strategy for BPDQ
#'
#' Sets the initialization, multi-start and stopping parameters used by
#' [BPDQ()]. The design follows the `xem`/`XEM` strategy of the
#' \pkg{blockcluster} package (Bhatia, Iovleff and Govaert, 2017): `nbxem`
#' short runs (`xem`) from different initializations, a long run (`XEM`) from
#' the best short run, and the whole procedure repeated `nbtry` times, keeping
#' the best result. Initializations that give an empty row or column cluster are
#' discarded and redrawn, up to `nbinitmax` times.
#'
#' @param init Initialization of the row and column memberships:
#'   \describe{
#'   \item{`"emInit"`}{(default) a random k-means++ seeding (`K` rows and `L`
#'     columns drawn as spread-out prototypes, every row and column joining its
#'     nearest prototype) followed by
#'     `nbinit_iter` soft BPDQ sweeps, stopped early when the relative change of
#'     the block centers falls below `eps_init` (blockcluster's `emInitStep`).}
#'   \item{`"cemInit"`}{as `"emInit"` but with hard (classification)
#'     memberships during the initial sweeps (blockcluster's `cemInitStep`).}
#'   \item{`"random"`}{random fuzzy memberships only (blockcluster's
#'     `randomInit`). Rarely useful for PD-type updates, which cannot move away
#'     from the nearly equal block centers such memberships produce.}
#'   \item{`"kmeans"`}{k-means on the rows and on the columns.}
#'   \item{`"lbm"`}{posterior memberships of a Gaussian (or Poisson) latent
#'     block model fitted with \pkg{blockcluster}, if installed.}
#'   \item{`"pdq"`}{one-way PDQ clustering of rows and of columns with
#'     \pkg{FPDclustering}, if installed.}
#'   \item{`"input"`}{user-supplied `row_mem` and `col_mem` in [BPDQ()].}
#'   }
#' @param nbtry Number of tries of the whole xem/XEM strategy.
#' @param nbxem Number of short runs (initializations) per try.
#' @param nbinit_iter Maximum number of sweeps inside `"emInit"`/`"cemInit"`.
#' @param eps_init Tolerance of the initialization sweeps.
#' @param nbiter_xem Maximum iterations of each short run.
#' @param eps_xem Tolerance of each short run.
#' @param nbiter_XEM Maximum iterations of the long run.
#' @param eps_XEM Tolerance of the long run.
#' @param nbinitmax Maximum number of redraws when an initialization produces
#'   an empty row or column cluster.
#' @param stopcriteria Stopping rule: `"objective"` (relative change of the
#'   extremal function), `"jdf"` (relative change of the joint distance
#'   function), `"parameter"` (relative change of the block centers, as
#'   blockcluster's `"Parameter"`), `"membership"` (largest change of a
#'   membership probability) or `"aitken"` (Aitken-accelerated objective).
#'   `NULL` chooses from `method` in [BPDQ()]: `"jdf"` for `"PDBQJ"`,
#'   `"parameter"` for the t distance (whose degrees of freedom drift slowly,
#'   so the objective keeps changing after the partition and centers have
#'   settled) and `"objective"` otherwise.
#' @param select How the best run is chosen among starts: `"loglik"`
#'   (classification log-likelihood of the hard partition; robust to the
#'   variance inflation that can lower the extremal function of
#'   variance-based distances) or `"objective"` (smallest extremal function).
#'   `NULL` uses `"objective"` for `sqeuclidean`, `euclidean` and `chisquare`
#'   and `"loglik"` otherwise.
#' @param min_size Anti-collapse floor for PDQ cluster sizes, as a fraction of
#'   the equal size: each `q_k` is kept at least `min_size * n / K` (and each
#'   `q_l` at least `min_size * d / L`). `0` switches the floor off.
#'
#' @return An object of class `bpdq_strategy`.
#' @export
#' @examples
#' bpdq_strategy()
#' bpdq_strategy(init = "kmeans", nbxem = 10, stopcriteria = "aitken")
bpdq_strategy <- function(init = c("emInit", "cemInit", "random", "kmeans",
                                   "lbm", "pdq", "input"),
                          nbtry = 2, nbxem = 5,
                          nbinit_iter = 10, eps_init = 1e-2,
                          nbiter_xem = 50, eps_xem = 1e-4,
                          nbiter_XEM = 500, eps_XEM = 1e-6,
                          nbinitmax = 20,
                          stopcriteria = NULL,
                          select = NULL,
                          min_size = 0.25) {
  init <- match.arg(init)
  if (!is.null(stopcriteria)) stopcriteria <- match.arg(stopcriteria, .stop_choices)
  if (!is.null(select)) select <- match.arg(select, c("loglik", "objective"))
  ints <- c(nbtry = nbtry, nbxem = nbxem, nbinit_iter = nbinit_iter,
            nbiter_xem = nbiter_xem, nbiter_XEM = nbiter_XEM, nbinitmax = nbinitmax)
  if (any(!is.finite(ints)) || any(ints < 1) || any(ints != round(ints)))
    stop(
      "nbtry, nbxem, nbinit_iter, nbiter_xem, nbiter_XEM and nbinitmax ",
      "must be positive integers."
    )
  if (any(c(eps_init, eps_xem, eps_XEM) <= 0)) stop("Tolerances must be positive.")
  if (!is.numeric(min_size) || min_size < 0 || min_size >= 1)
    stop("min_size must be in [0, 1).")
  structure(list(init = init, nbtry = nbtry, nbxem = nbxem,
                 nbinit_iter = nbinit_iter, eps_init = eps_init,
                 nbiter_xem = nbiter_xem, eps_xem = eps_xem,
                 nbiter_XEM = nbiter_XEM, eps_XEM = eps_XEM,
                 nbinitmax = nbinitmax, stopcriteria = stopcriteria,
                 select = select, min_size = min_size),
            class = "bpdq_strategy")
}

#' @export
print.bpdq_strategy <- function(x, ...) {
  cat("BPDQ estimation strategy\n")
  for (nm in names(x)) {
    val <- x[[nm]]
    cat(sprintf("  %-13s %s\n", nm, if (is.null(val)) "(auto)" else format(val)))
  }
  invisible(x)
}

# Initializations ------------------------------------------------------------

.rdirichlet_rows <- function(m, G) {
  p <- matrix(stats::rexp(m * G), m, G)
  p / rowSums(p)
}

.onehot <- function(lab, G, soft = 0) {
  p <- matrix(soft / max(G - 1, 1), length(lab), G)
  p[cbind(seq_along(lab), lab)] <- 1 - soft
  p
}

.init_memberships <- function(X, K, L, ctrl, strat, row_mem, col_mem) {
  n <- nrow(X)
  d <- ncol(X)
  switch(
    strat$init,
    random = list(pr = .rdirichlet_rows(n, K), pc = .rdirichlet_rows(d, L)),
    emInit = , cemInit = list(pr = .onehot(.seed_labels(X, K), K, 0.1),
                              pc = .onehot(.seed_labels(t(X), L), L, 0.1)),
    kmeans = {
      zr <- stats::kmeans(X, K, nstart = 1, iter.max = 50)$cluster
      zc <- stats::kmeans(t(X), L, nstart = 1, iter.max = 50)$cluster
      list(pr = .onehot(zr, K, 0.1), pc = .onehot(zc, L, 0.1))
    },
    lbm = {
      if (!requireNamespace("blockcluster", quietly = TRUE))
        stop("init = 'lbm' needs the 'blockcluster' package; use init = 'emInit' instead.")
      fit <- if (ctrl$blockdist == "chisquare") {
        blockcluster::coclusterContingency(X, nbcocluster = c(K, L))
      } else {
        blockcluster::coclusterContinuous(X, nbcocluster = c(K, L))
      }
      list(pr = fit@rowposteriorprob, pc = fit@colposteriorprob)
    },
    pdq = {
      if (!requireNamespace("FPDclustering", quietly = TRUE))
        stop("init = 'pdq' needs the 'FPDclustering' package; use init = 'emInit' instead.")
      dd <- if (ctrl$blockdist == "chisquare") "chi" else "euc"
      r <- FPDclustering::PDQ(X, K, dist = dd)
      cc <- FPDclustering::PDQ(t(X), L, dist = dd)
      list(pr = r$probability, pc = cc$probability)
    },
    input = list(pr = row_mem, pc = col_mem)
  )
}

# Random seeding: G distinct rows of M are drawn as prototypes and every row
# joins its nearest prototype. Purely random fuzzy memberships give nearly
# identical block centers, a fixed point that PD updates cannot leave (the
# EM steps of blockcluster escape it because likelihood posteriors sharpen
# exponentially, PD memberships only inversely with distance).
.seed_labels <- function(M, G) {
  m <- nrow(M)
  for (a in 1:10) {
    # k-means++ seeding (Arthur and Vassilvitskii, 2007): spread-out prototypes
    idx <- sample.int(m, 1)
    dmin <- rowSums(sweep(M, 2, M[idx, ])^2)
    for (g in seq_len(G - 1)) {
      pr <- if (sum(dmin) > 0) dmin / sum(dmin) else NULL
      idx <- c(idx, sample.int(m, 1, prob = pr))
      dmin <- pmin(dmin, rowSums(sweep(M, 2, M[idx[g + 1], ])^2))
    }
    dd <- sapply(idx, function(i) rowSums(sweep(M, 2, M[i, ])^2))
    z <- max.col(-dd, "first")
    if (length(unique(z)) == G) return(z)
  }
  sample(rep_len(seq_len(G), m))
}

# One initial state, refined by the init sweeps, redrawn if degenerate.
.initial_state <- function(X, K, L, ctrl, strat, row_mem, col_mem) {
  for (attempt in seq_len(strat$nbinitmax)) {
    m <- .init_memberships(X, K, L, ctrl, strat, row_mem, col_mem)
    st <- .new_state(X, m$pr, m$pc, ctrl)
    if (strat$init %in% c("emInit", "cemInit")) {
      ictrl <- ctrl
      if (strat$init == "cemInit") ictrl$assign <- "classify"
      for (it in seq_len(strat$nbinit_iter)) {
        prev <- st
        st <- .iterate(st, X, ictrl)
        tol <- strat$eps_init * max(sum(abs(prev$theta$mu)), .Machine$double.eps)
        if (sum(abs(st$theta$mu - prev$theta$mu)) <= tol) break
      }
      if (ctrl$assign == "cluster" && strat$init == "cemInit") {
        st <- .new_state(X, st$pr, st$pc, ctrl, theta = st$theta)
      }
    }
    if (!.is_degenerate(st) || strat$init == "input") return(st)
  }
  warning("All ", strat$nbinitmax, " initializations gave an empty cluster; using the last one.")
  st
}

# Selection criteria ---------------------------------------------------------

# Classification log-likelihood of the hard partition under the block model
# matching the distance (Gaussian; homoscedastic for (sq)euclidean; Poisson for
# chisquare), including the log mixing proportions of rows and columns.
.class_loglik <- function(X, pr, pc, blockdist) {
  z <- max.col(pr, "first")
  w <- max.col(pc, "first")
  K <- ncol(pr)
  L <- ncol(pc)
  n <- nrow(X)
  d <- ncol(X)
  nk <- tabulate(z, K)
  dl <- tabulate(w, L)
  if (any(nk == 0) || any(dl == 0)) return(-Inf)
  ll <- sum(nk * log(nk / n)) + sum(dl * log(dl / d))
  if (blockdist == "chisquare") {
    for (k in seq_len(K)) for (l in seq_len(L)) {
      x <- X[z == k, w == l]
      ll <- ll + sum(stats::dpois(x, max(mean(x), 1e-8), log = TRUE))
    }
    return(ll)
  }
  vfl <- .var_floor(X)
  if (blockdist %in% c("sqeuclidean", "euclidean")) {
    ss <- 0
    for (k in seq_len(K)) for (l in seq_len(L)) {
      x <- X[z == k, w == l]
      ss <- ss + sum((x - mean(x))^2)
    }
    s2 <- max(ss / (n * d), vfl)
    return(ll - 0.5 * n * d * (log(2 * pi * s2) + 1))
  }
  for (k in seq_len(K)) for (l in seq_len(L)) {
    x <- X[z == k, w == l]
    s2 <- max(mean((x - mean(x))^2), vfl)
    ll <- ll - 0.5 * length(x) * (log(2 * pi * s2) + 1)
  }
  ll
}

.score <- function(st, X, ctrl) {
  if (.is_degenerate(st)) return(-Inf)
  if (ctrl$select == "objective") -st$objective else
    .class_loglik(X, st$pr, st$pc, ctrl$blockdist)
}

# xem / XEM strategy -----------------------------------------------------------
.fit_strategy <- function(X, K, L, ctrl, strat, row_mem, col_mem, verbose) {
  best <- NULL
  best_score <- -Inf
  history <- data.frame(try = integer(0), start = integer(0), stage = character(0),
                        iterations = integer(0), objective = numeric(0),
                        score = numeric(0), stringsAsFactors = FALSE)
  nbxem <- if (strat$init == "input") 1 else strat$nbxem
  nbtry <- if (strat$init == "input") 1 else strat$nbtry
  for (tr in seq_len(nbtry)) {
    cand <- NULL
    cand_score <- -Inf
    for (s in seq_len(nbxem)) {
      st0 <- .initial_state(X, K, L, ctrl, strat, row_mem, col_mem)
      st <- .run_bpdq(st0, X, ctrl, strat$nbiter_xem, strat$eps_xem)
      sc <- .score(st, X, ctrl)
      history[nrow(history) + 1, ] <- list(tr, s, "xem", st$iterations, st$objective, sc)
      if (is.null(cand) || sc > cand_score) {
        cand <- st
        cand_score <- sc
      }
    }
    tr_trace <- cand$objective_trace
    st <- .run_bpdq(cand, X, ctrl, strat$nbiter_XEM, strat$eps_XEM)
    st$objective_trace <- c(tr_trace, st$objective_trace)
    st$iterations <- length(st$objective_trace)
    sc <- .score(st, X, ctrl)
    history[nrow(history) + 1, ] <- list(tr, NA_integer_, "XEM", st$iterations, st$objective, sc)
    if (verbose) message(sprintf("try %d: objective = %.6g, score = %.6g, converged = %s",
                                 tr, st$objective, sc, st$converged))
    if (is.null(best) || sc > best_score) {
      best <- st
      best_score <- sc
    }
  }
  best$score <- best_score
  best$history <- history
  best
}
