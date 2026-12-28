# Input checks for BPDQ() and BBPDQ() ----------------------------------------------

.prepare <- function(X, set, std, row_mem, col_mem, row_labels, col_labels) {
  if (set$blockdist %in% .categorical) {
    codes <- .as_codes(X)
    X <- codes$X
    set$levels <- codes$levels
    std <- FALSE
  }
  X <- as.matrix(X)
  if (!is.numeric(X)) stop("X must be numeric.")
  storage.mode(X) <- "double"
  if (any(!is.finite(X))) stop("X contains missing or infinite values.")
  .check_clusters(set$K, "K", nrow(X))
  .check_clusters(set$L, "L", ncol(X))
  .check_count(set$nstart, "nstart")
  .check_count(set$maxit, "maxit")
  if (is.null(set$tol)) {
    set$tol <- if (set$rule == "pd" && set$membership == "fuzzy") 0.5 else 0.001
  }
  .check_positive(set$tol, "tol")
  .check_positive(set$gamma, "gamma")
  if (!is.numeric(set$trust) || length(set$trust) != 1 || is.na(set$trust) ||
        set$trust < 0 || set$trust > 1) {
    stop("trust must be a number between 0 and 1.")
  }
  if (stats::sd(as.vector(X)) == 0) stop("X is constant; there is nothing to cluster.")
  original <- X
  scaling <- c(center = 0, scale = 1)
  if (isTRUE(std)) {
    scaling <- c(center = mean(X), scale = stats::sd(as.vector(X)))
    X <- (X - scaling[["center"]]) / scaling[["scale"]]
  }
  if (is.null(row_mem) != is.null(col_mem)) {
    stop("Give both row_mem and col_mem, or neither.")
  }
  z0 <- w0 <- NULL
  if (!is.null(row_mem)) {
    z0 <- .as_labels(row_mem, nrow(X), set$K, "row_mem")
    w0 <- .as_labels(col_mem, ncol(X), set$L, "col_mem")
  }
  set$rl <- .as_known(row_labels, nrow(X), set$K, "row_labels")
  set$cl <- .as_known(col_labels, ncol(X), set$L, "col_labels")
  set$vfl <- .var_floor(X)
  list(X = X, original = original, scaling = scaling, set = set, z0 = z0, w0 = w0)
}

.check_clusters <- function(G, name, m) {
  ok <- is.numeric(G) && length(G) == 1 && !is.na(G) && G == round(G) && G >= 2 && G < m
  if (!ok) stop(sprintf("%s must be a whole number with 2 <= %s < %d.", name, name, m))
}

.check_count <- function(x, name) {
  if (!is.numeric(x) || length(x) != 1 || is.na(x) || x < 1 || x != round(x)) {
    stop(name, " must be a positive whole number.")
  }
}

.check_positive <- function(x, name) {
  if (!is.numeric(x) || length(x) != 1 || !is.finite(x) || x <= 0) {
    stop(name, " must be a positive number.")
  }
}

# Starting partition given as labels or as a membership matrix.
.as_labels <- function(m, size, G, name) {
  if (is.matrix(m)) {
    if (!all(dim(m) == c(size, G))) stop(sprintf("%s must be a %d x %d matrix.", name, size, G))
    return(.labels(m))
  }
  lab <- as.integer(m)
  if (length(lab) != size || anyNA(lab) || any(lab < 1 | lab > G)) {
    stop(sprintf("%s must hold %d labels between 1 and %d.", name, size, G))
  }
  lab
}

# Known clusters: whole numbers 1 to G or a factor, NA for unknown. NULL when
# none is known.
.as_known <- function(lab, size, G, name) {
  if (is.null(lab) || all(is.na(lab))) return(NULL)
  if (is.factor(lab)) lab <- as.integer(lab)
  if (!is.numeric(lab)) stop(name, " must be numeric labels or a factor.")
  if (length(lab) != size) stop(sprintf("%s must have length %d (NA for unknown).", name, size))
  k <- lab[!is.na(lab)]
  if (any(k != round(k) | k < 1 | k > G)) {
    stop(sprintf("%s must be whole numbers from 1 to %d, or NA.", name, G))
  }
  as.integer(lab)
}

# Category codes 1, ..., m for the binomial distance. Factor or character
# columns share one set of levels, in the order of the first factor column.
.as_codes <- function(X) {
  if (is.factor(X)) X <- data.frame(X)
  if (is.character(X)) X <- as.data.frame(X)
  if (is.data.frame(X) && !all(vapply(X, is.numeric, logical(1)))) {
    isf <- vapply(X, is.factor, logical(1))
    chr <- lapply(X, as.character)
    lev <- if (any(isf)) levels(X[[which(isf)[1]]])
    lev <- c(lev, setdiff(sort(unique(unlist(chr))), lev))
    codes <- matrix(match(unlist(chr), lev), nrow(X), dimnames = list(NULL, names(X)))
    if (anyNA(codes)) stop("X contains missing values.")
    return(list(X = codes, levels = lev))
  }
  X <- as.matrix(X)
  if (!is.numeric(X)) stop("X must be numeric or a set of factors.")
  if (anyNA(X)) stop("X contains missing or infinite values.")
  if (any(X < 1) || any(X != round(X))) {
    stop("blockdist = \"binomial\" needs category codes 1, 2, ..., m (or factors).")
  }
  if (max(X) < 2) stop("X has a single category; there is nothing to cluster.")
  list(X = X, levels = seq_len(max(X)))
}
