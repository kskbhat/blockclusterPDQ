# Stopping criteria ----------------------------------------------------------
#
# "objective"  : relative change of the extremal function F
#                |F_t - F_{t-1}| <= eps * |F_{t-1}|
#                (the "Likelihood" rule of blockcluster, applied to F)
# "jdf"        : the same relative rule applied to the summed JDF
# "parameter"  : relative change of the block centers
#                sum|mu_t - mu_{t-1}| <= eps * sum|mu_{t-1}|
#                (the "Parameter" rule of blockcluster, made safe for mu near 0)
# "membership" : max change of any row or column membership <= eps
# "aitken"     : Aitken acceleration of F; stops when the extrapolated limit
#                is within eps * |F_t| of the current value (Bohning et al., 1994)

.stop_choices <- c("objective", "jdf", "parameter", "membership", "aitken")

.criterion_value <- function(st, ctrl) {
  switch(ctrl$stopcriteria,
         jdf = .jdf(st$D, st$qr, st$qc),
         .objective(st$D, st$pr, st$pc, st$qr, st$qc))
}

.rel <- function(a, b) abs(a - b) / max(abs(b), .Machine$double.eps)

.stop_rule <- function(rule, crit, st, prev, eps) {
  t <- length(crit)
  switch(
    rule,
    objective = , jdf = t >= 2 && .rel(crit[t], crit[t - 1]) <= eps,
    parameter = {
      sum(abs(st$theta$mu - prev$theta$mu)) <=
        eps * max(sum(abs(prev$theta$mu)), .Machine$double.eps)
    },
    membership = max(abs(st$pr - prev$pr), abs(st$pc - prev$pc)) <= eps,
    aitken = {
      if (t < 3) return(FALSE)
      den <- crit[t - 1] - crit[t - 2]
      if (abs(den) < .Machine$double.eps) return(TRUE)
      a <- (crit[t] - crit[t - 1]) / den
      if (!is.finite(a) || a >= 1 || a <= -1) return(FALSE)
      f_inf <- crit[t - 1] + (crit[t] - crit[t - 1]) / (1 - a)
      .rel(f_inf, crit[t]) <= eps
    },
    stop("Unknown stopping criterion: ", rule)
  )
}
