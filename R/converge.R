# Convergence Checkers  ---------------------------------------------------

converged.diff <- function(itr.counter, object, object_1, object_2, threshold) {
  # diff <- sqrt(sum((object - object_1)^2))
  diff <- abs(object - object_1)
  converged_logic <- diff < threshold
  list(converged_logic = converged_logic, diff = diff)
}

# converged.aitken <- function(itr.counter, object, object_1, object_2, threshold) {
#   if (itr.counter > 3) {
#     ak <- (object - object_1) / (object_1 - object_2)
#     objectinf <- object_1 + (object - object_1) / (1 - ak)
#     converged_logic <- sqrt(sum((objectinf - object_1)^2)) < threshold
#     converged_logic
#   } else {
#     converged_logic = FALSE
#     converged_logic
#   }
# }

converged.aitken <- function(itr.counter, object, object_1, object_2, threshold) {
  if (itr.counter > 3) {
    ak <- (object - object_1) / (object_1 - object_2)
    objectinf <- object_1 + (object - object_1) / (1 - ak)
    diff = sqrt(sum((objectinf - object_1)^2))
    converged_logic <-  diff < threshold
    converged_logic
  } else {
    converged_logic = FALSE
    diff = NA
    converged_logic

  }
  list(converged_logic = converged_logic, diff = diff)
}
