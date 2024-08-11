# row.size <- c(0.4, 0.6)
# col.size <- c(0.3, 0.3, 0.4)
# meanmat <- matrix(c(-0, 0, 10, -10, -10, 10 ), nrow = 2)
# # meanmat <- matrix(c(-0, 0, 1, -1, -1, 1 ), nrow = 2)
# # sigmamat <- matrix(c(20, 10, 10, 20, 10, 20 ), nrow = 2)
# sigmamat <- matrix(3, nrow = 2, ncol = 3)
# data <- rblocknorm(100, 100, row.size, col.size, meanmat, sigmamat)
# print(data)
# X = data$data
# result <- LBPDQ(X, K = 2, L = 3,initialize = "lbm")#, pdtype = "pd")
# table(result$row_mem)
# table(result$col_mem)
# plot(result)
# plot(result,type = "distribution")
# result$row_mem
# result$col_mem
# result$row_mem_prob
# result$col_mem_prob
# result$center.jdf_list$center_itr
# plot(result$center.jdf_list$jdf_itr)
# plot.LBPDQ(result,type = "distribution")
#
# data("AmiardFishes")
# result <- LBPDQ(AmiardFishes, K = 5, L = 3,initialize = "pdq")#, pdtype = "pd")
# table(result$row_mem)
# table(result$col_mem)
# plot(result)
# plot(result, "distribution")
# out = blockcluster::coclusterContinuous(as.matrix(X),nbcocluster = c(2,3))
# plot(out)
# out = blockcluster::coclusterContinuous(as.matrix(AmiardFishes),nbcocluster = c(5,4))
# plot(out)
# plot(out, type = "distribution")
