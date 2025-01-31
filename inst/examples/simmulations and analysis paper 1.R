row.size <- c(0.4,0.4,0.2)
col.size <- c(0.3, 0.3, 0.4)
u=2
meanmat = matrix(c(-0.5,-u+0.5,u,u-0.5,0.5,-u,-u-0.5,u+0.5,0), nrow = 3)
diff(range(meanmat))
#sigmamat = 1
sigmamat <- matrix(1, nrow = 3, ncol = 3)
data <- rblocknorm(100, 100, row.size, col.size, meanmat, sigmamat)
X = data$data
X = std.cont(data$data)
result2 <- LBPDQ(X, K = 3, L = 3)
result1 <- PDBQ(X, K = 3, L = 3,std = FALSE)


out = DFKM_lbm(X = X, k = 3, c = 3, m = 2, l = 2, stand = 1, conv = 75, maxit = 100)
row_class = apply(out$Uopt,MARGIN = 1,FUN = which.max)
col_class = apply(out$Vopt,MARGIN = 1,FUN = which.max)
row_class; col_class




result1$center.jdf_list$KL
result1$center.jdf_list$diff
result1$center.jdf_list$jdf_itr
result1 <- LBPDQ(X, K = 3, L = 3,threshold = 2)
result1 <- LBPDQ(X, K = 3, L = 3)
plot(result1)

#################################



##rblocknorm##########################################################
u=5
sigma = 4

row.size <- c(0.4,0.4,0.2)
col.size <- c(0.3, 0.3, 0.4)

meanmat = matrix(c(-0.5,-u+0.5,u,u-0.5,0.5,-u,-u-0.5,u+0.5,0), nrow = 3)
diff(range(meanmat))

sigmamat <- matrix(sigma, nrow = 3, ncol = 3)
cari.pdq1 =c()
cari.lbm1 =c()
cari.dfkm =c()
for (d in 1:50) {
  data <- rblocknorm(100, 100, row.size, col.size, meanmat, sigmamat)
  #X = std.cont(data$data)
  X = (data$data)
  result1 <- PDBQ(X, K = 3, L = 3,threshold = 4)
  cari.pdq1[d] = bikm1::CARI(result1$row_mem,result1$col_mem,data$rowclass,data$colclass)[[1]]
  out1 = blockcluster::coclusterContinuous(as.matrix(X),nbcocluster = c(3,3),model = "pik_rhol_sigma2kl" )
  cari.lbm1[d] = bikm1::CARI(out1@rowclass,out1@colclass,data$rowclass,data$colclass)[[1]]
  out2 = DFKM_lbm(X = X, k = 3, c = 3, m = 2, l = 2, stand = 1, conv = 1, maxit = 100)
  cari.dfkm[d] = bikm1::CARI(out2$row_class,out2$col_class,data$rowclass,data$colclass)[[1]]
}
meansd(cari.pdq1)
meansd(cari.lbm1)
meansd(cari.dfkm)

###################



u=5
sigma = 4

row.size <- c(0.4,0.2,0.4)
col.size <- c(0.4, 0.6)

meanmat <- matrix(c(-0.5, -u+0.5, u,u-0.5, 0.5, -u), nrow = 3, ncol = 2)
diff(range(meanmat))

sigmamat <- matrix(sigma, nrow = 3, ncol = 2)
cari.pdq1 =c()
cari.lbm1 =c()
cari.dfkm =c()
for (d in 1:50) {
  data <- rblocknorm(100, 100, row.size, col.size, meanmat, sigmamat)
  #X = std.cont(data$data)
  X = (data$data)
  result1 <- PDBQ(X, K = 3, L = 2,threshold = 4)
  cari.pdq1[d] = bikm1::CARI(result1$row_mem,result1$col_mem,data$rowclass,data$colclass)[[1]]
  out1 = blockcluster::coclusterContinuous(as.matrix(X),nbcocluster = c(3,2),model = "pik_rhol_sigma2kl" )
  cari.lbm1[d] = bikm1::CARI(out1@rowclass,out1@colclass,data$rowclass,data$colclass)[[1]]
  out2 = DFKM_lbm(X = X, k = 3, c = 2, m = 2, l = 2, stand = 1, conv = 0.01, maxit = 100)
  cari.dfkm[d] = bikm1::CARI(out2$row_class,out2$col_class,data$rowclass,data$colclass)[[1]]
}
meansd(cari.pdq1)
meansd(cari.lbm1)
meansd(cari.dfkm)

