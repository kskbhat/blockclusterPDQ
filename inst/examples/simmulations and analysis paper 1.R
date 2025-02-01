

##rblocknorm##########################################################
u=2
sigma = 1

row.size <- c(0.4,0.4,0.2)
col.size <- c(0.3, 0.3, 0.4)

meanmat = matrix(c(-0.5,-u+0.5,u,u-0.5,0.5,-u,-u-0.5,u+0.5,0), nrow = 3)
diff(range(meanmat))

sigmamat <- matrix(sigma, nrow = 3, ncol = 3)
cari.pdqe =c()
cari.pdqm =c()
cari.pdqms =c()
cari.lbm1 =c()
cari.dfkm =c()
for (d in 1:50) {
  data <- rblocknorm(100, 100, row.size, col.size, meanmat, sigmamat)
  #X = std.cont(data$data)
  X = (data$data)
  resulte <- PDBQ(X, K = 3, L = 3,threshold = 4)
  cari.pdqe[d] = bikm1::CARI(resulte$row_mem,resulte$col_mem,data$rowclass,data$colclass)[[1]]
  resultms <- PDBQ(X, K = 3, L = 3,threshold = 4,blockdist = "mahalanobis")
  cari.pdqms[d] = bikm1::CARI(resultms$row_mem,resultms$col_mem,data$rowclass,data$colclass)[[1]]
  resultm <- PDBQ(X, K = 3, L = 3,threshold = 4,blockdist = "mahalanobis",std = FALSE)
  cari.pdqm[d] = bikm1::CARI(resultm$row_mem,resultm$col_mem,data$rowclass,data$colclass)[[1]]
  out1 = blockcluster::coclusterContinuous(as.matrix(X),nbcocluster = c(3,3),model = "pik_rhol_sigma2kl" )
  cari.lbm1[d] = bikm1::CARI(out1@rowclass,out1@colclass,data$rowclass,data$colclass)[[1]]
  out2 = DFKM_lbm(X = X, k = 3, c = 3, m = 2, l = 2, stand = 1, conv = 1, maxit = 100)
  cari.dfkm[d] = bikm1::CARI(out2$row_class,out2$col_class,data$rowclass,data$colclass)[[1]]
}
out = list(pdqe= meansd(cari.pdqe),  pdqms = meansd(cari.pdqms) ,  pdqm = meansd(cari.pdqm) , lbm = meansd(cari.lbm1), dfkm = meansd(cari.dfkm))
out
meansd(cari.pdqe)
meansd(cari.pdqm)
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
cari.pdqe =c()
cari.pdqm =c()
cari.pdqms =c()
cari.lbm1 =c()
cari.dfkm =c()
for (d in 1:50) {
  data <- rblocknorm(100, 100, row.size, col.size, meanmat, sigmamat)
  #X = std.cont(data$data)
  X = (data$data)
  resulte <- PDBQ(X, K = 3, L = 2,threshold = 4)
  cari.pdqe[d] = bikm1::CARI(resulte$row_mem,resulte$col_mem,data$rowclass,data$colclass)[[1]]
  resultms <- PDBQ(X, K = 3, L = 2,threshold = 4,blockdist = "mahalanobis")
  cari.pdqms[d] = bikm1::CARI(resultms$row_mem,resultms$col_mem,data$rowclass,data$colclass)[[1]]
  resultm <- PDBQ(X, K = 3, L = 2,threshold = 4,blockdist = "mahalanobis", std = FALSE)
  cari.pdqm[d] = bikm1::CARI(resultm$row_mem,resultm$col_mem,data$rowclass,data$colclass)[[1]]
  out1 = blockcluster::coclusterContinuous(as.matrix(X),nbcocluster = c(3,2),model = "pik_rhol_sigma2kl" )
  cari.lbm1[d] = bikm1::CARI(out1@rowclass,out1@colclass,data$rowclass,data$colclass)[[1]]
  out2 = DFKM_lbm(X = X, k = 3, c = 2, m = 2, l = 2, stand = 1, conv = 0.01, maxit = 100)
  cari.dfkm[d] = bikm1::CARI(out2$row_class,out2$col_class,data$rowclass,data$colclass)[[1]]
}
out = list(pdqe= meansd(cari.pdqe),  pdqms = meansd(cari.pdqms) ,  pdqm = meansd(cari.pdqm) , lbm = meansd(cari.lbm1), dfkm = meansd(cari.dfkm))
out
meansd(cari.pdqe)
meansd(cari.pdqm)
meansd(cari.lbm1)
meansd(cari.dfkm)




#########################################################################

sim1 <- function(u,sigma) {
  row.size <- c(0.4,0.4,0.2)
  col.size <- c(0.3, 0.3, 0.4)

  meanmat = matrix(c(-0.5,-u+0.5,u,u-0.5,0.5,-u,-u-0.5,u+0.5,0), nrow = 3)
  diff(range(meanmat))

  sigmamat <- matrix(sigma, nrow = 3, ncol = 3)
  cari.pdqe =c()
  cari.pdqm =c()
  cari.pdqms =c()
  cari.lbm1 =c()
  cari.dfkm =c()
  for (d in 1:50) {
    data <- rblocknorm(100, 100, row.size, col.size, meanmat, sigmamat)
    #X = std.cont(data$data)
    X = (data$data)
    resulte <- PDBQ(X, K = 3, L = 3,threshold = 4)
    cari.pdqe[d] = bikm1::CARI(resulte$row_mem,resulte$col_mem,data$rowclass,data$colclass)[[1]]
    resultms <- PDBQ(X, K = 3, L = 3,threshold = 4,blockdist = "mahalanobis")
    cari.pdqms[d] = bikm1::CARI(resultms$row_mem,resultms$col_mem,data$rowclass,data$colclass)[[1]]
    resultm <- PDBQ(X, K = 3, L = 3,threshold = 4,blockdist = "mahalanobis",std = FALSE)
    cari.pdqm[d] = bikm1::CARI(resultm$row_mem,resultm$col_mem,data$rowclass,data$colclass)[[1]]
    out1 = blockcluster::coclusterContinuous(as.matrix(X),nbcocluster = c(3,3),model = "pik_rhol_sigma2kl" )
    cari.lbm1[d] = bikm1::CARI(out1@rowclass,out1@colclass,data$rowclass,data$colclass)[[1]]
    out2 = DFKM_lbm(X = X, k = 3, c = 3, m = 2, l = 2, stand = 1, conv = 1, maxit = 100)
    cari.dfkm[d] = bikm1::CARI(out2$row_class,out2$col_class,data$rowclass,data$colclass)[[1]]
  }
  out = list(pdqe= meansd(cari.pdqe),  pdqms = meansd(cari.pdqms) ,  pdqm = meansd(cari.pdqm) , lbm = meansd(cari.lbm1), dfkm = meansd(cari.dfkm))
  out
}


sim2 <- function(u,sigma) {
  row.size <- c(0.4,0.2,0.4)
  col.size <- c(0.4, 0.6)

  meanmat <- matrix(c(-0.5, -u+0.5, u,u-0.5, 0.5, -u), nrow = 3, ncol = 2)
  diff(range(meanmat))

  sigmamat <- matrix(sigma, nrow = 3, ncol = 2)
  cari.pdqe =c()
  cari.pdqm =c()
  cari.pdqms =c()
  cari.lbm1 =c()
  cari.dfkm =c()
  for (d in 1:50) {
    data <- rblocknorm(100, 100, row.size, col.size, meanmat, sigmamat)
    #X = std.cont(data$data)
    X = (data$data)
    resulte <- PDBQ(X, K = 3, L = 2,threshold = 4)
    cari.pdqe[d] = bikm1::CARI(resulte$row_mem,resulte$col_mem,data$rowclass,data$colclass)[[1]]
    resultms <- PDBQ(X, K = 3, L = 2,threshold = 4,blockdist = "mahalanobis")
    cari.pdqms[d] = bikm1::CARI(resultms$row_mem,resultms$col_mem,data$rowclass,data$colclass)[[1]]
    resultm <- PDBQ(X, K = 3, L = 2,threshold = 4,blockdist = "mahalanobis", std = FALSE)
    cari.pdqm[d] = bikm1::CARI(resultm$row_mem,resultm$col_mem,data$rowclass,data$colclass)[[1]]
    out1 = blockcluster::coclusterContinuous(as.matrix(X),nbcocluster = c(3,2),model = "pik_rhol_sigma2kl" )
    cari.lbm1[d] = bikm1::CARI(out1@rowclass,out1@colclass,data$rowclass,data$colclass)[[1]]
    out2 = DFKM_lbm(X = X, k = 3, c = 2, m = 2, l = 2, stand = 1, conv = 0.01, maxit = 100)
    cari.dfkm[d] = bikm1::CARI(out2$row_class,out2$col_class,data$rowclass,data$colclass)[[1]]
  }
  out = list(pdqe= meansd(cari.pdqe),  pdqms = meansd(cari.pdqms) ,  pdqm = meansd(cari.pdqm) , lbm = meansd(cari.lbm1), dfkm = meansd(cari.dfkm))
  out
}


out1_21 = sim1(2,1)
out1_22 = sim1(2,2)
out1_23 = sim1(2,3)
out1_24 = sim1(2,4)
out1_31 = sim1(3,1)
out1_32 = sim1(3,2)
out1_33 = sim1(3,3)
out1_34 = sim1(3,4)
out1_41 = sim1(4,1)
out1_42 = sim1(4,2)
out1_43 = sim1(4,3)
out1_44 = sim1(4,4)
out1_51 = sim1(5,1)

out1_21
out1_22
out1_23
out1_24
out1_31
out1_32
out1_33
out1_34
out1_41
out1_42
out1_43
out1_44
out1_51
out1_52
out1_53
out1_54


out2_21
out2_22
out2_23
out2_24
out2_31
out2_32
out2_33
out2_34
out2_41
out2_42
out2_43
out2_44
out2_51
out2_52
out2_53
out2_54
