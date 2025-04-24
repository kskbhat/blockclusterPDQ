u=3
sigma = 1
row.size <- c(0.33,0.33,0.33)
col.size <- c(0.33, 0.33, 0.33)
meanmat = matrix(c(-0.5,-u+0.5,u,u-0.5,0.5,-u,-u-0.5,u+0.5,0), nrow = 3)
diff(range(meanmat))
sigmamat <- matrix(sigma, nrow = 3, ncol = 3)
cari.pde =c()
cari.pdqe =c()
cari.pdm =c()
cari.pdqm =c()
cari.pdn =c()
cari.pdqn =c()
cari.lbm1 =c()
cari.dfkm =c()
for (d in 1:50) {
  data <- rblocknorm(100, 100, row.size, col.size, meanmat, sigmamat)
  X = (data$data)
  resultep <- BPDQ(X, K = 3, L = 3,std = F,pdtype = "pd",threshold = 0.5)
  cari.pde[d] = bikm1::CARI(resultep$row_mem,resultep$col_mem,data$rowclass,data$colclass)[[1]]
  resulte <- BPDQ(X, K = 3, L = 3,std = F,threshold = 0.5)
  cari.pdqe[d] = bikm1::CARI(resulte$row_mem,resulte$col_mem,data$rowclass,data$colclass)[[1]]
  resultmp <- BPDQ(X, K = 3, L = 3, std = F,blockdist = "mah",threshold = 0.5,pdtype = "pd")
  cari.pdm[d] = bikm1::CARI(resultmp$row_mem,resultmp$col_mem,data$rowclass,data$colclass)[[1]]
  resultm <- BPDQ(X, K = 3, L = 3,blockdist = "mahalanobis",threshold = 0.5)
  cari.pdqm[d] = bikm1::CARI(resultm$row_mem,resultm$col_mem,data$rowclass,data$colclass)[[1]]
  resultnp <- BPDQ(X, K = 3, L = 3,blockdist = "gaussianpd",std = FALSE,pdtype = "pd")
  cari.pdn[d] = bikm1::CARI(resultnp$row_mem,resultnp$col_mem,data$rowclass,data$colclass)[[1]]
  resultn <- BPDQ(X, K = 3, L = 3,blockdist = "gaussianpd",std = FALSE)
  cari.pdqn[d] = bikm1::CARI(resultn$row_mem,resultn$col_mem,data$rowclass,data$colclass)[[1]]
  out1 = blockcluster::coclusterContinuous(as.matrix(X),nbcocluster = c(3,3),model = "pik_rhol_sigma2kl" )
  cari.lbm1[d] = bikm1::CARI(out1@rowclass,out1@colclass,data$rowclass,data$colclass)[[1]]
  out2 = DFKM_lbm(X = X, k = 3, c = 3, m = 2, l = 2, stand = 1, conv = 0.01, maxit = 100)
  cari.dfkm[d] = bikm1::CARI(out2$row_class,out2$col_class,data$rowclass,data$colclass)[[1]]
}
out = list(pde= meansd(cari.pde), pdqe= meansd(cari.pdqe),pdm= meansd(cari.pdm), pdqm= meansd(cari.pdqm),pdn= meansd(cari.pdn), pdqn= meansd(cari.pdqn), lbm = meansd(cari.lbm1), dfkm = meansd(cari.dfkm))
out
