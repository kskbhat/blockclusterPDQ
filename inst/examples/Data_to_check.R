row.size <- c(0.4, 0.6)
col.size <- c(0.3, 0.3, 0.4)
meanmat <- matrix(c(-0, 0, 10, -10, -10, 10 ), nrow = 2)
# meanmat <- matrix(c(-0, 0, 1, -1, -1, 1 ), nrow = 2)
#sigmamat <- matrix(c(20, 10, 10, 20, 10, 20 ), nrow = 2)
sigmamat <- matrix(c(4, 3, 2, 2, 3, 5), nrow = 2, ncol = 3)
sigmamat <- matrix(c(6), nrow = 2, ncol = 3)
data <- rblocknorm(100, 100, row.size, col.size, meanmat, sigmamat)
X = data$data
X= std.cont(data$data)
load("R:/My Drive/Article 2/data/gaussiandata.rda")
# X=scale(gaussiandata)
X=gaussiandata
result <- LBPDQ(X, K = 2, L = 3,initialize = "lbm")
result <- LBPDQ(X, K = 2, L = 3,initialize = "lbm", threshold = 10)
Y= stddata.cont(X)
result <- LBPDQ(Y, K = 2, L = 3,initialize = "lbm")
result$center.jdf_list$KL
result$center.jdf_list$diff
result$center.jdf_list$jdf_itr
round(result$center.jdf_list$jdf_itr)
result$center.jdf_list$center_itr

result <- LBPDQ(X, K = 2, L = 3,initialize = "lbm")

#result <- LBPDQ(X, K = 2, L = 3,initialize = "lbm",assign = "classify",convergeusing = "center")

table(result$row_mem)
table(result$col_mem)
result$iterations
result$converged
result$center.jdf_list$center_itr
result$center.jdf_list$diff
plot.LBPDQ(result,grayscale = FALSE)
plot(result,type = "distribution")

plot(out,type = "distribution")
sil.obj1r1 =blockclusterPDQ::sil.obj(result$row_mem_prob)
sil.obj1r1$widths
ppsilh(sil.obj1r1)
sil.obj1c1 =blockclusterPDQ::sil.obj(result$col_mem_prob)
ppsilh(sil.obj1c1)

out = blockcluster::coclusterContinuous(as.matrix(X),nbcocluster = c(2,3) )
sil.obj1r2 =blockclusterPDQ::sil.obj(out@rowposteriorprob)
ppsilh(sil.obj1r2)
sil.obj1c2 =blockclusterPDQ::sil.obj(out@colposteriorprob)
ppsilh(sil.obj1c2)


library(bikm1)
bikm1::CARI(result$row_mem,result$col_mem,data$rowclass,data$colclass)

result$row_mem
result$col_mem
result$row_mem_prob
result$col_mem_prob
result$center.jdf_list$center_itr
plot(result$center.jdf_list$jdf_itr)
plot.LBPDQ(result,type = "distribution")




row.size <- c(0.3, 0.3, 0.4)
col.size <- c(0.25, 0.25, 0.25, 0.25)
meanmat <- matrix(c(-5,  0,  5, -5,
                    5, -5,  0,  5,
                    -10, 10, -10, 10), nrow = 3, byrow = TRUE)


# meanmat <- matrix(c(-0, 0, 1, -1, -1, 1 ), nrow = 2)
# sigmamat <- matrix(c(20, 10, 10, 20, 10, 20 ), nrow = 2)
sigmamat <- matrix(c(1,2), nrow = 3, ncol = 4)
data <- rblocknorm(1000, 100, row.size, col.size, meanmat, sigmamat)
X = data$data
data$colclass
result <- LBPDQ(X, K = 3, L = 4,initialize = "lbm")#, pdtype = "pd")
table(result$row_mem)
table(result$col_mem)
result$iterations
result$center.jdf_list$center_itr
plot(result)
plot.LBPDQ(result,grayscale = FALSE)
plot(result,type = "distribution")

library(bikm1)
bikm1::CARI(result$row_mem,result$col_mem,data$rowclass,data$colclass)















EVMaker.Data.India.2015.2024 <- read.csv("C:/Users/Gubbi/Downloads/EVMaker Data India 2015-2024.csv")
View(EVMaker.Data.India.2015.2024[,-1])
result <- LBPDQ(EVMaker.Data.India.2015.2024[,-1], K = 2, L = 2,initialize = "lbm", iter.max = 2)#, pdtype = "pd")
table(result$row_mem)
table(result$col_mem)
result$iterations
result$center.jdf_list$center_itr

plot(result)
plot(result, "distribution")
out = blockcluster::coclusterContingency(as.matrix(EVMaker.Data.India.2015.2024[,-1]),nbcocluster = c(2,2))
out@classgamma
plot(out)

out = blockcluster::coclusterContinuous(as.matrix(AmiardFishes),nbcocluster = c(5,4))
plot(out)
plot(out, type = "distribution")

Per.Capita.GDP <- read.csv("C:/Users/Gubbi/Downloads/Per Capita GDP of All Countries 1970 to 2022.csv")
result <- LBPDQ(Per.Capita.GDP[,-1], K = 2, L = 2,initialize = "lbm", iter.max = 2)#, pdtype = "pd")
table(result$row_mem)
table(result$col_mem)
result$iterations
result$center.jdf_list$center_itr

plot(result,grayscale = FALSE)
plot(result, "distribution")
out = blockcluster::coclusterContinuous(as.matrix(Per.Capita.GDP[,-1]),nbcocluster = c(2,2))
out@rowclass
out@colclass
plot(out)


col =  gray((0:256) / 256)
image(t(as.matrix(iris[,-5])) ,axes = FALSE, xaxt = 'n', yaxt = 'n')
result <- LBPDQ(iris[,-5], K = 3, L = 3,initialize = "lbm",convergeusing = "center")#, pdtype = "pd")
table(result$row_mem)
table(result$col_mem)
result$iterations
result$center.jdf_list$center_itr
plot(result,grayscale = FALSE)
plot(result, "distribution")
plot(result)


library(cluster)
data(cluster::pluton)
?cluster::pluton
data  = pluton
str(data)
dim(data)
image(t(as.matrix(data)) ,axes = FALSE, xaxt = 'n', yaxt = 'n')
result <- LBPDQ(data, K = 3, L = 3,initialize = "lbm",convergeusing = "center")#, pdtype = "pd")
table(result$row_mem)
table(result$col_mem)
result$iterations
result$converged
result$center.jdf_list$center_itr
plot(result,grayscale = FALSE)
plot(result, "distribution")



library(cluster)
data(cluster::pluton)
?cluster::pluton
data  = pluton
str(data)
dim(data)
image(t(as.matrix(data)) ,axes = FALSE, xaxt = 'n', yaxt = 'n')
result <- LBPDQ(data, K = 2, L = 3,initialize = "lbm",convergeusing = "center")#, pdtype = "pd")
names(pluton)
result$col_mem
table(result$row_mem)
table(result$col_mem)
result$iterations
result$converged
result$center.jdf_list$center_itr
plot(result,grayscale = FALSE)
plot(result, "distribution")
#FIXME
#TODO


#Prof Cristina
library(blockcluster)
data = read.csv(choose.files(), header = TRUE)
View(data)
View(data[,-1])
?blockcluster::coclusterContingency
out=blockcluster::coclusterContingency(as.matrix(data[,-1]),nbcocluster = c(4,4) )
out@classgamma
out@colclass
strategy = coclusterStrategy( nbinititerations = 5, nbxem = 2, nbiterations_int = 2
                              , nbiterationsxem = 10, nbiterationsXEM = 100, epsilonXEM=1e-5)
out<-coclusterContingency(as.matrix(data[,-1]), nbcocluster=c(3,4))
## Summarize the output results
summary(out)
plot(out)

min_max_scaling <- function(data) {
  # Calculate min and max
  min_value <- min(data)
  max_value <- max(data)

  # Apply min-max normalization
  scaled_data <- (data - min_value) / (max_value - min_value)

  return(scaled_data)
}

# Scale down the data
scaled_data <- min_max_scaling(data)

result <- LBPDQ(data[,-1], K = 3, L = 2,initialize = "lbm",blockdist = "chisquare",iter.max = 10,threshold = 1500)

table(result$row_mem)
table(result$col_mem)
plot(result$center.jdf_list$jdf_itr)
plot(result$center.jdf_list$KL)
result$center.jdf_list$diff
plot(result)
blockclusterPDQ::AmiardFishes

result <- LBPDQ(AmiardFishes, K = 5, L = 3,initialize = "lbm", threshold = 1)
result$iterations
table(result$row_mem)
table(result$col_mem)
plot(result$center.jdf_list$jdf_itr)
plot(result$center.jdf_list$KL)
result$center.jdf_list$diff
plot(result)


# Corrected URL for the raw CSV file
url <- "https://raw.githubusercontent.com/CSSEGISandData/COVID-19/master/csse_covid_19_data/csse_covid_19_time_series/time_series_covid19_confirmed_global.csv"
# Load the CSV data into R
data <- read.csv(url,header = TRUE)
View(data)
View(data[,c(-1,-3,-4)])
result <- LBPDQ(data[,c(-1,-2,-3,-4)], K = 3, L = 2,initialize = "lbm",blockdist = "chisquare",iter.max = 10)
plot(result$center.jdf_list$jdf_itr)
plot(result$center.jdf_list$KL)
result$center.jdf_list$diff
result <- LBPDQ(data[,c(-1,-2,-3,-4)], K = 3, L = 2,initialize = "lbm",blockdist = "chisquare",threshold = 1500)
plot.LBPDQ(result,grayscale = FALSE)





row.size <- c(0.4, 0.6)
col.size <- c(0.3, 0.3, 0.4)
meanmat <- matrix(c(-0, 0, 10, -10, -10, 10 ), nrow = 2)
sigmamat <- matrix(c(4, 3, 2, 2, 3, 5), nrow = 2, ncol = 3)
data <- rblocknorm(100, 100, row.size, col.size, meanmat, sigmamat)
X = data$data
K = 2
L =3
method = "FDKM"
blockdist = "euclidean"
pdtype = "pdq"
assign = "cluster"
threshold = 0.01
iter.max = 100
convergeusing = "JDF"
convergeby = "diff"
initialize = "lbm"
row_mem = NULL
col_mem = NULL


data = as.matrix(blockclusterPDQ::AmiardFishes[-1])
result <- LBPDQ(data, K = 5, L = 3,initialize = "lbm")
result <- LBPDQ(data, K = 5, L = 3,initialize = "lbm",threshold = 4)
plot(result)
result$center.jdf_list$KL
result$center.jdf_list$diff
result$center.jdf_list$jdf_itr
round(result$center.jdf_list$jdf_itr)
result$center.jdf_list$center_itr

X = data
K = 5
L =3
method = "FDKM"
blockdist = "euclidean"
pdtype = "pdq"
assign = "cluster"
threshold = 0.01
iter.max = 100
convergeusing = "JDF"
convergeby = "diff"
initialize = "lbm"
row_mem = NULL
col_mem = NULL

?LBPDQ
#result <- LBPDQ(data, K = 5, L = 3,initialize = "random",threshold = 3)




row.size <- c(0.4,0.4,0.2)
col.size <- c(0.3, 0.3, 0.4)
u=4
meanmat = matrix(c(-0.5,-u+0.5,u,u-0.5,0.5,-u,-u-0.5,u+0.5,0), nrow = 3)
diff(range(meanmat))
#sigmamat = 1
sigmamat <- matrix(1, nrow = 3, ncol = 3)
data <- rblocknorm(100, 100, row.size, col.size, meanmat, sigmamat)
X = data$data
result1 <- LBPDQ(X, K = 3, L = 3)

cari.pdq1 =c()
cari.lbm1 =c()
cari.dfkmm = c()
for (d in 1:50) {
  data <- rblocknorm(100, 100, row.size, col.size, meanmat, sigmamat)
  X = data$data
  result1 <- LBPDQ(X, K = 3, L = 3, threshold = 0.5)
  cari.pdq1[d] = bikm1::CARI(result1$row_mem,result1$col_mem,data$rowclass,data$colclass)[[1]]
  out1 = blockcluster::coclusterContinuous(as.matrix(X),nbcocluster = c(3,3) )
  cari.lbm1[d] = bikm1::CARI(out1@rowclass,out1@colclass,data$rowclass,data$colclass)[[1]]
  out2 = DFKM_lbm(X = X, k = 3, c = 3, m = 2, l = 2, stand = 1, conv = 0.1, maxit = 100)
  cari.lbm1[d] = bikm1::CARI(out1@rowclass,out1@colclass,data$rowclass,data$colclass)[[1]]
}
summary(cari.pdq1)
summary(cari.lbm1)

result1$center.jdf_list$KL
result1$center.jdf_list$diff
result1$center.jdf_list$jdf_itr
result1 <- LBPDQ(X, K = 3, L = 3,threshold = 0.7)
plot(result1)



out = DFKM_lbm(X = X, k = 3, c = 3, m = 2, l = 2, stand = 1, conv = 75, maxit = 100)
out = DFKM_lbm(X = X, k = 3, c = 3, m = 2, l = 2, stand = 1, conv = 0.1, maxit = 100)
row_class = apply(out$Uopt,MARGIN = 1,FUN = which.max)
col_class = apply(out$Vopt,MARGIN = 1,FUN = which.max)
row_class; col_class


#sigmamat = 1 std
X = std.cont(data$data)
result1.s <- LBPDQ(X, K = 3, L = 3)
result1.s$center.jdf_list$KL
result1.s$center.jdf_list$diff
result1.s$center.jdf_list$jdf_itr
result1.s <- LBPDQ(X, K = 3, L = 3,threshold = 2)


#sigmamat = 2
sigmamat <- matrix(2, nrow = 3, ncol = 3)
data <- rblocknorm(100, 100, row.size, col.size, meanmat, sigmamat)
X = data$data
result2 <- LBPDQ(X, K = 3, L = 3)
result2$center.jdf_list$KL
result2$center.jdf_list$diff
result2$center.jdf_list$jdf_itr
result2 <- LBPDQ(X, K = 3, L = 3,threshold = 50)
plot(result2)

#sigmamat = 2 std
X = std.cont(data$data)
result2.s <- LBPDQ(X, K = 3, L = 3)
result2.s$center.jdf_list$KL
result2.s$center.jdf_list$diff
result2.s$center.jdf_list$jdf_itr
result2.s <- LBPDQ(X, K = 3, L = 3,threshold = 2)
plot(result2.s)





row.size <- c(0.4, 0.6)
col.size <- c(0.3, 0.3, 0.4)
meanmat <- matrix(c(-0, 0, 10, -10, -10, 10 ), nrow = 2)
# meanmat <- matrix(c(-0, 0, 1, -1, -1, 1 ), nrow = 2)
#sigmamat <- matrix(c(20, 10, 10, 20, 10, 20 ), nrow = 2)
sigmamat <- matrix(c(4, 3, 2, 2, 3, 5), nrow = 2, ncol = 3)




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

