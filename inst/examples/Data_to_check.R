row.size <- c(0.4, 0.6)
col.size <- c(0.3, 0.3, 0.4)
meanmat <- matrix(c(-0, 0, 10, -10, -10, 10 ), nrow = 2)
# meanmat <- matrix(c(-0, 0, 1, -1, -1, 1 ), nrow = 2)
# sigmamat <- matrix(c(20, 10, 10, 20, 10, 20 ), nrow = 2)
sigmamat <- matrix(c(4, 3, 2, 2, 3, 5), nrow = 2, ncol = 3)
data <- rblocknorm(100, 100, row.size, col.size, meanmat, sigmamat)
X = data$data
load("R:/My Drive/Article 2/data/gaussiandata.rda")
# X=scale(gaussiandata)
X=gaussiandata
result <- LBPDQ(X, K = 2, L = 3,initialize = "lbm",convergeby = "aitken")
result <- LBPDQ(X, K = 2, L = 3,initialize = "lbm")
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
