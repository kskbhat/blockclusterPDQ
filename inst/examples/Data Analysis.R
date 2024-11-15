#Sim1
row.size1 <- c(0.4, 0.6)
col.size1 <- c(0.3, 0.3, 0.4)
meanmat1 <- matrix(c(-0, 0, 10, -10, -10, 10 ), nrow = 2)
sigmamat1 <- matrix(c(4, 3, 2, 2, 3, 5), nrow = 2, ncol = 3)
sigmamat2 <- matrix(c(6, 4.5, 3, 3, 4.5, 7.5), nrow = 2, ncol = 3)

simdata1 <- rblocknorm(100, 100, row.size1, col.size1, meanmat1, sigmamat1)
simdata2 <- rblocknorm(100, 100, row.size1, col.size1, meanmat1, sigmamat2)

X = simdata1$data
K = 2
L = 3
method = "FDKM"
blockdist = "mahalanobis"
pdtype = "pdq"
assign = "cluster"
threshold = 0.01
iter.max = 100
convergeusing = "JDF"
convergeby = "diff"
initialize = "lbm"
row_mem = NULL
col_mem = NULL

result1e <- LBPDQ(simdata1$data, K = 2, L = 3,initialize = "lbm",blockdist = "euclidean")
plot(result1e$center.jdf_list$jdf_itr[-1])
plot(result1e$center.jdf_list$diff)
plot(result1e$center.jdf_list$KL)

result1m <- LBPDQ(simdata1$data, K = 2, L = 3,initialize = "lbm", blockdist = "mahalanobis")
plot(result1m$center.jdf_list$jdf_itr, type = "b")
plot(result1m$center.jdf_list$KL)
round(result1m$center.jdf_list$diff)
result2.1e <- LBPDQ(simdata2$data, K = 2, L = 3,initialize = "lbm")
plot(result2.1e$center.jdf_list$jdf_itr[-1])
plot(result2.1e$center.jdf_list$KL)
result2.1e$center.jdf_list$diff

result2.2e <- LBPDQ(simdata2$data, K = 2, L = 3,initialize = "lbm",threshold = 10)
plot(result2.2e)

plot(result2.2e$center.jdf_list$jdf_itr[-1])
plot(result2.1e$center.jdf_list$KL)
result2.1e$center.jdf_list$diff
, threshold = 6
result2.1m <- LBPDQ(simdata2$data, K = 2, L = 3,initialize = "lbm", blockdist = "mahalanobis")
plot(result2.1m$center.jdf_list$jdf_itr[-1])
plot(result2.1m$center.jdf_list$KL)
result2.1m$center.jdf_list$diff
result2.1m$center.jdf_list$center_itr



result.chi1 = LBPDQ(contingencydataunknown, K = 2, L = 2,initialize = "lbm", blockdist = "chisquare", threshold = 0.2)
result.chi1$center.jdf_list$jdf_itr
result.chi1$center.jdf_list$diff
result.chi1$center.jdf_list$KL
result.chi1$params$mu_k
result.chi1$rowclust_size
result.chi1$rowclust_size
plot(result.chi1)

#Sim1
row.size2 <- c(0.59, 0.41)
col.size2 <- c(0.31, 0.69)
lambdamat1 <- matrix(c(8, 15, 13, 5), nrow = 2)

simdata3 <- rblockpois(1000, 100, row.size2, col.size2, lambdamat1)

result.chi2 = LBPDQ(simdata3$data, K = 2, L = 2,initialize = "lbm", blockdist = "chisquare", threshold = 1.5)

result.chi2$center.jdf_list$jdf_itr
result.chi2$center.jdf_list$diff
result.chi2$center.jdf_list$KL
result.chi2$params$mu_kl
plot(result.chi2,grayscale = FALSE)



# Define row and column sizes
row.size4 <- c(0.55, 0.45)
col.size4 <- c(0.25, 0.75)
lambdamat3 <- matrix(c(12, 18, 15, 7), nrow = 2)

# Generate data
simdata5 <- rblockpois(1500, 200, row.size4, col.size4, lambdamat3)

# Perform clustering
result.chi2_sim3 <- LBPDQ(simdata5$data, K = 2, L = 2, initialize = "lbm", blockdist = "chisquare", threshold = 1.5)

# Display results
result.chi2_sim3$center.jdf_list$jdf_itr
result.chi2_sim3$center.jdf_list$diff
result.chi2_sim3$center.jdf_list$KL
result.chi2_sim3$params$mu_kl
plot(result.chi2_sim3, grayscale = FALSE)


library(readxl)
owid_covid_data <- read_excel("C:/Users/m7598/Downloads/owid-covid-data.xlsx")
#View(owid_covid_data)
coviddata = owid_covid_data[,-1]

result.chi2_covid <- LBPDQ(coviddata, K = 2, L = 2, initialize = "lbm", blockdist = "chisquare", iter.max= 15)
plot(result.chi2_covid$center.jdf_list$jdf_itr)
plot(result.chi2_covid$center.jdf_list$KL)
result.chi2_covid$center.jdf_list$KL
result.chi2_covid$center.jdf_list$diff


result.chi2_covid <- LBPDQ(coviddata, K = 2, L = 2, initialize = "lbm", blockdist = "chisquare", threshold = 2500)
plot(result.chi2_covid$center.jdf_list$jdf_itr)
plot(result.chi2_covid$center.jdf_list$KL)
result.chi2_covid$center.jdf_list$KL
result.chi2_covid$center.jdf_list$diff
plot(result.chi2_covid,grayscale = FALSE)
plot(result.chi2_covid,type = "distribution")
names(coviddata[result.chi2_covid$col_mem == 2])
names(coviddata[result.chi2_covid$col_mem == 1])
names(coviddata[result.chi2_covid$col_mem == 2])
names(coviddata[result.chi2_covid$col_mem == 1])
