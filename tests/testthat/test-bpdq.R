test_that("BPDQ recovers easy blocks with each continuous distance", {
  sim <- sim_easy()
  for (bd in c("sqeuclidean", "sqmahalanobis", "gaussianpd", "tpd")) {
    fit <- BPDQ(sim$data, 2, 3, blockdist = bd, assign = "classify", strategy = fast())
    expect_s3_class(fit, "BPDQ")
    expect_gt(cari(sim$rowclass, sim$colclass, fit$row_mem, fit$col_mem), 0.9)
    expect_equal(sum(fit$rowclust_size), 60)
  }
})

test_that("inputs are validated", {
  sim <- sim_easy()
  expect_error(BPDQ(sim$data, 1, 2), "K must")
  expect_error(BPDQ(sim$data, 2, 40), "L must")
  expect_error(BPDQ(sim$data, 2, 2, blockdist = "chisquare"), "counts")
  expect_error(BPDQ(sim$data, 2, 2, strategy = bpdq_strategy(init = "input")), "row_mem")
})

test_that("chisquare runs on counts and deprecated arguments still work", {
  set.seed(3)
  sim <- rblockpois(50, 30, c(0.5, 0.5), c(0.5, 0.5), matrix(c(1, 8, 8, 1), 2))
  fit <- BPDQ(sim$data, 2, 2, blockdist = "chisquare", assign = "classify",
              strategy = fast())
  expect_gt(cari(sim$rowclass, sim$colclass, fit$row_mem, fit$col_mem), 0.9)
  fit2 <- BPDQ(sim$data, 2, 2, blockdist = "chisquare", assign = "classify",
               strategy = bpdq_strategy(nbtry = 1, nbxem = 2, nbiter_XEM = 30,
                                        eps_XEM = 1e-6, stopcriteria = "aitken"))
  expect_equal(fit2$settings$stopcriteria, "aitken")
  expect_lte(fit2$iterations, 30 + 50)
})

test_that("input initialization is respected", {
  sim <- sim_easy()
  pr <- diag(2)[sim$rowclass, ]
  pc <- diag(3)[sim$colclass, ]
  fit <- BPDQ(sim$data, 2, 3, blockdist = "gaussianpd", assign = "classify",
              row_mem = pr, col_mem = pc)
  expect_equal(fit$settings$strategy$init, "input")
  expect_equal(cari(sim$rowclass, sim$colclass, fit$row_mem, fit$col_mem), 1)
})

test_that("summary, print and plots run", {
  sim <- sim_easy()
  fit <- BPDQ(sim$data, 2, 3, blockdist = "gaussianpd", assign = "classify", strategy = fast())
  expect_output(print(fit), "Block")
  expect_output(print(summary(fit)), "Blocks")
  pdf(NULL)
  on.exit(dev.off())
  for (tp in c("blockcluster", "distribution", "convergence", "uncertainty")) {
    expect_invisible(plot(fit, type = tp))
  }
})
