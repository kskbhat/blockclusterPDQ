test_that("print, summary and plot work for both fits", {
  sim <- sim_easy()
  set.seed(1)
  fit <- BPDQ(sim$data, 2, 3, nstart = 2)
  bfit <- BBPDQ(sim$data, 2, 3, ndraws = 100, nstart = 2)
  pdf(NULL)
  on.exit(dev.off())
  for (f in list(fit, bfit)) {
    expect_output(print(f), "clustering")
    s <- summary(f)
    expect_s3_class(s, "summary.BPDQ")
    expect_output(print(s), "Blocks")
    for (tp in c("blocks", "distribution", "convergence", "uncertainty")) {
      expect_invisible(plot(f, type = tp))
    }
  }
  expect_output(print(summary(bfit)), "Posterior summary")
  expect_invisible(plot(bfit, type = "trace"))
  expect_error(plot(fit, type = "trace"), "BBPDQ")
})

test_that("cari behaves as an adjusted Rand index", {
  r <- c(1, 1, 2, 2, 3)
  cc <- c(1, 2, 2, 1)
  expect_equal(cari(r, cc, r, cc), 1)
  expect_equal(cari(r, cc, c(3, 3, 1, 1, 2), c(2, 1, 1, 2)), 1)
  expect_lt(cari(r, cc, c(1, 2, 1, 2, 1), c(1, 1, 2, 2)), 1)
  expect_error(cari(r, cc, r[-1], cc), "lengths")
})

test_that("simulators return data and classes of the right size", {
  set.seed(1)
  s <- rblocknorm(30, 20, c(0.5, 0.5), c(0.5, 0.5), matrix(0, 2, 2))
  expect_equal(dim(s$data), c(30, 20))
  expect_length(s$rowclass, 30)
  expect_output(print(s), "30 x 20")
  p <- rblockpois(30, 20, c(0.5, 0.5), c(0.5, 0.5), matrix(2, 2, 2))
  expect_true(all(p$data >= 0 & p$data == round(p$data)))
  expect_error(rblocknorm(10, 10, c(0.5, 0.5), c(1), matrix(0, 2, 2)), "Block parameter")
})
