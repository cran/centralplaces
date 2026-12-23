test_that("power-law fit by hand and against ks.test()", {
  # x = 1, 2, 4, 8 above xmin = 1: sum of log ratios = 6 log 2, so alpha = 1 + 4 / (6 log 2)
  p <- power_law_tail(c(1, 2, 4, 8), xmin = 1)
  expect_s3_class(p, "cp_power_law")
  expect_equal(p$alpha, 1 + 4 / (6 * log(2)))
  expect_equal(p$se, (p$alpha - 1) / 2)
  expect_equal(p$tail_index, p$alpha - 1)
  # fitted P = 0, 0.487, 0.736, 0.865 against the steps 1/4, 2/4, 3/4, 1: the largest gap is 1/4 at x = 1
  expect_equal(p$ks, 0.25)
  expect_null(p$scan)
  expect_equal(nrow(as.data.frame(p)), 1L)
  # the distance is the Kolmogorov-Smirnov statistic of the fitted law
  set.seed(4)
  y <- 50 * runif(40)^(-1 / 1.3)
  p <- power_law_tail(y, xmin = 50)
  ks <- suppressWarnings(stats::ks.test(y[y >= 50], function(q) 1 - (q / 50)^(1 - p$alpha))$statistic)
  expect_equal(p$ks, unname(ks))
  expect_output(print(p), "tail index")
})

test_that("planted exponents and the start of the tail are recovered", {
  set.seed(1)
  p <- power_law_tail(runif(5000)^(-1 / 1.5), xmin = 1)
  expect_lt(abs(p$alpha - 2.5), 3 * p$se)
  # log-uniform body below 100, power-law tail above it
  set.seed(2)
  x <- c(exp(runif(2000, log(5), log(100))), 100 * runif(1000)^(-1 / 1.5))
  p <- power_law_tail(x)
  expect_gt(p$xmin, 60)
  expect_lt(p$xmin, 170)
  expect_lt(abs(p$alpha - 2.5), 3 * p$se)
  expect_equal(p$ks, min(p$scan$ks))
  expect_equal(as.data.frame(p), p$scan)
  expect_true(all(p$scan$n_tail >= 10))
})

test_that("the tail index matches the Hill estimate and the rank-size exponent's meaning", {
  set.seed(2)
  w <- 1000 * runif(300)^(-1 / 1.2)
  h <- hill_alpha(w, 40)
  p <- power_law_tail(w, xmin = h$threshold)
  # the tail is the 40 largest sizes and the threshold, which adds 0 to the sum
  expect_equal(p$n_tail, 41L)
  expect_equal(p$tail_index, 41 / 40 * h$alpha)
  # exact Zipf sizes: rank-size exponent 1 and density exponent about 2
  zipf <- 1e6 / (1:2000)
  expect_equal(rank_size(zipf, shift = 0)$alpha, 1)
  expect_lt(abs(power_law_tail(zipf, xmin = zipf[200])$alpha - 2), 0.03)
})

test_that("the bootstrap p-value keeps a power law and rejects the demo tiers", {
  set.seed(9)
  pa <- 1000 * runif(300)^(-1 / 1.5)
  set.seed(5)
  state <- .Random.seed
  b <- power_law_tail(pa, n_boot = 60, seed = 1)
  expect_identical(.Random.seed, state)
  expect_identical(b, power_law_tail(pa, n_boot = 60, seed = 1))
  expect_gt(b$p_value, 0.1)
  expect_equal(b$n_valid, 60L)
  # the demo populations are a mixture of log-normal tiers
  d <- power_law_tail(demo_region()$settlements$population, n_boot = 60, seed = 1)
  expect_lt(d$p_value, 0.1)
  expect_output(print(d), "bootstrap p-value")
  # with a given xmin the bootstrap keeps it
  g <- power_law_tail(pa, xmin = 1000, n_boot = 30, seed = 2)
  expect_true(g$p_value >= 0 && g$p_value <= 1)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_invisible(plot(d))
  expect_invisible(plot(d, col = "blue", main = "Demo region"))
  # tied sizes share one point of the distribution plot
  expect_invisible(plot(power_law_tail(c(rep(5, 3), 1:30), xmin = 2)))
})

test_that("power-law inputs are checked", {
  expect_error(power_law_tail("a"), "numeric")
  expect_error(power_law_tail(c(1, -2, 3)), ">= 0")
  expect_error(power_law_tail(c(5, 5, 5), xmin = 5), "two different sizes")
  expect_error(power_law_tail(1:5), "min_tail")
  expect_error(power_law_tail(1:50, xmin = 0), "positive")
  expect_error(power_law_tail(1:50, n_boot = -1), "'n_boot'")
  expect_error(power_law_tail(1:50, min_tail = 1), "'min_tail'")
  expect_error(power_law_tail(1:50, seed = 0.5), "'seed'")
  # zero and missing sizes are left out
  expect_equal(power_law_tail(c(0, NA, 1, 2, 4, 8), xmin = 1)$n, 4L)
})
