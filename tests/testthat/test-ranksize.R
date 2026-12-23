test_that("exact Zipf sizes give alpha = 1", {
  zipf <- 1e6 / (1:1000)
  rs0 <- rank_size(zipf, shift = 0)
  # log(r) = log(1e6) - log(size): slope exactly -1, perfect fit
  expect_equal(rs0$alpha, 1)
  expect_equal(rs0$r_squared, 1)
  expect_equal(rs0$intercept, log(1e6))
  rs <- rank_size(zipf)
  expect_lt(abs(rs$alpha - 1), 0.02)
  expect_equal(rs$se, rs$alpha * sqrt(2 / 1000))
  expect_equal(rs$n, 1000L)
  expect_s3_class(rs, "cp_rank_size")
  expect_output(print(rs), "alpha = ")
})

test_that("the data used: order, ids, minimum size, zero populations", {
  pop <- c(a = 500, b = 0, c = 2000, d = 120, e = 1000, f = NA)
  rs <- rank_size(pop, shift = 0)
  expect_equal(rs$data$id, c("c", "e", "a", "d"))
  expect_equal(rs$data$rank, 1:4)
  expect_equal(as.data.frame(rs), rs$data)
  expect_equal(rank_size(pop, min_size = 400)$n, 3L)
  # invariant to the order of the settlements
  perm <- c(5, 3, 1, 6, 2, 4)
  expect_equal(rank_size(pop[perm])$alpha, rank_size(pop)$alpha)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_invisible(plot(rs))
  expect_error(rank_size(c(1, 2)), "three settlements")
  expect_error(rank_size(c(5, 5, 5)), "equal")
  expect_error(rank_size(pop, shift = 1), "below 1")
  expect_error(rank_size(c(-1, 2, 3)), ">= 0")
  expect_error(rank_size(c(Inf, 2, 3, 4)), "finite")
  expect_error(primacy(c(Inf, 2, 3)), "finite")
})

test_that("primacy indices by hand", {
  p <- c(1, 50, 100, 25, 20, 10, 5, 4, 3, 2, 1, 1)
  pr <- primacy(p)
  expect_equal(pr[["two_city"]], 2)
  expect_equal(pr[["four_city"]], 100 / 95)
  # 2 * 100 / (50 + 25 + 20 + 10 + 5 + 4 + 3 + 2 + 1 + 1)
  expect_equal(pr[["eleven_city"]], 200 / 121)
  expect_equal(unname(is.na(primacy(c(10, 5)))), c(FALSE, TRUE, TRUE))
  # Zipf: 2, 1 / (1/2 + 1/3 + 1/4) and 2 / (H(11) - 1)
  z <- primacy(1 / (1:20))
  expect_equal(unname(z), c(2, 12 / 13, 2 / (sum(1 / (1:11)) - 1)))
  expect_equal(unname(round(z, 3)), c(2, 0.923, 0.990))
})

test_that("Hill estimator: closed form on exact Pareto quantiles", {
  # sizes (n / i)^(1 / alpha): log P(i) - log P(k + 1) = log((k + 1) / i) / alpha, so
  # alpha_k = alpha / (log(k + 1) - log(k!) / k)
  n <- 500
  a <- 1.5
  size <- (n / seq_len(n))^(1 / a)
  for (k in c(1, 10, 100, 499)) {
    h <- hill_alpha(size, k)
    expect_equal(h$alpha, a / (log(k + 1) - lgamma(k + 1) / k))
    expect_equal(h$se, h$alpha / sqrt(k))
    expect_equal(h$threshold, size[k + 1])
  }
  h <- hill_alpha(size, 100)
  expect_s3_class(h, "cp_hill")
  expect_equal(nrow(h$kplot), n - 1)
  expect_equal(h$kplot$alpha[100], h$alpha)
  # invariant to the unit of size and to the order of the settlements
  expect_equal(hill_alpha(1000 * rev(size), 100)$alpha, h$alpha)
  expect_equal(as.data.frame(h), h$kplot)
  expect_output(print(h), "100 largest of 500")
})

test_that("Hill estimator on a Pareto sample, ties and input checks", {
  set.seed(6)
  size <- 1000 * runif(5000)^(-1 / 1.5)
  h <- hill_alpha(size, 500)
  expect_lt(abs(h$alpha - 1.5), 3 * h$se)
  # ties at the top: the k + 1 largest are equal
  expect_true(is.na(hill_alpha(c(5, 5, 5, 1), 2)$alpha))
  expect_equal(hill_alpha(c(5, 5, 5, 1), 3)$alpha, 1 / log(5))
  expect_error(hill_alpha(c(5, 4, 3), 3), "'k'")
  expect_error(hill_alpha(c(5, 4, 3), 0), "'k'")
  expect_error(hill_alpha(c(5, Inf, 3), 1), "finite")
  expect_error(hill_alpha(c(5, 0, NA), 1), "two settlements")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_invisible(plot(hill_alpha(demo_region()$settlements$population, 40)))
  # arguments given to plot() replace the defaults
  expect_invisible(plot(hill_alpha(demo_region()$settlements$population, 40), ylim = c(0, 3), col = "blue"))
  expect_invisible(plot(rank_size(demo_region()$settlements$population), col = "red", pch = 1))
  expect_error(plot(hill_alpha(rep(5, 10), 3)), "no finite estimate")
  # the threshold is printed with four significant digits
  expect_output(print(hill_alpha(c(123456.7, 98765.4, 54321.1), 1)), "above 98,770")
})
