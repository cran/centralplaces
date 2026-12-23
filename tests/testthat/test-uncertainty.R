test_that("without randomness every settlement keeps its baseline level", {
  region <- demo_region()
  ids <- region$settlements$id
  u <- hierarchy_uncertainty(region$flows, ids = ids, n = 5, resample = "none", concentration = Inf)
  expect_s3_class(u, "cp_uncertainty")
  base <- integrated_degree(sector_scores(region$flows, ids = ids))$table
  expect_equal(u$units$baseline_score, base$score)
  expect_equal(u$units$baseline_level, base$level)
  expect_true(all(u$units$p_baseline == 1))
  expect_true(all(u$units$confidence == 1))
  expect_true(all(u$units$entropy == 0))
  expect_equal(u$units$sd_score, rep(0, length(ids)))
})

test_that("level probabilities, confidence and the random stream", {
  region <- demo_region()
  ids <- region$settlements$id
  set.seed(4)
  state <- .Random.seed
  u <- hierarchy_uncertainty(region$flows, ids = ids, n = 60, seed = 9)
  expect_identical(.Random.seed, state)
  expect_identical(u, hierarchy_uncertainty(region$flows, ids = ids, n = 60, seed = 9))
  expect_equal(unname(rowSums(u$level_prob)), rep(1, length(ids)))
  expect_true(all(u$units$confidence >= u$units$p_baseline - 1e-12))
  expect_true(all(u$units$entropy >= 0 & u$units$entropy <= 1 + 1e-12))
  expect_equal(unname(rowSums(u$weights)), rep(1, 60))
  expect_equal(u$units$modal_level, unname(max.col(u$level_prob, ties.method = "first")))
  expect_output(print(u), "60 draws")
  expect_equal(as.data.frame(u), u$units)
})

test_that("multinomial draws keep the trips of every origin and sector", {
  w <- c(10, 5, 5, 7, 3, 1)
  o <- c(1, 1, 1, 2, 2, 2)
  si <- c(1, 1, 2, 1, 1, 1)
  set.seed(2)
  W <- centralplaces:::resample_flows(w, o, si, ns = 2, n = 50, resample = "multinomial")
  grp <- paste(o, si)
  expect_equal(unname(rowsum(W, grp)), matrix(rep(c(15, 5, 11), 50), 3))
  # a single flow in its group cannot move
  expect_true(all(W[3, ] == 5))
  P <- centralplaces:::resample_flows(w, o, si, ns = 2, n = 2000, resample = "poisson")
  expect_equal(rowMeans(P), w, tolerance = 0.1)
})

test_that("more confidence in the weights gives more stable levels", {
  region <- demo_region()
  ids <- region$settlements$id
  loose <- hierarchy_uncertainty(region$flows, ids = ids, n = 100, resample = "none", concentration = 2, seed = 3)
  tight <- hierarchy_uncertainty(region$flows, ids = ids, n = 100, resample = "none", concentration = 1000,
                                 seed = 3)
  expect_gt(mean(tight$units$p_baseline), mean(loose$units$p_baseline))
  # classifying every draw anew, with labelled levels
  lab <- list(method = "fisher", k = 4, labels = c("I", "II", "III", "IV"))
  r <- hierarchy_uncertainty(region$flows, ids = ids, n = 20, classes = lab, refit = TRUE, seed = 1)
  expect_s3_class(r$units$baseline_level, "factor")
  expect_equal(colnames(r$level_prob), c("I", "II", "III", "IV"))
  # the entropy is normalised by the number of possible levels, so it stays within [0, 1]
  expect_true(all(r$units$entropy >= 0 & r$units$entropy <= 1 + 1e-12))
  expect_error(hierarchy_uncertainty(region$flows, n = 0), "'n'")
  expect_error(hierarchy_uncertainty(region$flows, concentration = -1), "concentration")
})

test_that("fractional flow weights are resampled without bias and without losing groups", {
  w <- c(0.3, 0.1, 2.6, 0.2)
  o <- c(1, 1, 2, 2)
  si <- c(1, 1, 1, 1)
  set.seed(5)
  W <- centralplaces:::resample_flows(w, o, si, ns = 2, n = 20000, resample = "multinomial")
  # every draw keeps the exact total of each group, also below one trip
  expect_equal(range(colSums(W[1:2, ])), c(0.4, 0.4))
  expect_equal(range(colSums(W[3:4, ])), c(2.8, 2.8))
  expect_equal(rowMeans(W), w, tolerance = 0.03)
  flows <- data.frame(origin = c("a", "a", "b", "b", "c"), destination = c("b", "c", "a", "c", "a"),
                      weight = c(0.3, 0.1, 2.6, 0.2, 1.5))
  expect_warning(hierarchy_uncertainty(flows, sector = NULL, n = 5, seed = 1,
                                       classes = list(method = "fixed", breaks = c(-Inf, 0.5, Inf))),
                 "not whole numbers")
  expect_no_warning(hierarchy_uncertainty(flows, sector = NULL, n = 5, seed = 1, resample = "poisson",
                                          classes = list(method = "fixed", breaks = c(-Inf, 0.5, Inf))))
  expect_error(hierarchy_uncertainty(flows, sector = NULL, n = 5, seed = 1.5), "'seed'")
})

test_that("class limits on a baseline score move half-way to the next score", {
  # two well separated groups; Fisher's limit is the largest score of the lower group
  set.seed(3)
  x <- c(rnorm(20, 0.2, 0.01), rnorm(5, 0.8, 0.01))
  brk <- attr(classify_hierarchy(x, k = 2), "breaks")
  expect_equal(brk[2], max(x[1:20]))
  lim <- centralplaces:::draw_limits(brk, x)
  expect_equal(lim[2], (max(x[1:20]) + min(x[21:25])) / 2)
  expect_equal(lim[c(1, 3)], brk[c(1, 3)])
  # small noise around the top score of the lower group: it keeps its level
  z <- max(x[1:20]) + rnorm(10000, 0, 0.005)
  expect_gt(mean(z <= lim[2]), 0.99)
  expect_lt(mean(z <= brk[2]), 0.6)
  # a limit that is no score stays where it is
  expect_equal(centralplaces:::draw_limits(c(0, 0.5, 1), x), c(0, 0.5, 1))

  # the same in hierarchy_uncertainty(): one origin serves a low and a high group in two sectors
  dest <- sprintf("d%02d", 1:10)
  flows <- data.frame(origin = "src", destination = rep(dest, 2), sector = rep(c("a", "b"), each = 10),
                      weight = c(10:14, 95:99, 14:10, 99:95))
  ids <- c("src", dest)
  cl <- list(method = "fisher", k = 2)
  u <- hierarchy_uncertainty(flows, ids = ids, n = 200, method = "minmax", classes = cl, seed = 2)
  sc <- u$units$baseline_score
  low <- u$units$baseline_level == 2
  expect_equal(u$breaks[2], (max(sc[low]) + min(sc[!low])) / 2)
  expect_true(all(u$units$p_baseline > 0.95))
  # the baseline levels do not change
  base <- integrated_degree(sector_scores(flows, ids = ids), method = "minmax", classes = cl)$table
  expect_equal(u$units$baseline_level, base$level)
})
