sfl <- data.frame(origin = c("a", "c", "b", "a", "a", "b", "c"),
                  destination = c("b", "b", "b", "c", "c", "c", "c"),
                  sector = c("edu", "edu", "edu", "edu", "health", "health", "health"),
                  weight = c(10, 5, 7, 2, 4, 6, 1))

test_that("sector providers by hand", {
  # education: b receives from a (10) and c (5), plus 7 of its own; c receives 2 from a
  # health: c receives from a (4) and b (6), plus 1 of its own
  sec <- sector_scores(sfl, min_origins = 2)
  expect_s3_class(sec, "cp_sectors")
  expect_equal(unname(sec$degree), cbind(c(0, 2, 1), c(0, 0, 2)))
  expect_equal(unname(sec$strength), cbind(c(0, 15, 2), c(0, 0, 10)))
  expect_equal(unname(sec$provider), cbind(c(FALSE, TRUE, FALSE), c(FALSE, FALSE, TRUE)))
  expect_equal(dimnames(sec$degree), list(c("a", "b", "c"), c("edu", "health")))
  own <- sector_scores(sfl, self = TRUE)
  expect_equal(unname(own$degree[, "edu"]), c(0, 3, 1))
  expect_equal(unname(own$strength[, "health"]), c(0, 0, 11))
  long <- as.data.frame(sec)
  expect_equal(nrow(long), 6)
  expect_equal(long$served[long$id == "b" & long$sector == "edu"], 15)
  # settlements without flows, and all flows as one sector
  extra <- sector_scores(sfl, ids = c("a", "b", "c", "d"))
  expect_equal(unname(extra$strength["d", ]), c(0, 0))
  one <- sector_scores(sfl, sector = NULL)
  expect_equal(colnames(one$strength), "all")
  expect_equal(unname(one$strength[, 1]), c(0, 15, 12))
  expect_output(print(sec), "providers: edu 1, health 1")
  expect_output(print(sec), "served from other settlements: edu 17; health 10")
  expect_error(sector_scores(sfl, sector = "mode"), "Column 'mode' not found")
  expect_error(sector_scores(sfl, min_origins = -1), "min_origins")
  # 0 would make every settlement a provider
  expect_error(sector_scores(sfl, min_origins = 0), "'min_origins' must be a single number >= 1")
})

test_that("sector scores equal the sector flow matrices of the demo", {
  region <- demo_region()
  ids <- region$settlements$id
  sec <- sector_scores(region$flows, ids = ids)
  mats <- flow_matrix(region$flows, ids = ids, sector = "sector")
  for (s in names(mats)) {
    M <- mats[[s]]
    diag(M) <- 0
    expect_equal(sec$strength[, s], colSums(M))
    expect_equal(sec$degree[, s], colSums(M > 0))
  }
})

X <- cbind(edu = c(0, 10, 20, 20, 40), health = c(5, 5, 0, 0, 10))
rownames(X) <- c("a", "b", "c", "d", "e")

test_that("integrated degree: percentile, min-max and rank normalisation by hand", {
  ig <- integrated_degree(X, classes = list(method = "fixed", breaks = c(0, 0.5, 1)))
  expect_s3_class(ig, "cp_integrated")
  # education providers b, c, d, e: shares of providers with a score <= x: 1/4, 3/4, 3/4, 1
  # health providers a, b, e: 2/3, 2/3, 1
  expect_equal(unname(ig$normalised[, "edu"]), c(0, 1 / 4, 3 / 4, 3 / 4, 1))
  expect_equal(unname(ig$normalised[, "health"]), c(2 / 3, 2 / 3, 0, 0, 1))
  expect_equal(ig$table$score, c(1 / 3, 1 / 8 + 1 / 3, 3 / 8, 3 / 8, 1))
  expect_equal(ig$table$level, c(2, 2, 2, 2, 1))
  expect_equal(ig$table$n_sectors, c(1L, 2L, 1L, 1L, 2L))
  # identical sector scores give identical integrated scores; non-providers get 0
  expect_equal(ig$table$score[3], ig$table$score[4])
  expect_equal(ig$normalised["a", "edu"], 0)
  mm <- integrated_degree(X, method = "minmax", classes = list(k = 2))
  expect_equal(unname(mm$normalised[, "edu"]), c(0, 0.25, 0.5, 0.5, 1))
  expect_equal(unname(mm$normalised[, "health"]), c(0.5, 0.5, 0, 0, 1))
  rk <- integrated_degree(X, method = "rank", classes = list(k = 2))
  expect_equal(unname(rk$normalised[, "edu"]), c(0, 1, 2.5, 2.5, 4) / 4)
  expect_equal(unname(rk$normalised[, "health"]), c(1.5, 1.5, 0, 0, 3) / 3)
  expect_output(print(ig), "percentile normalisation")
  expect_equal(as.data.frame(ig), ig$table)
})

test_that("weights are normalised and matched by name; providers can be given", {
  w1 <- integrated_degree(X, weights = c(edu = 3, health = 1))
  w2 <- integrated_degree(X, weights = c(health = 1, edu = 3))
  expect_equal(unname(w1$weights), c(0.75, 0.25))
  expect_equal(w1$table$score, w2$table$score)
  expect_equal(integrated_degree(X, weights = c(2, 2))$table$score, integrated_degree(X)$table$score)
  expect_equal(sum(w1$weights), 1)
  # a settlement may be declared a provider although it received nobody
  prov <- X > 0
  prov["a", "edu"] <- TRUE
  p <- integrated_degree(X, providers = prov)
  expect_equal(unname(p$normalised[, "edu"]), c(1, 2, 4, 4, 5) / 5)
  expect_error(integrated_degree(X, weights = c(-1, 1)), "weights")
  # a misspelt sector name is an error, not a silent match by position
  expect_error(integrated_degree(X, weights = c(edu = 3, helth = 1)),
               "'weights' is named but has no value for: health")
  expect_error(integrated_degree(X, weights = c(1, 2, 3)), "one value per sector")
  # named providers are put in the order of the scores; unnamed ones are taken in order
  shuffled <- prov[c(5, 3, 1, 2, 4), 2:1]
  expect_equal(integrated_degree(X, providers = shuffled)$normalised, p$normalised)
  expect_equal(integrated_degree(X, providers = unname(prov))$normalised, p$normalised)
  wrong <- prov
  rownames(wrong)[1] <- "z"
  expect_error(integrated_degree(X, providers = wrong), "row names of 'providers' are not the settlement ids")
  wrong <- prov
  colnames(wrong) <- c("edu", "trade")
  expect_error(integrated_degree(X, providers = wrong), "column names of 'providers' are not the sectors")
  expect_error(integrated_degree(X, providers = prov[1:2, ]), "dimensions")
  expect_error(integrated_degree(-X), ">= 0")
  expect_error(integrated_degree(X, classes = "fisher"), "list")
})

test_that("overlapping degree and participation coefficient by hand", {
  K <- rbind(c(2, 2), c(4, 0), c(1, 3), c(0, 0), c(3, 1))
  ig <- integrated_degree(X, degree = K)
  expect_equal(ig$table$overlapping, c(4, 4, 4, 0, 4))
  # M / (M - 1) (1 - sum (k / o)^2) with M = 2: 2 (1 - 1/2), 2 (1 - 1), 2 (1 - 10/16), NA, 2 (1 - 10/16)
  expect_equal(ig$table$participation, c(1, 0, 0.75, NA, 0.75))
  # a named degree matrix in another order is matched by its names
  kn <- K
  dimnames(kn) <- dimnames(X)
  expect_equal(integrated_degree(X, degree = kn[5:1, 2:1])$table$participation, ig$table$participation)
  single <- integrated_degree(X[, 1, drop = FALSE], degree = K[, 1, drop = FALSE])
  expect_true(all(is.na(single$table$participation)))
  # a cp_sectors object brings its own strengths, providers and degrees
  sec <- sector_scores(demo_region()$flows)
  expect_equal(integrated_degree(sec)$table,
               integrated_degree(sec$strength, providers = sec$provider, degree = sec$degree)$table)
  expect_true(all(integrated_degree(sec)$table$participation >= 0, na.rm = TRUE))
  expect_true(all(integrated_degree(sec)$table$participation <= 1, na.rm = TRUE))
})

expand_table <- function(C) list(a = rep(row(C), C), b = rep(col(C), C))

test_that("weighted kappa equals hand-computed values", {
  expect_equal(hierarchy_agreement(c(1, 2, 3, 3), c(1, 2, 3, 3))$kappa, 1)
  expect_equal(hierarchy_agreement(c(1, 2, 3, 3), c(1, 2, 3, 3))$agreement, 1)
  # 2 x 2: p_o = 0.7, p_e = 0.5 * 0.6 + 0.5 * 0.4 = 0.5, kappa = 0.2 / 0.5
  v <- expand_table(matrix(c(20, 10, 5, 15), 2))
  ag <- hierarchy_agreement(v$a, v$b)
  expect_equal(ag$agreement, 0.7)
  expect_equal(ag$kappa, 0.4)
  expect_equal(hierarchy_agreement(v$a, v$b, "quadratic")$kappa, 0.4)
  # 3 x 3 with rows (12, 13, 15), columns (14, 12, 14), n = 40; linear weights |i - j| / 2:
  # observed disagreement 5.5 / 40, expected 722 / 1600
  C <- rbind(c(10, 2, 0), c(3, 8, 2), c(1, 2, 12))
  v <- expand_table(C)
  ag <- hierarchy_agreement(v$a, v$b)
  expect_equal(ag$kappa, 1 - (5.5 / 40) / (722 / 1600))
  expect_equal(ag$agreement, 30 / 40)
  expect_equal(unclass(ag$table), C, ignore_attr = TRUE)
  # quadratic weights (|i - j| / 2)^2: observed 3.25 / 40, expected 550 / 1600
  expect_equal(hierarchy_agreement(v$a, v$b, "quadratic")$kappa, 1 - (3.25 / 40) / (550 / 1600))
  expect_equal(ag$spearman, cor(v$a, v$b, method = "spearman"))
})

test_that("agreement handles factors, missing levels and a single level", {
  f <- factor(c("high", "mid", "low", "low"), levels = c("high", "mid", "low"))
  expect_equal(hierarchy_agreement(f, c(1, 2, 3, 3))$kappa, 1)
  ag <- hierarchy_agreement(c(1, NA, 2, 2), c(1, 1, NA, 2))
  expect_equal(ag$n, 2L)
  expect_true(is.na(hierarchy_agreement(c(1, 1), c(1, 1))$kappa))
  expect_true(is.na(hierarchy_agreement(c(1, 1, 2), c(2, 2, 2))$spearman))
  # disagreement weights rest on the level numbers: levels 1 and 3 are two steps apart
  ag <- hierarchy_agreement(c(1, 3, 1, 3), c(1, 3, 3, 1))
  expect_equal(dim(ag$table), c(2L, 2L))
  expect_equal(ag$kappa, 0)
  expect_error(hierarchy_agreement(1:3, 1:2), "same length")
  expect_error(hierarchy_agreement(c("a", "b"), 1:2), "numeric levels")
  expect_error(hierarchy_agreement(NA_real_, 1), "No pair")
})
