s <- rbind(a = c(grocery = 4, bank = 2, hospital = 1),
           b = c(grocery = 3, bank = 1, hospital = 0),
           c = c(grocery = 1, bank = 0, hospital = 0))

test_that("location coefficients give every function 100 points", {
  cs <- centrality_scores(s)
  w <- attr(cs, "weights")
  # C_j = 100 / T_j with T_j = (8, 3, 1)
  expect_equal(unname(w), 100 / c(8, 3, 1))
  expect_equal(unname(colSums(sweep(s, 2, w, "*"))), c(100, 100, 100))
  expect_equal(sum(cs$centrality), 300)
  # a: 4 * 12.5 + 2 * 100 / 3 + 1 * 100
  expect_equal(cs$centrality[1], 50 + 200 / 3 + 100)
  expect_equal(cs$n_functions, c(3L, 2L, 1L))
  expect_equal(cs$n_outlets, c(7, 4, 1))
  expect_equal(cs$id, c("a", "b", "c"))
})

test_that("ubiquity weights and counts", {
  u <- centrality_scores(s, "ubiquity")
  # w = 100 / (3, 2, 1)
  expect_equal(u$centrality, c(100 / 3 + 50 + 100, 100 / 3 + 50, 100 / 3))
  expect_equal(centrality_scores(s, "count")$centrality, c(3, 2, 1))
  # presence only: the location coefficient becomes the ubiquity weight
  expect_equal(centrality_scores(s > 0)$centrality, u$centrality)
  # a function nobody has gets weight NA and changes nothing
  s2 <- cbind(s, theatre = 0)
  expect_true(is.na(attr(centrality_scores(s2), "weights")[["theatre"]]))
  expect_equal(centrality_scores(s2)$centrality, centrality_scores(s)$centrality)
  # each function's contributions add up to 100 on the demo too
  region <- demo_region()
  cs <- centrality_scores(region$services)
  expect_equal(sum(cs$centrality), 100 * sum(colSums(region$services) > 0))
})

test_that("a planted logistic threshold is recovered within 10 %", {
  set.seed(42)
  pop <- 10^runif(3000, 2, 5)
  # logit P(present) = 4 (log10 pop - log10 2000)
  has <- runif(3000) < plogis(4 * (log10(pop) - log10(2000)))
  ft <- function_thresholds(cbind(clinic = has), pop)
  expect_false(ft$separable)
  expect_lt(abs(ft$threshold / 2000 - 1), 0.10)
  expect_lt(abs(ft$slope - 4), 0.8)
  expect_equal(ft$threshold, 10^(-ft$intercept / ft$slope))
})

test_that("separation, absent and ubiquitous functions and the minimum", {
  pop <- c(400, 900, 1600, 2500)
  ft <- function_thresholds(cbind(bank = c(0, 0, 1, 1), shop = 1, mall = 0, odd = c(1, 1, 0, 0),
                                  mixed = c(0, 1, 0, 1)), pop)
  # perfect separation: sqrt(900 * 1600) = 1200
  expect_equal(ft$threshold[1], 1200)
  expect_true(ft$separable[1])
  expect_true(all(is.na(ft$threshold[2:4])))
  expect_match(ft$note[2], "present everywhere")
  expect_match(ft$note[3], "absent everywhere")
  expect_match(ft$note[4], "falls with population")
  expect_true(is.finite(ft$threshold[5]))
  expect_equal(ft$order[2:4], rep(NA_integer_, 3))
  expect_equal(ft$order[c(1, 5)], as.integer(rank(ft$threshold[c(1, 5)])))
  mn <- function_thresholds(cbind(bank = c(0, 0, 1, 1), mixed = c(0, 1, 0, 1)), pop, "minimum")
  expect_equal(mn$threshold, c(1600, 900))
  expect_equal(mn$separable, c(TRUE, FALSE))
  # a function in one settlement only: sqrt(1600 * 2500) = 2000, with a note
  one <- function_thresholds(cbind(mall = c(0, 0, 0, 1), bank = c(0, 0, 1, 1)), pop)
  expect_equal(one$threshold, c(2000, 1200))
  expect_match(one$note[1], "present in one settlement only")
  expect_match(one$note[1], "perfect separation")
  expect_false(grepl("one settlement", one$note[2]))
  expect_equal(function_thresholds(cbind(mall = c(0, 1, 0, 0)), pop, "minimum")$note,
               "present in one settlement only")
  # zero populations are left out, missing ones with a warning
  expect_equal(function_thresholds(cbind(bank = c(1, 0, 0, 1, 1)), c(0, pop))$threshold, 1200)
  expect_warning(function_thresholds(cbind(bank = c(1, 0, 0, 1, 1)), c(NA, pop)), "missing population")
  # named populations are matched to the row names
  named <- stats::setNames(rev(pop), c("d", "c", "b", "a"))
  sv <- rbind(a = c(bank = 0), b = 0, c = 1, d = 1)
  expect_equal(function_thresholds(sv, named)$threshold, 1200)
  # names that miss a settlement are an error, not a silent match by position
  typo <- stats::setNames(rev(pop), c("d", "c", "b", "aa"))
  expect_error(function_thresholds(sv, typo), "'population' is named but has no value for: a")
  expect_equal(function_thresholds(sv, unname(typo[4:1]))$threshold, 1200)
  expect_error(function_thresholds(sv, 1:3), "one value per settlement")
  expect_error(function_thresholds(sv[1:2, , drop = FALSE], 1:2), "three settlements")
})
