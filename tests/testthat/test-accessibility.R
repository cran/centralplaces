demand <- data.frame(id = c("a", "b", "c"), x = c(0, 4, 10), y = 0, population = c(100, 200, 300))
clinics <- data.frame(id = c("p", "q"), x = c(1, 9), y = 0, capacity = c(2, 3))

test_that("2SFCA by hand", {
  # within d0 = 5: a reaches p (1), b reaches p (3) and q (5), c reaches q (1)
  # R_p = 2 / (100 + 200), R_q = 3 / (200 + 300)
  acc <- accessibility_2sfca(demand, clinics, d0 = 5)
  expect_s3_class(acc, "cp_2sfca")
  expect_equal(acc$supply$ratio, c(2 / 300, 3 / 500))
  expect_equal(acc$supply$demand_in_reach, c(300, 500))
  expect_equal(acc$accessibility$accessibility, c(2 / 300, 2 / 300 + 3 / 500, 3 / 500))
  # the accessibility of all residents adds up to the total supply
  expect_equal(sum(acc$accessibility$population * acc$accessibility$accessibility), 5)
  expect_equal(as.data.frame(acc), acc$accessibility)
  expect_output(print(acc), "3 demand points, 2 supply points")
})

test_that("distance decay inside the catchment, by hand", {
  # weights 1 - d / 10: a-p 0.9, b-p 0.7, b-q 0.5, c-q 0.9
  acc <- accessibility_2sfca(demand, clinics, d0 = 5, decay = function(d) 1 - d / 10)
  rp <- 2 / (0.9 * 100 + 0.7 * 200)
  rq <- 3 / (0.5 * 200 + 0.9 * 300)
  expect_equal(acc$supply$ratio, c(rp, rq))
  expect_equal(acc$accessibility$accessibility, c(0.9 * rp, 0.7 * rp + 0.5 * rq, 0.9 * rq))
  # conservation holds with decay too
  expect_equal(sum(acc$accessibility$population * acc$accessibility$accessibility), 5)
  expect_output(print(acc), "with distance decay")
})

test_that("supply without population in reach, distance matrices and vectors", {
  far <- rbind(clinics, data.frame(id = "z", x = 50, y = 0, capacity = 4))
  acc <- accessibility_2sfca(demand, far, d0 = 5)
  expect_true(is.na(acc$supply$ratio[3]))
  expect_equal(acc$accessibility$accessibility, c(2 / 300, 2 / 300 + 3 / 500, 3 / 500))
  expect_equal(sum(acc$accessibility$population * acc$accessibility$accessibility), 5)
  D <- abs(outer(demand$x, clinics$x, "-"))
  by_matrix <- accessibility_2sfca(demand["id"], clinics["id"], d0 = 5, dist = D,
                                   population = demand$population, capacity = clinics$capacity)
  expect_equal(by_matrix$accessibility$accessibility,
               accessibility_2sfca(demand, clinics, d0 = 5)$accessibility$accessibility)
  # the whole demo region keeps the identity when every hospital has population in reach
  region <- demo_region()
  s <- region$settlements
  hosp <- data.frame(id = s$id, x = s$x, y = s$y, capacity = region$services[, "hospital"])
  hosp <- hosp[hosp$capacity > 0, ]
  a <- accessibility_2sfca(s, hosp, d0 = 15000)
  expect_equal(sum(a$accessibility$population * a$accessibility$accessibility), sum(hosp$capacity))
})

test_that("2SFCA inputs are checked", {
  expect_error(accessibility_2sfca(demand, clinics, d0 = 0), "'d0' must be positive")
  expect_error(accessibility_2sfca(demand, clinics, d0 = 5, decay = function(d) -d), "one finite weight >= 0")
  expect_error(accessibility_2sfca(demand, clinics, d0 = 5, decay = 2), "must be a function")
  expect_error(accessibility_2sfca(demand, clinics, d0 = 5, population = "pop"), "Column 'pop' not found")
  expect_error(accessibility_2sfca(demand, clinics, d0 = 5, capacity = c(1, -1)), ">= 0")
  expect_error(accessibility_2sfca(demand, clinics, d0 = 5, dist = matrix(1, 2, 2)), "3 x 2")
})

test_that("an unlimited catchment, unused columns and duplicated supply ids", {
  # d0 = Inf: every clinic serves everybody, so everybody has total supply / total population
  acc <- accessibility_2sfca(demand, clinics, d0 = Inf)
  expect_equal(acc$accessibility$accessibility, rep(5 / 600, 3))
  expect_output(print(acc), "0.0 % of the population has zero accessibility")
  # a 'weight' column is not used by 2SFCA and is not checked
  with_weight <- cbind(demand, weight = c(NA, -1, 2))
  expect_equal(accessibility_2sfca(with_weight, clinics, d0 = 5)$accessibility,
               accessibility_2sfca(demand, clinics, d0 = 5)$accessibility)
  twice <- clinics
  twice$id <- c("p", "p")
  expect_error(accessibility_2sfca(demand, twice, d0 = 5), "Supply ids must be unique")
  expect_error(accessibility_2sfca(demand, clinics, d0 = NA), "'d0'")
  expect_error(accessibility_2sfca(demand, clinics, d0 = -Inf), "'d0'")
})
