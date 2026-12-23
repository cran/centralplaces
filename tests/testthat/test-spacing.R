test_that("Clark-Evans on a square lattice: r_obs = spacing, R = 2", {
  g <- expand.grid(x = 1:10 * 1000, y = 1:10 * 1000)
  ce <- clark_evans(g$x, g$y, area = 100 * 1000^2)
  # density 1e-6 per square metre: r_exp = 1 / (2 * 1e-3) = 500
  expect_equal(ce$r_obs, 1000)
  expect_equal(ce$r_exp, 500)
  expect_equal(ce$R, 2)
  expect_equal(ce$se, 0.26136 / sqrt(100 * 1e-6))
  expect_equal(ce$z, 500 / ce$se)
  expect_equal(ce$p, 2 * pnorm(-ce$z))
  # default area: the convex hull, 9 km x 9 km
  expect_equal(clark_evans(g$x, g$y)$area, 9000^2)
  # far from the origin, as in a UTM zone, nothing changes
  expect_equal(clark_evans(g$x + 5e5, g$y + 4.2e6, area = 1e8)$R, 2)
})

test_that("a triangular lattice gives the maximum R = 2.1491", {
  d <- 1000
  g <- expand.grid(i = 0:19, j = 0:19)
  x <- d * (g$i + 0.5 * (g$j %% 2))
  y <- d * sqrt(3) / 2 * g$j
  ce <- clark_evans(x, y, area = length(x) * sqrt(3) / 2 * d^2)
  expect_equal(ce$r_obs, d)
  # density 2 / (sqrt(3) d^2): r_exp = d sqrt(sqrt(3) / 2) / 2, R = 2 / sqrt(sqrt(3) / 2)
  expect_equal(ce$R, 2 / sqrt(sqrt(3) / 2), tolerance = 1e-12)
  expect_equal(round(ce$R, 4), 2.1491)
})

test_that("nearest neighbours in row blocks equal the full distance matrix", {
  set.seed(8)
  n <- 1500  # three row blocks
  x <- runif(n) * 1e4
  y <- runif(n) * 1e4
  D <- as.matrix(dist(cbind(x, y)))
  diag(D) <- Inf
  expect_equal(clark_evans(x, y, area = 1e8)$r_obs, mean(apply(D, 1, min)))
  expect_error(clark_evans(1, 1), "two settlements")
  expect_error(clark_evans(1:3, 1:3), "collinear")
  expect_error(clark_evans(1:3, 1:2), "same length")
  expect_error(clark_evans(c(1, NA), c(1, 2)), "finite")
})

test_that("nearest higher-order centre and spacing by level, by hand", {
  # on a line: A level 1 at 0, B level 2 at 10, C level 3 at 3, D level 3 at 12, E level 2 at 20
  x <- c(0, 10, 3, 12, 20)
  y <- rep(0, 5)
  lev <- c(1, 2, 3, 3, 2)
  nh <- nearest_higher(x, y, lev, ids = c("A", "B", "C", "D", "E"))
  expect_equal(nh$nearest_higher, c(NA, "A", "A", "B", "A"))
  expect_equal(nh$distance, c(NA, 10, 3, 2, 20))
  expect_equal(nh$higher_level, c(NA, 1, 1, 2, 1))
  sp <- attr(nh, "spacing")
  # levels <= 2: A, B, E with nearest neighbours 10, 10, 10; all: 3, 2, 3, 2, 8
  expect_equal(sp$level, 1:3)
  expect_equal(sp$n, c(1L, 3L, 5L))
  expect_equal(sp$spacing, c(NA, 10, 18 / 5))
  # invariant to the order of the settlements
  p <- c(4, 2, 5, 1, 3)
  nh2 <- nearest_higher(x[p], y[p], lev[p], ids = c("A", "B", "C", "D", "E")[p])
  expect_equal(nh2[order(nh2$id), "distance"], nh$distance)
  # factor levels and missing levels
  nh3 <- nearest_higher(x, y, factor(c("top", "mid", NA, "low", "mid"), levels = c("top", "mid", "low")))
  expect_equal(nh3$distance, c(NA, 10, NA, 2, 20))
  expect_error(nearest_higher(x, y, lev[1:3]), "one value per settlement")
})
