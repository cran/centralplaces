demand <- data.frame(x = c(0, 4, 6, 10), y = 0, weight = c(100, 50, 50, 100))
centres <- data.frame(id = c("A", "B"), x = c(0, 10), y = 0)

test_that("Huff probabilities by hand", {
  h <- huff(demand, centres, attractiveness = c(4, 1))
  expect_s3_class(h, "cp_huff")
  # zero distances (points 1 and 4) become half the smallest positive distance, 4 / 2 = 2
  expect_equal(h$min_dist, 2)
  # point 1: 4 / 2^2 against 1 / 10^2; point 2: 4 / 4^2 against 1 / 6^2
  expect_equal(unname(h$P[1, "A"]), 1 / 1.01)
  expect_equal(unname(h$P[2, "A"]), 0.9)
  expect_equal(unname(h$P[4, "A"]), 0.04 / 0.29)
  expect_equal(unname(rowSums(h$P)), rep(1, 4))
  expect_equal(h$patronage, colSums(demand$weight * h$P))
  expect_equal(sum(h$patronage), 300)
  expect_equal(h$dominant$centre, c("A", "A", "A", "B"))
  expect_equal(h$dominant$probability, unname(apply(h$P, 1, max)))
  expect_equal(as.data.frame(h), h$dominant)
  expect_output(print(h), "4 demand points, 2 centres")
  # the weight column of the centres is not used, so it is not checked
  expect_equal(huff(demand, cbind(centres, weight = c(NA, -1)), attractiveness = c(4, 1))$P, h$P)
})

test_that("without distance decay the shares follow attractiveness", {
  h <- huff(demand, centres, attractiveness = c(4, 1), alpha = 2, beta = 0)
  expect_equal(unname(h$P), matrix(rep(c(16, 1) / 17, each = 4), 4))
  # alpha = 0 and beta = 0: equal shares, even for a centre without attractiveness
  expect_equal(unname(huff(demand, centres, c(0, 1), alpha = 0, beta = 0)$P), matrix(0.5, 4, 2))
  # a centre without attractiveness gets nothing when alpha > 0
  expect_equal(unname(huff(demand, centres, c(0, 1))$P[, 1]), rep(0, 4))
})

test_that("a distance matrix can replace the coordinates", {
  D <- abs(outer(demand$x, centres$x, "-"))
  h1 <- huff(demand, centres, c(4, 1))
  h2 <- huff(demand[c("weight")], centres["id"], c(4, 1), dist = D)
  expect_equal(unname(h2$P), unname(h1$P))
  expect_equal(huff(as.matrix(demand[c("x", "y")]), centres, c(4, 1), min_dist = 1)$min_dist, 1)
  expect_error(huff(demand, centres, c(4, 1), dist = D[1:2, ]), "4 x 2")
  expect_error(huff(demand, centres, c(4, 1, 2)), "one per centre")
  expect_error(huff(demand, centres, c(0, 0)), "at least one positive")
  expect_error(huff(demand["weight"], centres, c(4, 1)), "columns x and y")
  expect_error(huff(demand, centres, c(4, 1), beta = -1), "beta")
  twins <- data.frame(id = c("A", "A"), x = c(0, 10), y = 0)
  expect_error(huff(demand, twins, c(4, 1)), "Centre ids must be unique; duplicated: A")
})

test_that("breaking points: Converse's formula and the Huff equal-probability point", {
  expect_equal(breaking_point(c(10, 20), 1000, 1000), c(5, 10))
  # 4 times the population of B: sqrt(4) = 2, so d / 3 from B
  expect_equal(breaking_point(12, 400, 100), 4)
  expect_equal(breaking_point(12, 100, 400), 8)
  # with alpha = 1 and beta = 2 the Huff probabilities are equal at the breaking point
  d <- 30
  bp <- breaking_point(d, 250000, 25000)
  h <- huff(data.frame(x = d - bp, y = 0), data.frame(x = c(0, d), y = 0), c(250000, 25000))
  expect_equal(unname(h$P[1, ]), c(0.5, 0.5))
  expect_error(breaking_point(-1, 1, 1), ">= 0")
  expect_error(breaking_point(1, 0, 1), "positive")
  expect_error(breaking_point("a", 1, 1), "numeric")
})
