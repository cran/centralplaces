wss <- function(x, g) sum(tapply(x, g, function(v) sum((v - mean(v))^2)))

# smallest within-class sum of squares over every partition into k contiguous classes
brute_force <- function(x, k) {
  x <- sort(x)
  n <- length(x)
  best <- Inf
  for (cut in utils::combn(n - 1, k - 1, simplify = FALSE)) {
    g <- rep(seq_len(k), diff(c(0, cut, n)))
    best <- min(best, wss(x, g))
  }
  best
}

# the same dynamic programme without the monotone bound on the search
full_dp <- function(v, k) {
  u <- sort(unique(v))
  nu <- length(u)
  w <- tabulate(match(v, u), nu)
  cu <- u - mean(v)
  W <- c(0, cumsum(w))
  S1 <- c(0, cumsum(w * cu))
  S2 <- c(0, cumsum(w * cu^2))
  ssq <- function(a, b) pmax(S2[b + 1] - S2[a] - (S1[b + 1] - S1[a])^2 / (W[b + 1] - W[a]), 0)
  D <- matrix(Inf, k, nu)
  D[1, ] <- ssq(rep(1, nu), seq_len(nu))
  for (m in 2:k) for (i in m:nu) {
    j <- m:i
    D[m, i] <- min(D[m - 1, j - 1] + ssq(j, rep(i, length(j))))
  }
  D[k, nu]
}

test_that("Fisher's partition equals brute force", {
  x <- c(1.2, 3.5, 3.9, 7, 7.4, 12, 15, 15.5, 22)
  for (k in 2:4) {
    lev <- classify_hierarchy(x, k = k)
    expect_equal(wss(x, lev), brute_force(x, k))
    expect_equal(max(lev), k)
  }
  set.seed(4)
  for (r in 1:15) {
    x <- round(rexp(sample(8:11, 1)) * 100, 1)
    for (k in 2:4) expect_equal(wss(x, classify_hierarchy(x, k = k)), brute_force(x, k))
  }
})

test_that("the bounded search equals the full dynamic programme, ties included", {
  set.seed(11)
  for (r in 1:12) {
    x <- if (r %% 2) rlnorm(sample(40:120, 1)) else round(runif(sample(40:120, 1)) * 15)
    for (k in c(2, 4, 6)) {
      expect_equal(wss(x, classify_hierarchy(x, k = k)), full_dp(x, k), tolerance = 1e-10)
    }
  }
})

test_that("Fisher keeps ties together and orders levels from the top", {
  lev <- classify_hierarchy(c(1, 1, 1, 2, 10, 10), k = 3)
  expect_equal(as.vector(lev), c(3, 3, 3, 2, 1, 1))
  expect_equal(attr(lev, "breaks"), c(1, 1, 2, 10))
  expect_equal(attr(lev, "method"), "fisher")
  expect_warning(lev <- classify_hierarchy(c(5, 5, 7), k = 3), "distinct values")
  expect_equal(as.vector(lev), c(2, 2, 1))
  expect_warning(lev <- classify_hierarchy(c(4, 4, 4), k = 2), "equal")
  expect_equal(as.vector(lev), c(1, 1, 1))
  expect_equal(as.vector(classify_hierarchy(c(3, NA, 1, Inf), k = 1)), c(1, NA, 1, NA))
})

test_that("head/tail breaks give Jiang's classes and the known number of levels", {
  # 1, 1/2, ..., 1/10: means 0.293 (head of 3 = 30 %) and 0.611 (head of 1): three classes
  lev <- classify_hierarchy(1 / (1:10), "headtail")
  expect_equal(attr(lev, "breaks"), c(0.1, mean(1 / (1:10)), mean(1 / (1:3)), 1))
  expect_equal(as.vector(lev), c(1, 2, 2, rep(3, 7)))
  # 1/(1:100): the mean H(100)/100 = 0.0519 leaves a head of 19 values (19 % < 40 %); its mean
  # H(19)/19 = 0.187 leaves 1, 1/2, ..., 1/5 (5 of 19 = 26 %); their mean H(5)/5 = 0.457 leaves
  # 1 and 1/2, 2 of 5 = 40 %, not fewer than 40 %: two splits, three levels
  x <- 1 / (1:100)
  cur <- x
  splits <- 0
  repeat {
    head <- cur[cur > mean(cur)]
    if (length(head) >= 0.4 * length(cur)) break
    splits <- splits + 1
    cur <- head
  }
  lev <- classify_hierarchy(x, "headtail")
  expect_equal(splits, 2)
  expect_equal(max(lev), splits + 1)
  expect_equal(attr(lev, "breaks")[2:3], c(sum(x) / 100, sum(x[1:19]) / 19))
  expect_equal(as.vector(table(lev)), c(5, 14, 81))
  # a larger head share allows one more split
  expect_equal(max(classify_hierarchy(x, "headtail", head_share = 0.5)), 4)
})

test_that("quantile, equal and fixed classes", {
  # quantiles of 1..8: 1, 2.75, 4.5, 6.25, 8
  expect_equal(as.vector(classify_hierarchy(1:8, "quantile", k = 4)), rep(4:1, each = 2))
  expect_warning(classify_hierarchy(c(1, 1, 1, 1, 2), "quantile", k = 4), "Tied quantiles")
  expect_equal(as.vector(classify_hierarchy(c(0, 1, 9, 10), "equal", k = 2)), c(2, 2, 1, 1))
  lab <- classify_hierarchy(c(1, 7, 70, 4), "fixed", breaks = c(-Inf, 5, 50, Inf),
                            labels = c("centre", "town", "village"))
  expect_s3_class(lab, "factor")
  expect_equal(as.character(lab), c("village", "town", "centre", "village"))
  expect_warning(out <- classify_hierarchy(c(1, 60), "fixed", breaks = c(0, 5, 50)), "outside")
  expect_equal(as.vector(out), c(2, NA))
  expect_error(classify_hierarchy(1:5, "fixed", breaks = c(3, 1)), "increasing")
  expect_error(classify_hierarchy(1:5, labels = c("a", "b")), "name the 4 levels")
  expect_error(classify_hierarchy(1:5, k = 0), "'k'")
  expect_error(classify_hierarchy(c(NA_real_, NA_real_)), "no finite values")
  expect_error(classify_hierarchy("a"), "numeric")
  expect_error(classify_hierarchy(1:5, "headtail", head_share = 2), "head_share")
  expect_error(classify_hierarchy(1:5, "headtail", head_share = 0), "strictly between 0 and 1")
  expect_error(classify_hierarchy(1:5, "headtail", head_share = 1), "strictly between 0 and 1")
})

test_that("goodness of variance fit", {
  x <- c(1, 2, 3, 10, 11, 12)
  # SDAM = 125.5, SDCM = 2 + 2 = 4
  expect_equal(gvf(x, c(1, 1, 1, 2, 2, 2)), 1 - 4 / 125.5)
  expect_equal(gvf(x, seq_along(x)), 1)
  expect_equal(gvf(x, rep(1, 6)), 0)
  expect_true(is.na(gvf(c(2, 2, 2), 1:3)))
  set.seed(5)
  for (r in 1:5) {
    v <- rexp(30)
    g <- gvf(v, sample(1:3, 30, replace = TRUE))
    expect_true(g >= 0 && g <= 1)
  }
  lev <- classify_hierarchy(x, k = 2)
  expect_equal(attr(lev, "gvf"), gvf(x, lev))
  expect_error(gvf(x, 1:2), "same length")
})
