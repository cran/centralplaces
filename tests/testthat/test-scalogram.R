test_that("a perfect cumulative pattern has CR = 1 and CS = 1, whatever the input order", {
  s <- rbind(d = c(1, 0, 0, 0), b = c(1, 1, 1, 0), a = c(1, 1, 1, 1), c = c(1, 1, 0, 0))
  colnames(s) <- c("f1", "f2", "f3", "f4")
  s <- s[, c(3, 1, 4, 2)]
  sc <- scalogram(s)
  expect_s3_class(sc, "cp_scalogram")
  expect_equal(rownames(sc$matrix), c("a", "b", "c", "d"))
  expect_equal(colnames(sc$matrix), c("f1", "f2", "f3", "f4"))
  expect_equal(sc$n_errors, 0)
  expect_equal(sc$CR, 1)
  # p = (4, 3, 2, 1) / 4, max(p, 1 - p) = (1, 0.75, 0.5, 0.75): MMR = 0.75
  expect_equal(sc$MMR, 0.75)
  expect_equal(sc$CS, 1)
  expect_equal(unname(sc$col_totals), c(4, 3, 2, 1))
})

test_that("one settlement with a gap gives two Guttman errors", {
  s <- rbind(a = c(1, 1, 1, 1), b = c(1, 1, 1, 0), c = c(1, 1, 0, 0), d = c(1, 1, 0, 0),
             e = c(1, 0, 0, 0))
  colnames(s) <- paste0("f", 1:4)
  s["d", ] <- c(1, 0, 0, 1)
  sc <- scalogram(s)
  # ubiquities (5, 3, 2, 2): d holds 2 functions, so its ideal row is f1 and f2 (no tie at
  # the boundary); it lacks f2 and holds f4: 2 errors, CR = 1 - 2 / (5 * 4) = 0.9.
  # b holds 3: f1, f2 and one of the tied f3 and f4; it holds f3, so no error
  expect_equal(colnames(sc$matrix), paste0("f", 1:4))
  expect_equal(sc$n_errors, 2)
  expect_equal(unname(sc$row_errors[rownames(sc$matrix) == "d"]), 2)
  expect_equal(sc$CR, 1 - 2 / 20)
  # MMR = mean(1, 0.6, 0.6, 0.6) = 0.7, CS = (0.9 - 0.7) / 0.3 = 2 / 3
  expect_equal(sc$MMR, 0.7)
  expect_equal(sc$CS, 2 / 3)
  expect_equal(sum(sc$errors), 2)
  expect_true(all(sc$errors["d", c("f2", "f4")]))
  # the item-based form: CS = 1 - E / sum_j min(n_j, N - n_j) = 1 - 2 / (0 + 2 + 2 + 2)
  expect_equal(sc$CS, 1 - 2 / 6)
})

test_that("ties in ubiquity are resolved in the settlement's favour", {
  s <- rbind(a = c(1, 1, 1, 1), b = c(1, 1, 1, 0), c = c(1, 1, 0, 0), d = c(1, 0, 1, 0),
             e = c(1, 0, 0, 0))
  colnames(s) <- paste0("f", 1:4)
  # f2 and f3 both have ubiquity 3; d holds f1 and f3, an ideal row for 2 functions
  sc <- scalogram(s)
  expect_equal(sc$n_errors, 0)
  expect_equal(sc$CR, 1)
  # E_i = 2 (|H \ R| + max(0, k - |B n R|)): a settlement with two functions outside the
  # tied group f2, f3 of ubiquity 3 (here f1 and f4) counts one missing tied function
  s2 <- rbind(s, f = c(1, 0, 0, 1))
  sc2 <- scalogram(s2)
  expect_equal(unname(sc2$row_errors[rownames(sc2$matrix) == "f"]), 2)
})

test_that("the error count does not depend on the order of rows and columns", {
  region <- demo_region()
  sv <- region$services
  ref <- scalogram(sv)
  set.seed(12)
  for (r in 1:10) {
    p <- scalogram(sv[sample(nrow(sv)), sample(ncol(sv))])
    expect_identical(p$n_errors, ref$n_errors)
    expect_identical(p$matrix, ref$matrix)
    expect_equal(p$CS, ref$CS)
  }
  # the count is the minimum over the ways of resolving ties at each row's boundary,
  # so it never exceeds the count against the first r columns of the display order
  first_r <- sum(ref$matrix != (col(ref$matrix) <= ref$row_totals))
  expect_lte(ref$n_errors, first_r)
})

test_that("row ties are broken by outlets, then by id (numerically when possible)", {
  s <- rbind(c(1, 0), c(1, 0), c(3, 0), c(1, 1))
  rownames(s) <- c("10", "9", "2", "1")
  sc <- scalogram(s)
  # "1" has two functions; "2" has more outlets than "9" and "10"; "9" before "10"
  expect_equal(rownames(sc$matrix), c("1", "2", "9", "10"))
  df <- as.data.frame(sc)
  expect_equal(df$id, c("1", "2", "9", "10"))
  expect_equal(df$n_outlets, c(2, 3, 1, 1))
  # columns tied in ubiquity: more outlets first, then the name
  s3 <- cbind(b = c(1, 0, 0), a = c(1, 0, 0), c = c(2, 0, 0))
  expect_equal(colnames(scalogram(s3)$matrix), c("c", "a", "b"))
})

test_that("data frames with an id column and logical presence are accepted", {
  df <- data.frame(id = c("x", "y", "z"), shop = c(TRUE, TRUE, FALSE), bank = c(TRUE, FALSE, FALSE))
  sc <- scalogram(df)
  expect_equal(rownames(sc$matrix), c("x", "y", "z"))
  expect_equal(sc$CR, 1)
  expect_output(print(sc), "3 settlements x 2 functions")
  # numeric ids are written out in full
  expect_equal(rownames(scalogram(data.frame(id = c(1e5, 2), shop = c(1, 0)))$matrix), c("100000", "2"))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_invisible(plot(sc))
  expect_invisible(plot(scalogram(demo_region()$services), labels = FALSE))
})

test_that("invalid inventories are rejected", {
  expect_error(scalogram(matrix(c(1, NA), 1)), "Missing values")
  expect_error(scalogram(matrix(c(1, -1), 1)), ">= 0")
  expect_error(scalogram(data.frame(id = 1:2, name = c("a", "b"))), "numeric or logical")
  expect_error(scalogram(letters), "matrix or data frame")
  expect_error(scalogram(rbind(a = 1, a = 2)), "Duplicated settlement ids")
})
