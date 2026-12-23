test_that("Intramax by hand on three settlements", {
  od <- matrix(c(10, 6, 1, 4, 12, 2, 1, 3, 8), 3, byrow = TRUE)
  # totals O = (17, 18, 12), D = (15, 21, 11); objectives
  # 1-2: 6 / (17 * 21) + 4 / (18 * 15) = 0.0316, 1-3: 1 / (17 * 11) + 1 / (12 * 15) = 0.0109,
  # 2-3: 2 / (18 * 11) + 3 / (12 * 21) = 0.0220: settlements 1 and 2 merge first
  im <- intramax(od)
  expect_s3_class(im, "cp_intramax")
  expect_equal(im$merge, rbind(c(-1L, -2L), c(-3L, 1L)))
  expect_equal(im$objective[1], 6 / (17 * 21) + 4 / (18 * 15))
  # region {1, 2} sends 1 + 2 = 3 to 3 and receives 1 + 3 = 4; O = 35, D = 36
  expect_equal(im$objective[2], 3 / (35 * 11) + 4 / (12 * 36))
  expect_equal(intramax(od, k = 2)$regions, c(`1` = 1L, `2` = 1L, `3` = 2L))
  expect_equal(intramax(od, k = 3)$regions, c(`1` = 1L, `2` = 2L, `3` = 3L))
  expect_output(print(intramax(od, k = 2)), "2 regions: 1 \\(2\\), 2 \\(1\\)")
})

test_that("Intramax recovers blocks of strong interaction, whatever the order", {
  set.seed(5)
  blocks <- rep(1:3, c(4, 5, 3))
  n <- length(blocks)
  od <- matrix(rpois(n * n, 1), n, dimnames = list(letters[1:n], letters[1:n]))
  same <- outer(blocks, blocks, "==")
  od[same] <- od[same] + 40
  im <- intramax(od, k = 3)
  expect_equal(nrow(unique(cbind(im$regions, blocks))), 3L)
  p <- sample(n)
  ip <- intramax(od[p, p], k = 3)
  expect_equal(nrow(unique(cbind(ip$regions[names(im$regions)], blocks))), 3L)
  # the hclust form gives the same regions and can be drawn
  hc <- as.hclust(im)
  expect_s3_class(hc, "hclust")
  expect_equal(unname(stats::cutree(hc, 3)), unname(im$regions))
  expect_equal(sort(hc$order), seq_len(n))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_silent(plot(hc))
})

test_that("regions without flows between them merge last, with objective 0", {
  od <- matrix(0, 5, 5)
  od[1, 2] <- 5
  od[2, 1] <- 3
  od[3, 4] <- 2
  od[4, 3] <- 2
  # 3-4: 2 / (2 * 2) + 2 / (2 * 2) = 1; 1-2: 5 / (5 * 5) + 3 / (3 * 3) = 0.533; settlement 5 is isolated
  im <- intramax(od, k = 3)
  expect_equal(im$objective, c(1, 0.2 + 1 / 3, 0, 0))
  expect_equal(unname(im$regions), c(1L, 1L, 2L, 2L, 3L))
  expect_equal(nrow(im$merge), 4L)
})

test_that("Intramax on the demo region and input checks", {
  region <- demo_region()
  od <- flow_matrix(region$flows, ids = region$settlements$id)
  im <- intramax(od, k = 7)
  expect_length(im$regions, 169L)
  expect_equal(sort(unique(im$regions)), 1:7)
  expect_equal(names(im$regions), region$settlements$id)
  expect_equal(unname(stats::cutree(as.hclust(im), 7)), unname(im$regions))
  expect_error(intramax(matrix(1, 1, 1)), "two settlements")
  expect_error(intramax(od, k = 0), "'k'")
  expect_error(intramax(od, k = 170), "'k'")
})
