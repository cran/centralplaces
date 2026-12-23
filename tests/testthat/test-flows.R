fl <- data.frame(origin = c("a", "a", "b", "c", "a"), destination = c("b", "b", "a", "a", "a"),
                 weight = c(10, 5, 3, 8, 20), sector = c("edu", "edu", "edu", "health", "health"))

test_that("flow matrices sum duplicates and keep flows within a settlement", {
  od <- flow_matrix(fl)
  expect_equal(dimnames(od), list(c("a", "b", "c"), c("a", "b", "c")))
  expect_equal(od["a", "b"], 15)
  expect_equal(od["b", "a"], 3)
  expect_equal(od["c", "a"], 8)
  expect_equal(od["a", "a"], 20)
  expect_equal(sum(od), 46)
  # without a weight column every row is one trip, and a message says so
  expect_message(unit <- flow_matrix(fl[1:2]), "no column 'weight'")
  expect_equal(sum(unit), 5)
  expect_no_message(od_rows <- flow_matrix(fl, weight = NULL))
  expect_equal(od_rows["a", "b"], 2)
  # one matrix per sector, adding up to the total
  ods <- flow_matrix(fl, sector = "sector")
  expect_equal(names(ods), c("edu", "health"))
  expect_equal(ods$edu + ods$health, od)
  # numeric ids sort numerically and are written out in full; settlements without flows
  # can be added
  od2 <- flow_matrix(data.frame(origin = c(10, 2), destination = c(9, 9), weight = 1),
                     ids = c(2, 9, 10, 11))
  expect_equal(rownames(od2), c("2", "9", "10", "11"))
  od3 <- flow_matrix(data.frame(origin = c(10, 2), destination = c(9, 9), weight = 1))
  expect_equal(rownames(od3), c("2", "9", "10"))
  od4 <- flow_matrix(data.frame(origin = 1e5, destination = 2, weight = 4), ids = c(2, 1e5))
  expect_equal(rownames(od4), c("2", "100000"))
  expect_equal(od4["100000", "2"], 4)
})

test_that("flow tables are validated", {
  expect_error(flow_matrix(fl, ids = c("a", "b")), "Unknown settlement ids in 'flows': c")
  bad <- fl
  bad$weight[2] <- NA
  expect_error(flow_matrix(bad), "Missing weights in 'flows' \\(rows 2\\)")
  bad$weight[2] <- -1
  expect_error(flow_matrix(bad), ">= 0")
  expect_error(flow_matrix(fl, weight = "persons"), "Column 'persons' not found")
  expect_error(flow_matrix(fl, sector = "mode"), "Column 'mode' not found")
  expect_error(flow_matrix(as.matrix(fl)), "data frame")
  expect_error(flow_matrix(fl, ids = c("a", "a", "b", "c")), "unique")
  bad <- fl
  bad$origin[1] <- NA
  expect_error(flow_matrix(bad), "Missing origins")
})

# five settlements: b, c, e send most of their trips to a, d to b; a sends its trips to b
od5 <- matrix(0, 5, 5, dimnames = list(letters[1:5], letters[1:5]))
od5["b", "a"] <- 30
od5["c", "a"] <- 20
od5["c", "b"] <- 5
od5["d", "b"] <- 12
od5["d", "a"] <- 4
od5["e", "a"] <- 6
od5["a", "b"] <- 8

test_that("Nystuen-Dacey nodal structure of a hand-built example", {
  # sizes (inflows): a 60, b 25, c 0, d 0, e 0; a's largest flow goes to the smaller b
  nd <- dominant_flows(od5)
  expect_s3_class(nd, "cp_nodal")
  expect_equal(nd$size, c(60, 25, 0, 0, 0))
  expect_equal(nd$parent, c(NA, "a", "a", "b", "a"))
  expect_equal(nd$target, c("b", "a", "a", "b", "a"))
  expect_equal(nd$terminal, c(TRUE, FALSE, FALSE, FALSE, FALSE))
  expect_equal(nd$region, rep("a", 5))
  expect_equal(nd$depth, c(1L, 2L, 2L, 3L, 2L))
  expect_equal(nd$share, c(1, 1, 0.8, 0.75, 1))
  # d's largest flow carries 75 % of its trips: below 0.8 it becomes a terminal centre
  nd8 <- dominant_flows(od5, min_share = 0.8)
  expect_equal(nd8$terminal, c(TRUE, FALSE, FALSE, TRUE, FALSE))
  expect_equal(nd8$region[4], "d")
  # flows within a settlement count when asked to
  od6 <- od5
  od6["d", "d"] <- 16
  expect_equal(dominant_flows(od6)$share[4], 0.75)
  expect_equal(dominant_flows(od6, self = TRUE)$share[4], 12 / 32)
  expect_equal(dominant_flows(od6, self = TRUE)$size[4], 16)
  # a size vector (population) instead of the inflows, matched by name: now b is larger than a
  nds <- dominant_flows(od5, size = c(e = 1, d = 2, c = 3, b = 100, a = 50))
  expect_equal(nds$terminal, c(FALSE, TRUE, FALSE, FALSE, FALSE))
  expect_equal(nds$parent, c("b", NA, "a", "b", "a"))
  expect_equal(nds$region, rep("b", 5))
  # the same sizes unnamed, in matrix order
  expect_equal(dominant_flows(od5, size = c(50, 100, 3, 2, 1))$parent, nds$parent)
  # names that do not cover the settlements are an error, not a silent match by position
  expect_error(dominant_flows(od5, size = c(e = 1, d = 2, c = 3, b = 100, aa = 50)),
               "'size' is named but has no value for: a")
  expect_error(dominant_flows(od5, size = 1:4), "one value per settlement")
  expect_output(print(nd), "1 terminal centre,")
  expect_output(print(nd8), "2 terminal centres")
})

test_that("ties go to the larger destination, then to the first", {
  od <- matrix(0, 4, 4, dimnames = list(1:4, 1:4))
  od[1, 2] <- 5
  od[1, 3] <- 5
  od[4, 3] <- 1
  od[2, 3] <- 1
  # sizes: 2 receives 5, 3 receives 7
  expect_equal(dominant_flows(od)$target[1], "3")
  expect_equal(dominant_flows(od, size = c(1, 9, 9, 1))$target[1], "2")
})

test_that("parent links never form a cycle", {
  set.seed(21)
  for (r in 1:25) {
    n <- sample(5:40, 1)
    od <- matrix(rpois(n * n, 3) * (runif(n * n) < 0.3), n)
    size <- if (r %% 2) NULL else sample(c(1:5, 1:5), n, replace = TRUE)
    nd <- dominant_flows(od, size = size)
    par <- match(nd$parent, nd$id)
    # climbing from every settlement: sizes rise strictly, the climb ends at its region's
    # terminal centre, and the depth counts the steps
    ok <- vapply(seq_len(n), function(i) {
      node <- i
      steps <- 0
      while (!is.na(par[node])) {
        if (nd$size[par[node]] <= nd$size[node] || steps >= n) return(FALSE)
        node <- par[node]
        steps <- steps + 1
      }
      nd$terminal[node] && nd$region[i] == nd$id[node] && nd$depth[i] == steps + 1
    }, TRUE)
    expect_true(all(ok))
  }
})

test_that("flow centrality by hand", {
  fc <- flow_centrality(od5)
  expect_equal(fc$in_degree, c(4L, 3L, 0L, 0L, 0L))
  expect_equal(fc$out_degree, c(1L, 1L, 2L, 2L, 1L))
  expect_equal(fc$in_strength, c(60, 25, 0, 0, 0))
  expect_equal(fc$out_strength, c(8, 30, 25, 16, 6))
  expect_equal(fc$net_flow, fc$in_strength - fc$out_strength)
  # Opsahl with alpha = 0.5: sqrt(4 * 60) and sqrt(3 * 25)
  expect_equal(fc$opsahl_in, c(sqrt(240), sqrt(75), 0, 0, 0))
  expect_equal(flow_centrality(od5, alpha = 0)$opsahl_in, fc$in_degree)
  expect_equal(flow_centrality(od5, alpha = 1)$opsahl_in, fc$in_strength)
  expect_equal(sum(fc$pagerank), 1)
  expect_equal(mean(fc$dominance), 1)
  expect_equal(max(fc$hub), 1)
  expect_equal(max(fc$authority), 1)
  expect_equal(flow_centrality(matrix(0, 2, 2))$hub, c(0, 0))
  expect_error(flow_centrality(od5, damping = 1), "strictly between")
  expect_error(flow_centrality(matrix(1, 2, 3)), "'od' must be a square matrix")
  expect_error(flow_centrality(matrix(-1, 2, 2)), ">= 0")
  expect_error(flow_centrality("a"), "'od' must be a numeric matrix")
  msgs <- character()
  withCallingHandlers(flow_centrality(od5, max_iter = 2), warning = function(w) {
    msgs <<- c(msgs, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  expect_match(msgs, "did not converge", all = TRUE)
  expect_true(any(grepl("PageRank", msgs)))
})

test_that("degree, strength, PageRank, hub and authority equal igraph", {
  skip_if_not_installed("igraph")
  set.seed(3)
  n <- 30
  od <- matrix(rpois(n * n, 4) * (runif(n * n) < 0.25), n)
  od[7, ] <- 0  # a settlement without outflow
  diag(od) <- 0
  g <- igraph::graph_from_adjacency_matrix(od, mode = "directed", weighted = TRUE)
  fc <- flow_centrality(od)
  expect_equal(fc$in_degree, unname(igraph::degree(g, mode = "in")))
  expect_equal(fc$out_degree, unname(igraph::degree(g, mode = "out")))
  expect_equal(fc$in_strength, unname(igraph::strength(g, mode = "in")))
  expect_equal(fc$out_strength, unname(igraph::strength(g, mode = "out")))
  expect_equal(fc$pagerank, unname(igraph::page_rank(g)$vector), tolerance = 1e-8)
  expect_equal(flow_centrality(od, damping = 0.6)$pagerank,
               unname(igraph::page_rank(g, damping = 0.6)$vector), tolerance = 1e-8)
  if (utils::packageVersion("igraph") >= "2.1.0") {
    hits <- igraph::hits_scores(g)
  } else {
    hits <- list(hub = igraph::hub_score(g)$vector, authority = igraph::authority_score(g)$vector)
  }
  expect_equal(fc$hub, unname(hits$hub), tolerance = 1e-6)
  expect_equal(fc$authority, unname(hits$authority), tolerance = 1e-6)
  # flows within settlements, when counted, are loops for igraph
  diag(od) <- rpois(n, 2)
  gl <- igraph::graph_from_adjacency_matrix(od, mode = "directed", weighted = TRUE, diag = TRUE)
  fl <- flow_centrality(od, self = TRUE)
  expect_equal(fl$pagerank, unname(igraph::page_rank(gl)$vector), tolerance = 1e-8)
  expect_equal(fl$in_strength, unname(igraph::strength(gl, mode = "in")))
  expect_equal(flow_system(od)$reciprocity, igraph::reciprocity(g, mode = "ratio"))
})

test_that("flow system indicators by hand", {
  # 1 -> 2: 1, 2 -> 1: 2, 1 -> 3: 3
  od <- matrix(0, 3, 3)
  od[1, 2] <- 1
  od[2, 1] <- 2
  od[1, 3] <- 3
  fs <- flow_system(od)
  expect_equal(fs$links, 3L)
  expect_equal(fs$density, 3 / 6)
  # linked pairs {1, 2} (both ways) and {1, 3}
  expect_equal(fs$reciprocity, 1 / 2)
  z <- c(1, 2, 3) / 6
  expect_equal(fs$entropy, -sum(z * log(z)) / log(6))
  # in-strengths (2, 1, 3): 1 - sd(2, 1, 3) / sd(3, 0) = 1 - sqrt(2) / 3
  expect_equal(fs$functional_polycentricity, 1 - sqrt(2) / 3)
  expect_equal(fs$top_share, 0.5)
  expect_equal(fs$total_flow, 6)
  # equal flows on every link: entropy 1, polycentricity 1
  eq <- flow_system(matrix(5, 4, 4))
  expect_equal(eq$entropy, 1)
  expect_equal(eq$functional_polycentricity, 1)
  expect_equal(eq$density, 1)
  expect_equal(flow_system(matrix(5, 4, 4), self = TRUE)$entropy, 1)
  expect_true(is.na(flow_system(matrix(0, 3, 3))$entropy))
})

test_that("polycentricity over many settlements is not monotone in concentration", {
  # one receiver of everything: sd(s) = max(s) / sqrt(n), so PC = 1 - sqrt(2 / n)
  one <- matrix(0, 10, 10)
  one[-1, 1] <- 7
  expect_equal(flow_system(one)$functional_polycentricity, 1 - sqrt(2 / 10))
  expect_equal(flow_system(one)$entropy, log(9) / log(90))
  # five equal receivers and five that receive nothing: sd = sqrt(2.5 / 9) max(s), so
  # PC = 1 - sqrt(5 / 9) = 0.255, below the single receiver's 0.553
  five <- matrix(0, 10, 10)
  five[6:10, 1:5] <- 1
  expect_equal(flow_system(five)$functional_polycentricity, 1 - sqrt(5 / 9))
  expect_lt(flow_system(five)$functional_polycentricity, flow_system(one)$functional_polycentricity)
  expect_equal(round(c(flow_system(one)$functional_polycentricity,
                       flow_system(five)$functional_polycentricity), 3), c(0.553, 0.255))
  # a perfectly monocentric system of 169 settlements scores 0.891, above the demo region
  mono <- matrix(0, 169, 169)
  mono[-1, 1] <- 1
  region <- demo_region()
  demo_pc <- flow_system(flow_matrix(region$flows, ids = region$settlements$id))$functional_polycentricity
  expect_equal(round(flow_system(mono)$functional_polycentricity, 3), 0.891)
  expect_equal(round(demo_pc, 3), 0.889)
  expect_gt(flow_system(mono)$functional_polycentricity, demo_pc)
})
