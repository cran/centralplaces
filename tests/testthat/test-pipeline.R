test_that("the demo region is deterministic and leaves the random stream alone", {
  set.seed(99)
  state <- .Random.seed
  r1 <- demo_region()
  expect_identical(.Random.seed, state)
  expect_identical(r1, demo_region(1))
  expect_false(identical(r1$settlements$population, demo_region(2)$settlements$population))
  set.seed(5)
  a <- demo_region(NULL)
  set.seed(5)
  expect_identical(a, demo_region(NULL))
  s <- r1$settlements
  expect_equal(nrow(s), 169)
  expect_equal(as.vector(table(s$true_level)), c(1, 6, 12, 150))
  expect_equal(c(s$x[1], s$y[1]), c(0, 0))
  expect_equal(dim(r1$services), c(169L, 30L))
  expect_equal(rownames(r1$services), s$id)
  expect_named(r1$flows, c("origin", "destination", "sector", "weight"))
  expect_true(all(r1$flows$weight > 0))
  expect_setequal(unique(r1$flows$sector), c("administration", "education", "health", "trade"))
  expect_lte(max(table(paste(r1$flows$origin, r1$flows$sector))), 3)
  expect_equal(r1$functions$threshold[c(1, 30)], c(200, 150000))
  # villages lie within 30 km and at least 1.2 km apart (coordinates rounded to 1 m)
  v <- s[s$true_level == 4, ]
  d <- as.matrix(dist(v[c("x", "y")]))
  diag(d) <- Inf
  expect_gte(min(d), 1198)
  expect_lte(max(sqrt(v$x^2 + v$y^2)), 30001)
  expect_error(demo_region(1.5), "whole number")
})

test_that("no function changes the random number stream", {
  region <- demo_region()
  s <- region$settlements
  od <- flow_matrix(region$flows, ids = s$id)
  set.seed(1)
  state <- .Random.seed
  scalogram(region$services)
  centrality_scores(region$services)
  function_thresholds(region$services, s$population)
  classify_hierarchy(s$population)
  rank_size(s$population)
  clark_evans(s$x, s$y)
  nearest_higher(s$x, s$y, s$true_level)
  dominant_flows(od)
  flow_centrality(od)
  flow_system(od)
  integrated_degree(sector_scores(region$flows, ids = s$id))
  huff(s, s[1:7, ], s$population[1:7])
  settlement_hierarchy(s, region$services, region$flows)
  expect_identical(.Random.seed, state)
  # without a stream to restore, none is left behind
  env <- globalenv()
  old <- get(".Random.seed", envir = env)
  on.exit(assign(".Random.seed", old, envir = env))
  rm(".Random.seed", envir = env)
  demo_region()
  expect_false(exists(".Random.seed", envir = env, inherits = FALSE))
})

test_that("settlement_hierarchy gathers every analysis", {
  region <- demo_region()
  s0 <- region$settlements
  h <- settlement_hierarchy(s0, region$services, region$flows)
  expect_s3_class(h, "cp_hierarchy")
  s <- h$settlements
  expect_equal(s$id, s0$id)
  expect_true(all(c("x", "y", "population", "centrality", "functional_level", "pagerank", "region",
                    "integrated_level", "nearest_higher", "higher_distance") %in% names(s)))
  # the default functional hierarchy rests on ubiquity weights
  ub <- centrality_scores(region$services, "ubiquity")$centrality
  expect_equal(h$centrality_index, "ubiquity")
  expect_equal(s$centrality, ub)
  expect_equal(s$functional_level, as.vector(classify_hierarchy(ub, k = 4)))
  od <- flow_matrix(region$flows, ids = s0$id)
  expect_equal(s$pagerank, flow_centrality(od)$pagerank)
  expect_equal(s$region, dominant_flows(od)$region)
  expect_equal(h$agreement$kappa, hierarchy_agreement(s$functional_level, s$integrated_level)$kappa)
  expect_equal(h$rank_size$alpha, rank_size(s0$population)$alpha)
  expect_equal(h$clark_evans$R, clark_evans(s0$x, s0$y)$R)
  # polycentricity among the level 1 and 2 centres, from the flow they receive
  top <- which(s$functional_level <= 2)
  s_top <- flow_centrality(od)$in_strength[top]
  expect_equal(h$polycentricity$levels_from, "functional")
  expect_equal(h$polycentricity$centres, s0$id[top])
  expect_equal(h$polycentricity$functional_polycentricity, 1 - sd(s_top) / sd(c(max(s_top), 0)))
  expect_equal(h$polycentricity$top_share, max(s_top) / sum(s_top))
  expect_output(print(h), "Settlement hierarchy of 169 settlements")
  expect_output(print(h), "functional levels \\(ubiquity centrality\\): 1: 1, 2: 6, 3: 8, 4: 154")
  expect_output(print(h), "among the 7 level 1-2 centres")
  expect_output(print(summary(h)), "Rank-size")
  expect_output(print(summary(h)), "Polycentricity among the level 1 and 2 centres")
  expect_identical(as.data.frame(h), s)
  # location coefficients give the primate centre most of the points
  hc <- settlement_hierarchy(s0, region$services, centrality = "location_coefficient")
  expect_equal(as.vector(table(hc$settlements$functional_level)), c(1, 2, 4, 162))
  expect_equal(hc$settlements$centrality, centrality_scores(region$services)$centrality)
  # separate classification arguments for the two levels; no flows
  hu <- settlement_hierarchy(s0, region$services, functional_classes = list(method = "headtail"))
  expect_equal(hu$settlements$functional_level, as.vector(classify_hierarchy(ub, "headtail")))
  expect_null(hu$settlements$pagerank)
  expect_null(hu$agreement)
  expect_null(hu$polycentricity)
  hk <- settlement_hierarchy(s0, region$services, region$flows, integrated_classes = list(k = 3))
  expect_equal(max(hk$settlements$integrated_level), 3)
  expect_equal(max(hk$settlements$functional_level), 4)
  # labels give factor levels, which the agreement, spacing and polycentricity accept
  lab <- list(labels = c("I", "II", "III", "IV"))
  hl <- settlement_hierarchy(s0, region$services, region$flows, functional_classes = lab,
                             integrated_classes = lab)
  expect_s3_class(hl$settlements$functional_level, "factor")
  expect_equal(hl$agreement$kappa, h$agreement$kappa)
  expect_equal(hl$polycentricity$functional_polycentricity, h$polycentricity$functional_polycentricity)
  expect_output(print(hl), "I: 1, II: 6, III: 8, IV: 154")
  # flows only: the integrated level drives the spacing and the polycentricity
  hf <- settlement_hierarchy(s0, flows = region$flows)
  expect_equal(hf$settlements$integrated_level, s$integrated_level)
  expect_false(is.null(hf$settlements$nearest_higher))
  expect_equal(hf$polycentricity$levels_from, "integrated")
  # ids only
  expect_named(settlement_hierarchy(s0["id"])$settlements, "id")
  expect_error(settlement_hierarchy(s0, region$services[-1, ]), "without a row in 'services': R1")
  expect_warning(settlement_hierarchy(s0[-1, ], region$services), "ignored: R1")
  expect_error(settlement_hierarchy(s0, id = "code"), "Column 'code' not found")
  expect_error(settlement_hierarchy(rbind(s0[1:2, ], s0[1, ])), "unique")
  expect_error(settlement_hierarchy(s0, functional_classes = "headtail"), "must be lists")
})

test_that("flow columns can be renamed and a missing weight column is announced once", {
  region <- demo_region()
  s0 <- region$settlements
  fl <- region$flows
  names(fl) <- c("from", "to", "kind", "persons")
  h <- settlement_hierarchy(s0, flows = region$flows)
  h2 <- settlement_hierarchy(s0, flows = fl, sector = "kind", origin = "from", destination = "to",
                             weight = "persons")
  expect_equal(h2$settlements$pagerank, h$settlements$pagerank)
  expect_equal(h2$settlements$integrated_level, h$settlements$integrated_level)
  msgs <- character()
  h3 <- withCallingHandlers(
    settlement_hierarchy(s0, flows = region$flows[c("origin", "destination", "sector")]),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    })
  expect_length(msgs, 1)
  expect_match(msgs, "no column 'weight'")
  expect_equal(h3$flow_system$total_flow, sum(region$flows$origin != region$flows$destination))
  expect_error(settlement_hierarchy(s0, flows = fl, origin = "from", destination = "to", weight = "people"),
               "Column 'people' not found")
})

test_that("numeric settlement ids match across inputs", {
  s <- data.frame(id = c(1e5, 2e5, 3e5, 4e5), population = c(5000, 300, 200, 100))
  sv <- rbind(c(shop = 3, bank = 1), c(1, 0), c(1, 0), c(0, 0))
  rownames(sv) <- c("100000", "200000", "300000", "400000")
  fl <- data.frame(origin = c(2e5, 3e5, 4e5), destination = 1e5, weight = c(10, 5, 2))
  h <- settlement_hierarchy(s, sv, fl, k = 2)
  expect_equal(h$settlements$parent, c(NA, "100000", "100000", "100000"))
  expect_equal(h$settlements$n_functions, c(2L, 1L, 1L, 0L))
})

test_that("flow measures do not depend on the order of the settlements", {
  set.seed(9)
  n <- 12
  od <- matrix(runif(n * n) * (runif(n * n) < 0.4), n, dimnames = list(1:n, 1:n))
  p <- sample(n)
  back <- order(p)
  a <- flow_centrality(od)
  b <- flow_centrality(od[p, p])
  expect_equal(b[back, ], a, ignore_attr = TRUE)
  expect_equal(dominant_flows(od[p, p])[back, ], dominant_flows(od), ignore_attr = TRUE)
  expect_equal(flow_system(od[p, p]), flow_system(od))
})

test_that("sf objects are accepted", {
  skip_if_not_installed("sf")
  region <- demo_region()
  s0 <- region$settlements
  pts <- sf::st_as_sf(s0, coords = c("x", "y"))
  h <- settlement_hierarchy(s0, region$services, region$flows)
  h_sf <- settlement_hierarchy(pts, region$services, region$flows)
  expect_equal(h_sf$settlements$nearest_higher, h$settlements$nearest_higher)
  expect_equal(h_sf$settlements$x, s0$x)
  expect_equal(h_sf$clark_evans$R, h$clark_evans$R)
  top <- s0$true_level <= 2
  expect_equal(huff(pts, pts[top, ], s0$population[top])$P, huff(s0, s0[top, ], s0$population[top])$P)
  sv <- sf::st_as_sf(data.frame(as.data.frame(region$services), id = s0$id, x = s0$x, y = s0$y),
                     coords = c("x", "y"))
  expect_equal(scalogram(sv)$CR, scalogram(region$services)$CR)
})
