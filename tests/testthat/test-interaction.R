# Poisson flows from a production-constrained model with alpha = 1.2 and beta = 2.
sim_flows <- function(n = 40, alpha = 1.2, beta = 2, total = 3000, self = FALSE, min_dist = 500, seed = 7) {
  set.seed(seed)
  xy <- cbind(runif(n), runif(n)) * 30000
  d <- as.matrix(dist(xy))
  A <- runif(n, 1, 10)
  dd <- d
  diag(dd) <- min_dist
  u <- outer(rep(1, n), A^alpha) * dd^-beta
  if (!self) diag(u) <- 0
  mu <- total * u / rowSums(u)
  od <- matrix(rpois(n * n, mu), n, dimnames = list(seq_len(n), seq_len(n)))
  list(od = od, A = A, d = d, xy = xy)
}

test_that("the production-constrained fit recovers planted parameters and keeps outflows", {
  s <- sim_flows()
  fit <- fit_interaction(s$od, s$A, s$d)
  expect_s3_class(fit, "cp_interaction")
  expect_true(fit$converged)
  expect_lt(abs(fit$alpha - 1.2), 4 * fit$coefficients$se[1])
  expect_lt(abs(fit$beta - 2), 4 * fit$coefficients$se[2])
  expect_equal(unname(rowSums(fit$fitted)), unname(rowSums(s$od)), tolerance = 1e-8)
  # the Huff probabilities are the fitted shares
  expect_equal(fit$P, fit$fitted / rowSums(fit$fitted), tolerance = 1e-10)
  expect_equal(fit$n_pairs, 40L * 39L)
  # Poisson data: dispersion near 1; a good fit
  expect_gt(fit$dispersion, 0.7)
  expect_lt(fit$dispersion, 1.3)
  expect_gt(fit$pseudo_r2, 0.9)
  expect_output(print(fit), "production-constrained")
})

test_that("the production-constrained fit equals glm with one dummy per origin", {
  s <- sim_flows(n = 25, seed = 3)
  fit <- fit_interaction(s$od, s$A, s$d)
  pairs <- which(row(s$od) != col(s$od), arr.ind = TRUE)
  long <- data.frame(y = s$od[pairs], origin = factor(pairs[, 1]), la = log(s$A[pairs[, 2]]),
                     ld = log(s$d[pairs]))
  g <- glm(y ~ origin + la + ld, family = poisson, data = long)
  cf <- coef(summary(g))
  expect_equal(fit$alpha, unname(cf["la", 1]), tolerance = 1e-7)
  expect_equal(fit$beta, -unname(cf["ld", 1]), tolerance = 1e-7)
  expect_equal(fit$coefficients$se, unname(cf[c("la", "ld"), 2]), tolerance = 1e-6)
  expect_equal(fit$fitted[pairs], unname(fitted(g)), tolerance = 1e-6)
  expect_equal(fit$deviance, g$deviance, tolerance = 1e-7)
})

test_that("with flows within settlements the probabilities equal huff()", {
  s <- sim_flows(n = 20, self = TRUE, seed = 11)
  fit <- fit_interaction(s$od, s$A, s$d, self = TRUE, min_dist = 500)
  expect_lt(abs(fit$alpha - 1.2), 4 * fit$coefficients$se[1])
  ids <- data.frame(id = rownames(s$od))
  h <- huff(ids, ids, attractiveness = s$A, alpha = fit$alpha, beta = fit$beta, dist = s$d, min_dist = 500)
  expect_equal(unname(fit$P), unname(h$P), tolerance = 1e-10)
})

test_that("the unconstrained model recovers the mass exponent and equals glm", {
  set.seed(21)
  n <- 30
  xy <- cbind(runif(n), runif(n)) * 30000
  d <- as.matrix(dist(xy))
  A <- runif(n, 1, 10)
  M <- runif(n, 100, 5000)
  mu <- exp(-2) * outer(M^0.8, A^1.1) * d^-1.5
  diag(mu) <- 0
  od <- matrix(rpois(n * n, mu * 1e4), n)
  fit <- fit_interaction(od, A, d, mass = M, model = "unconstrained")
  expect_lt(abs(fit$gamma - 0.8), 4 * fit$coefficients$se[2])
  expect_lt(abs(fit$alpha - 1.1), 4 * fit$coefficients$se[3])
  expect_lt(abs(fit$beta - 1.5), 4 * fit$coefficients$se[4])
  pairs <- which(row(od) != col(od), arr.ind = TRUE)
  g <- glm(od[pairs] ~ log(M[pairs[, 1]]) + log(A[pairs[, 2]]) + log(d[pairs]), family = poisson)
  expect_equal(unname(coef(g))[c(2, 3)], c(fit$gamma, fit$alpha), tolerance = 1e-8)
  expect_equal(fit$pseudo_r2, 1 - g$deviance / g$null.deviance, tolerance = 1e-8)
  expect_output(print(fit), "unconstrained")
})

test_that("interaction inputs are checked", {
  s <- sim_flows(n = 10)
  expect_error(fit_interaction(s$od, s$A, s$d, model = "unconstrained"), "needs 'mass'")
  expect_error(fit_interaction(s$od, rep(2, 10), s$d), "must vary")
  expect_error(fit_interaction(s$od, s$A, s$d[1:5, 1:5]), "10 x 10")
  expect_error(fit_interaction(s$od, s$A[1:9], s$d), "one value per settlement")
  A0 <- s$A
  A0[3] <- 0
  expect_warning(fit <- fit_interaction(s$od, A0, s$d), "without attractiveness")
  expect_equal(unname(fit$P[, 3]), rep(0, 10))
  # a dist object works and names are used
  expect_equal(fit_interaction(s$od, s$A, dist(s$xy))$alpha, fit_interaction(s$od, s$A, s$d)$alpha)
})

test_that("distance names are positions or settlement ids, never silently both", {
  s <- sim_flows(n = 15, seed = 5)
  ref <- fit_interaction(s$od, s$A, s$d)
  # numeric ids 1..n listed in another order
  p <- c(4, 9, 1, 15, 2, 12, 7, 3, 11, 6, 14, 8, 13, 5, 10)
  od <- s$od[p, p]
  dp <- as.matrix(dist(s$xy[p, ]))  # names 1..n are positions here
  expect_error(fit_interaction(od, s$A[p], dp), "unname")
  expect_equal(fit_interaction(od, s$A[p], unname(dp))$alpha, ref$alpha, tolerance = 1e-8)
  expect_equal(fit_interaction(od, s$A[p], dist(s$xy[p, ]))$beta, ref$beta, tolerance = 1e-8)
  # named by settlement id in a third order: put in the order of od
  q <- rev(p)
  expect_equal(fit_interaction(od, s$A[p], s$d[q, q])$alpha, ref$alpha, tolerance = 1e-8)
  dq <- dist(s$xy[q, ])
  attr(dq, "Labels") <- as.character(q)
  expect_equal(fit_interaction(od, s$A[p], dq)$beta, ref$beta, tolerance = 1e-8)
  # character ids: the names 1..n of as.matrix(dist()) are positions
  odc <- s$od
  dimnames(odc) <- list(paste0("v", 1:15), paste0("v", 1:15))
  expect_equal(fit_interaction(odc, s$A, as.matrix(dist(s$xy)))$alpha, ref$alpha, tolerance = 1e-8)
  dw <- s$d
  dimnames(dw) <- list(paste0("w", 1:15), paste0("w", 1:15))
  expect_error(fit_interaction(odc, s$A, dw), "not the settlement ids")
})

test_that("the production fit stops when the estimate does not exist", {
  set.seed(4)
  n <- 15
  xy <- cbind(runif(n), runif(n)) * 10000
  d <- as.matrix(dist(xy))
  A <- runif(n, 1, 10)
  # every origin sends all its trips to its best destination under alpha = 1 and beta = 2
  score <- matrix(log(A), n, n, byrow = TRUE) - 2 * log(d)
  diag(score) <- -Inf
  od <- matrix(0, n, n)
  od[cbind(1:n, max.col(score, ties.method = "first"))] <- 10
  expect_error(fit_interaction(od, A, d), "no finite estimate")
  # every origin sends all its trips to its nearest destination
  dn <- d
  diag(dn) <- Inf
  near <- matrix(0, n, n)
  near[cbind(1:n, max.col(-dn, ties.method = "first"))] <- 10
  expect_error(fit_interaction(near, A, d), "no finite estimate")
  # one destination per origin cannot be told apart
  expect_error(fit_interaction(matrix(c(0, 3, 4, 0), 2), c(1, 2), matrix(c(0, 1, 1, 0), 2)), "vary")
})

test_that("unconstrained fits take non-integer flows and stop when terms are aliased", {
  set.seed(21)
  n <- 20
  xy <- cbind(runif(n), runif(n)) * 30000
  d <- as.matrix(dist(xy))
  A <- runif(n, 1, 10)
  M <- runif(n, 100, 5000)
  mu <- exp(-2) * outer(M^0.8, A^1.1) * d^-1.5
  diag(mu) <- 0
  od <- matrix(rpois(n * n, mu * 1e4), n) * 0.37
  expect_no_warning(fit <- fit_interaction(od, A, d, mass = M, model = "unconstrained"))
  pairs <- which(row(od) != col(od), arr.ind = TRUE)
  g <- suppressWarnings(glm(od[pairs] ~ log(M[pairs[, 1]]) + log(A[pairs[, 2]]) + log(d[pairs]), family = poisson))
  expect_equal(fit$coefficients$se, unname(coef(summary(g))[, 2]), tolerance = 1e-6)
  expect_equal(fit$coefficients$se_quasi, fit$coefficients$se * sqrt(fit$dispersion))
  expect_error(fit_interaction(matrix(c(0, 3, 4, 0), 2), c(1, 2), matrix(c(0, 1, 1, 0), 2), mass = c(10, 20),
                               model = "unconstrained"), "cannot tell")
})

test_that("ignored inputs and dropped trips are announced", {
  s <- sim_flows(n = 10, self = TRUE, seed = 2)
  expect_warning(fit_interaction(s$od, s$A, s$d, mass = runif(10)), "'mass' is ignored")
  A0 <- s$A
  A0[3] <- 0
  od <- s$od
  od[-3, 3] <- 0
  od[3, 3] <- 4
  expect_warning(fit_interaction(od, A0, s$d, self = TRUE, min_dist = 500), "trips within them")
  expect_no_warning(fit_interaction(od, A0, s$d))
  expect_equal(fit_interaction(s$od, s$A, s$d, self = TRUE, min_dist = 500)$min_dist, 500)
})

# The pair-vector form of the production-constrained fit used before the matrix form (grouped sums
# over the pairs, sorted by origin), kept here as an independent route to the same estimates.
long_production_fit <- function(y, origin, la, ld, tol = 1e-10) {
  X <- cbind(la, -ld)
  grp <- factor(origin)
  out_tot <- as.vector(rowsum(y, grp))
  moments <- function(theta) {
    eta <- drop(X %*% theta)
    m <- as.vector(tapply(eta, grp, max))[as.integer(grp)]
    e <- exp(eta - m)
    p <- e / as.vector(rowsum(e, grp))[as.integer(grp)]
    xbar <- rowsum(p * X, grp)
    s11 <- as.vector(rowsum(p * X[, 1]^2, grp))
    s12 <- as.vector(rowsum(p * X[, 1] * X[, 2], grp))
    s22 <- as.vector(rowsum(p * X[, 2]^2, grp))
    info <- matrix(c(sum(out_tot * (s11 - xbar[, 1]^2)), rep(sum(out_tot * (s12 - xbar[, 1] * xbar[, 2])), 2),
                     sum(out_tot * (s22 - xbar[, 2]^2))), 2)
    list(p = p, g = colSums(y * X) - colSums(out_tot * xbar), info = info)
  }
  loglik <- function(theta) {
    eta <- drop(X %*% theta)
    m <- as.vector(tapply(eta, grp, max))[as.integer(grp)]
    sum(y * (eta - log(as.vector(rowsum(exp(eta - m), grp)))[as.integer(grp)] - m))
  }
  # Newton-Raphson with step halving
  theta <- c(0, 0)
  for (it in 1:100) {
    mo <- moments(theta)
    step <- solve(mo$info, mo$g)
    while (loglik(theta + step) < loglik(theta)) step <- step / 2
    theta <- theta + step
    if (max(abs(step)) < tol) break
  }
  mo <- moments(theta)
  list(theta = theta, se = sqrt(diag(solve(mo$info))), mu = out_tot[as.integer(grp)] * mo$p)
}

test_that("the matrix form of the production-constrained fit equals the pair-vector form", {
  for (seed in 1:3) {
    s <- sim_flows(n = c(20, 35, 50)[seed], self = seed == 3, seed = seed)
    A <- s$A
    if (seed == 2) A[c(3, 7)] <- 0
    fit <- suppressWarnings(fit_interaction(s$od, A, s$d, self = seed == 3, min_dist = 500))
    dd <- s$d
    diag(dd) <- 500
    pairs <- which(outer(rep(TRUE, nrow(s$od)), A > 0) & (seed == 3 | row(s$od) != col(s$od)), arr.ind = TRUE)
    pairs <- pairs[order(pairs[, 1], pairs[, 2]), ]
    ref <- long_production_fit(s$od[pairs], pairs[, 1], log(A[pairs[, 2]]), log(dd[pairs]))
    expect_equal(fit$coefficients$estimate, ref$theta, tolerance = 1e-12)
    expect_equal(fit$coefficients$se, ref$se, tolerance = 1e-10)
    expect_equal(fit$fitted[pairs], ref$mu, tolerance = 1e-10)
  }
})

test_that("the attraction-constrained fit equals glm with one dummy per destination", {
  set.seed(5)
  n <- 15
  xy <- cbind(runif(n), runif(n)) * 30000
  d <- as.matrix(dist(xy))
  M <- runif(n, 100, 5000)
  # every destination draws its inflow from the origins by M_i^0.9 d_ij^-1.8
  v <- outer(M^0.9, rep(1, n)) * d^-1.8
  diag(v) <- 0
  od <- matrix(rpois(n * n, t(t(v) / colSums(v) * round(runif(n, 200, 2000)))), n)
  fit <- fit_interaction(od, dist = d, mass = M, model = "attraction")
  pairs <- which(row(od) != col(od), arr.ind = TRUE)
  long <- data.frame(y = od[pairs], dest = factor(pairs[, 2]), lm = log(M[pairs[, 1]]), ld = log(d[pairs]))
  g <- glm(y ~ 0 + dest + lm + ld, family = poisson, data = long)
  cf <- coef(summary(g))
  expect_equal(c(fit$gamma, fit$beta), c(cf["lm", 1], -cf["ld", 1]), tolerance = 1e-8)
  expect_equal(fit$coefficients$se, unname(cf[c("lm", "ld"), 2]), tolerance = 1e-6)
  expect_equal(fit$fitted[pairs], unname(fitted(g)), tolerance = 1e-7)
  expect_equal(fit$deviance, g$deviance, tolerance = 1e-8)
  expect_true(is.na(fit$alpha))
  # every destination keeps its observed inflow; P holds the fitted shares of every origin
  expect_equal(unname(colSums(fit$fitted)), colSums(od), tolerance = 1e-10)
  expect_equal(fit$P, fit$fitted / rowSums(fit$fitted), tolerance = 1e-12)
  expect_output(print(fit), "attraction-constrained")
})

test_that("the doubly constrained fit equals glm with origin and destination dummies", {
  set.seed(8)
  n <- 15
  xy <- cbind(runif(n), runif(n)) * 30000
  d <- as.matrix(dist(xy))
  mu <- 20 * outer(runif(n, 1, 5), runif(n, 1, 5)) * (d / 10000)^-1.5
  diag(mu) <- 0
  od <- matrix(rpois(n * n, mu), n)
  fit <- fit_interaction(od, dist = d, model = "doubly")
  pairs <- which(row(od) != col(od), arr.ind = TRUE)
  long <- data.frame(y = od[pairs], o = factor(pairs[, 1]), dest = factor(pairs[, 2]), ld = log(d[pairs]))
  ctrl <- glm.control(epsilon = 1e-12, maxit = 100)
  g <- glm(y ~ 0 + o + dest + ld, family = poisson, data = long, control = ctrl)
  expect_equal(fit$beta, -coef(g)[["ld"]], tolerance = 1e-8)
  expect_equal(fit$coefficients$se, coef(summary(g))["ld", 2], tolerance = 1e-6)
  expect_equal(fit$fitted[pairs], unname(fitted(g)), tolerance = 1e-7)
  expect_equal(fit$deviance, g$deviance, tolerance = 1e-8)
  # the null model is independence: origin and destination effects only
  g0 <- glm(y ~ 0 + o + dest, family = poisson, data = long, control = ctrl)
  expect_equal(fit$null_deviance, g0$deviance, tolerance = 1e-8)
  # both margins are kept, and the fitted trips have the observed total log distance
  expect_equal(unname(rowSums(fit$fitted)), rowSums(od), tolerance = 1e-10)
  expect_equal(unname(colSums(fit$fitted)), colSums(od), tolerance = 1e-8)
  expect_equal(sum(fit$fitted * log(d + diag(n))), sum(od * log(d + diag(n))), tolerance = 1e-8)
  expect_equal(fit$P, fit$fitted / rowSums(fit$fitted), tolerance = 1e-12)
  expect_true(is.na(fit$alpha) && is.na(fit$gamma))
  # flows within settlements, with an internal distance
  od2 <- od
  diag(od2) <- rpois(n, 50)
  fit2 <- fit_interaction(od2, dist = d, model = "doubly", self = TRUE, min_dist = 500)
  dd <- d
  diag(dd) <- 500
  all_pairs <- which(od2 >= 0, arr.ind = TRUE)
  long2 <- data.frame(y = od2[all_pairs], o = factor(all_pairs[, 1]), dest = factor(all_pairs[, 2]),
                      ld = log(dd[all_pairs]))
  g2 <- glm(y ~ 0 + o + dest + ld, family = poisson, data = long2, control = ctrl)
  expect_equal(fit2$beta, -coef(g2)[["ld"]], tolerance = 1e-8)
  expect_equal(fit2$coefficients$se, coef(summary(g2))["ld", 2], tolerance = 1e-6)
  expect_output(print(fit2), "doubly constrained")
})

test_that("the doubly constrained fit recovers a planted beta", {
  set.seed(11)
  n <- 60
  xy <- cbind(runif(n), runif(n)) * 50000
  d <- as.matrix(dist(xy))
  K <- d^-1.5
  diag(K) <- 0
  mu <- outer(runif(n, 1, 3), runif(n, 1, 3)) * K
  od <- matrix(rpois(n * n, mu / sum(mu) * 30000), n)
  fit <- fit_interaction(od, dist = d, model = "doubly")
  expect_true(fit$converged)
  expect_lt(abs(fit$beta - 1.5), 4 * fit$coefficients$se)
  # an origin without outflow and a destination without inflow are left out
  od[2, ] <- 0
  od[, 5] <- 0
  fit <- fit_interaction(od, dist = d, model = "doubly")
  expect_equal(sum(fit$fitted[2, ]) + sum(fit$fitted[, 5]), 0)
  expect_equal(fit$n_pairs, 59L * 59L - 58L)
  expect_equal(unname(rowSums(fit$P)), rep(1, n))
})

test_that("constrained models stop without a finite estimate and check their inputs", {
  # four pairs of neighbours that only visit each other: the cheapest pattern the margins allow
  x <- rep(c(0, 1), 4) + rep(0:3 * 100, each = 2)
  d <- as.matrix(dist(cbind(x, 0)))
  od <- matrix(0, 8, 8)
  for (k in seq(1, 8, 2)) od[k, k + 1] <- od[k + 1, k] <- 10
  expect_error(fit_interaction(od, dist = d, model = "doubly"), "no finite estimate")
  expect_error(fit_interaction(od, dist = d, mass = 1:8, model = "attraction"), "no finite estimate")
  expect_error(fit_interaction(od, 1:8, d), "no finite estimate")
  # with some trips between the pairs the estimate exists
  expect_gt(fit_interaction(od + 0.5 * (row(od) != col(od)), dist = d, model = "doubly")$beta, 0)
  # two settlements: the distance is absorbed by the origin and destination effects
  expect_error(fit_interaction(matrix(c(0, 3, 4, 0), 2), dist = matrix(c(0, 1, 1, 0), 2), model = "doubly"),
               "do not vary enough")
  s <- sim_flows(n = 10)
  expect_error(fit_interaction(s$od, dist = s$d, model = "attraction"), "needs 'mass'")
  expect_error(fit_interaction(s$od, dist = s$d), "needs 'attractiveness'")
  expect_error(fit_interaction(s$od, dist = s$d, mass = rep(3, 10), model = "attraction"), "must vary")
  expect_warning(fit_interaction(s$od, s$A, s$d, model = "doubly"), "'attractiveness' is ignored")
  expect_warning(fit_interaction(s$od, dist = s$d, mass = s$A, model = "doubly"), "'mass' is ignored")
  M0 <- s$A
  M0[4] <- 0
  expect_warning(fit_interaction(s$od, dist = s$d, mass = M0, model = "attraction"), "origins without mass")
})

# glm() with origin and destination dummies on the pairs between different settlements
doubly_glm <- function(od, d) {
  keep <- row(od) != col(od)
  rows <- which(rowSums(od * keep) > 0)
  cols <- which(colSums(od * keep) > 0)
  pairs <- which(keep[rows, cols], arr.ind = TRUE)
  long <- data.frame(y = od[rows, cols][pairs], o = factor(pairs[, 1]), dest = factor(pairs[, 2]),
                     ld = log(d[rows, cols][pairs]))
  g <- suppressWarnings(glm(y ~ 0 + o + dest + ld, family = poisson, data = long,
                            control = glm.control(epsilon = 1e-13, maxit = 500)))
  c(beta = -coef(g)[["ld"]], se = coef(summary(g))["ld", 2])
}

test_that("the doubly constrained fit converges for tight clusters with a steep decay", {
  # 40 settlements in 8 tight clusters, decay exponent 4: the balancing factors converge slowly
  # by proportional fitting alone (nearly block-diagonal decay matrix)
  set.seed(2)
  n <- 40
  centres <- cbind(runif(8), runif(8)) * 50000
  xy <- centres[sample.int(8, n, TRUE), ] + matrix(rnorm(2 * n, 0, 1500), n)
  d <- as.matrix(dist(xy))
  dd <- d
  diag(dd) <- 1
  mu <- outer(rlnorm(n, 0, 0.5), rlnorm(n, 0, 0.5)) * dd^-4
  diag(mu) <- 0
  od <- matrix(rpois(n * n, mu / sum(mu) * 2000), n)
  expect_no_warning(fit <- fit_interaction(od, dist = d, model = "doubly"))
  expect_true(fit$converged)
  ref <- doubly_glm(od, d)
  expect_equal(fit$beta, ref[["beta"]], tolerance = 1e-6)
  expect_equal(fit$coefficients$se, ref[["se"]], tolerance = 1e-5)
  expect_equal(unname(colSums(fit$fitted)), colSums(od), tolerance = 1e-8)
})

test_that("the doubly constrained fit handles trips that almost separate", {
  # four pairs of neighbours with a trace of trips between the pairs: a large but finite beta
  x <- rep(c(0, 1), 4) + rep(0:3 * 100, each = 2)
  d <- as.matrix(dist(cbind(x, 0)))
  od <- matrix(0, 8, 8)
  for (k in seq(1, 8, 2)) od[k, k + 1] <- od[k + 1, k] <- 10
  od <- od + 1e-6 * (row(od) != col(od))
  expect_no_warning(fit <- fit_interaction(od, dist = d, model = "doubly"))
  expect_true(fit$converged)
  ref <- doubly_glm(od, d)
  expect_equal(fit$beta, ref[["beta"]], tolerance = 1e-8)
  expect_equal(fit$coefficients$se, ref[["se"]], tolerance = 1e-4)
  expect_error(fit_interaction(od, dist = d, model = "doubly", tol = 0), "'tol' must be positive")
})
