## ----setup, include = FALSE---------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>", fig.width = 7, fig.height = 5.2, dpi = 72)

## -----------------------------------------------------------------------------
library(centralplaces)
region <- demo_region()
s <- region$settlements
table(true_level = s$true_level)

## ----map, fig.height = 5.6----------------------------------------------------
tier_col <- c("#B91C1C", "#1D4ED8", "#047857", "grey50")
tier_cex <- c(2.4, 1.6, 1.1, 0.55)
tiers <- c("regional centre", "town", "market village", "village")
op <- par(mar = c(4, 4, 1, 1))
plot(s$x / 1000, s$y / 1000, asp = 1, pch = 19, col = tier_col[s$true_level],
     cex = tier_cex[s$true_level], xlab = "x (km)", ylab = "y (km)")
legend("topleft", legend = tiers, col = tier_col, pch = 19, pt.cex = c(1.6, 1.3, 1, 0.6),
       bty = "n", cex = 0.85)
par(op)

## ----scalogram, fig.height = 6------------------------------------------------
sc <- scalogram(region$services)
sc
plot(sc, main = "Scalogram of the demo region (orange: Guttman errors)")

## -----------------------------------------------------------------------------
n_j <- sc$col_totals
r_i <- sc$row_totals
c(item_based = sum(pmin(n_j, nrow(sc$matrix) - n_j)),
  person_based = sum(pmin(r_i, ncol(sc$matrix) - r_i)))

## -----------------------------------------------------------------------------
lc <- centrality_scores(region$services)
ub <- centrality_scores(region$services, "ubiquity")
head(cbind(lc[, c("id", "n_functions", "n_outlets")], location_coefficient = lc$centrality,
           ubiquity = ub$centrality))

## ----thresholds, fig.width = 5.5, fig.height = 5.5----------------------------
ft <- function_thresholds(region$services, s$population)
ft$planted <- region$functions$threshold
head(ft[order(ft$threshold), c("function_name", "ubiquity", "threshold", "planted", "separable")])
op <- par(mar = c(4, 4, 1, 1))
plot(ft$planted, ft$threshold, log = "xy", pch = ifelse(ft$separable, 1, 19),
     xlab = "Planted threshold", ylab = "Estimated threshold")
abline(0, 1, lty = 2)
par(op)

## -----------------------------------------------------------------------------
compare <- function(score, method) {
  lev <- classify_hierarchy(score, method, k = 4)
  data.frame(levels = paste(table(lev), collapse = " / "), gvf = round(attr(lev, "gvf"), 3),
             kappa = round(hierarchy_agreement(lev, s$true_level)$kappa, 3))
}
rbind(location_fisher = compare(lc$centrality, "fisher"),
      location_headtail = compare(lc$centrality, "headtail"),
      ubiquity_fisher = compare(ub$centrality, "fisher"),
      ubiquity_headtail = compare(ub$centrality, "headtail"))

## -----------------------------------------------------------------------------
share_r1 <- region$services["R1", ] / colSums(region$services)
range(share_r1)
lc$centrality[1] / sum(lc$centrality)

## -----------------------------------------------------------------------------
functional <- classify_hierarchy(ub$centrality, k = 4)
attr(functional, "breaks")
table(functional = functional, true = s$true_level)

## ----ranksize, fig.width = 5.5, fig.height = 4.5------------------------------
rs <- rank_size(setNames(s$population, s$id))
rs
plot(rs)
primacy(s$population)

## -----------------------------------------------------------------------------
ce <- clark_evans(s$x, s$y)
round(unlist(ce[c("r_obs", "r_exp", "R", "z", "p")]), 4)

## -----------------------------------------------------------------------------
sp_true <- attr(nearest_higher(s$x, s$y, s$true_level, s$id), "spacing")
sp_true$ratio <- c(NA, sp_true$spacing[-nrow(sp_true)] / sp_true$spacing[-1])
sp_true
nh <- nearest_higher(s$x, s$y, functional, s$id)
attr(nh, "spacing")
head(nh[order(nh$level), ], 8)

## -----------------------------------------------------------------------------
head(region$flows)
od <- flow_matrix(region$flows, ids = s$id)
c(settlements = nrow(od), total = sum(od), within = sum(diag(od)))

## -----------------------------------------------------------------------------
nod <- dominant_flows(od)
nod
table(depth = nod$depth, true = s$true_level)
table(largest_flow_of_towns_to = nod$target[s$true_level == 2])

## ----nodal, fig.height = 5.6--------------------------------------------------
p <- match(nod$parent, s$id)
has <- !is.na(p)
op <- par(mar = c(4, 4, 1, 1))
plot(s$x / 1000, s$y / 1000, asp = 1, type = "n", xlab = "x (km)", ylab = "y (km)")
segments(s$x[has] / 1000, s$y[has] / 1000, s$x[p[has]] / 1000, s$y[p[has]] / 1000,
         col = grDevices::adjustcolor("grey20", 0.5), lwd = 0.5 + 2 * nod$share[has])
points(s$x / 1000, s$y / 1000, pch = 19, col = tier_col[s$true_level],
       cex = tier_cex[s$true_level])
legend("topleft", legend = tiers, col = tier_col, pch = 19, pt.cex = c(1.6, 1.3, 1, 0.6),
       bty = "n", cex = 0.85)
par(op)

## -----------------------------------------------------------------------------
fc <- flow_centrality(od)
head(fc[order(-fc$pagerank), c("id", "in_degree", "in_strength", "opsahl_in", "pagerank",
                                "authority", "dominance")], 8)
fs <- flow_system(od)
str(fs)

## -----------------------------------------------------------------------------
top <- s$true_level <= 2
s_top <- fc$in_strength[top]
c(functional_polycentricity = 1 - sd(s_top) / sd(c(max(s_top), 0)),
  top_share = max(s_top) / sum(s_top))

## -----------------------------------------------------------------------------
sec <- sector_scores(region$flows, ids = s$id)
sec
sapply(split(as.data.frame(sec$provider), s$true_level), colSums)

## -----------------------------------------------------------------------------
ig <- integrated_degree(sec)
ig
table(integrated = ig$table$level, true = s$true_level)
round(tapply(ig$table$participation, s$true_level, mean, na.rm = TRUE), 2)

## -----------------------------------------------------------------------------
agree <- function(a, b) unlist(hierarchy_agreement(a, b)[c("agreement", "kappa", "spearman")])
round(rbind(functional_vs_true = agree(functional, s$true_level),
            integrated_vs_true = agree(ig$table$level, s$true_level),
            functional_vs_integrated = agree(functional, ig$table$level)), 3)

## ----huff, fig.height = 5.6---------------------------------------------------
centres <- s[top, ]
grid <- expand.grid(x = seq(-32, 32, by = 1) * 1000, y = seq(-32, 32, by = 1) * 1000)
h <- huff(grid, centres, attractiveness = ub$centrality[top], alpha = 1, beta = 2)
h
area_col <- c("#FCA5A5", "#93C5FD", "#86EFAC", "#FDE68A", "#C4B5FD", "#F9A8D4", "#A5F3FC")
z <- matrix(match(h$dominant$centre, centres$id), 65, 65)
op <- par(mar = c(4, 4, 1, 1))
image(seq(-32, 32), seq(-32, 32), z, col = area_col, asp = 1, xlab = "x (km)", ylab = "y (km)")
contour(seq(-32, 32), seq(-32, 32), matrix(h$dominant$probability, 65, 65), add = TRUE,
        levels = c(0.5, 0.75), col = "grey30", labcex = 0.6)
points(s$x / 1000, s$y / 1000, pch = 19, cex = tier_cex[s$true_level],
       col = tier_col[s$true_level])
par(op)

## -----------------------------------------------------------------------------
d_ab <- sqrt(sum((unlist(centres[1, c("x", "y")]) - unlist(centres[2, c("x", "y")]))^2)) / 1000
c(distance = d_ab,
  from_town = breaking_point(d_ab, pop_a = centres$population[1], pop_b = centres$population[2]))

## ----intramax, fig.height = 5.6-----------------------------------------------
im <- intramax(od, k = 7)
im
table(region = im$regions, true_level = s$true_level)
region_col <- c("#1B9E77", "#D95F02", "#7570B3", "#E7298A", "#66A61E", "#E6AB02", "#A6761D")
op <- par(mar = c(4, 4, 1, 1))
plot(s$x / 1000, s$y / 1000, asp = 1, pch = 19, col = region_col[im$regions],
     cex = tier_cex[s$true_level], xlab = "x (km)", ylab = "y (km)")
par(op)

## -----------------------------------------------------------------------------
health <- flow_matrix(region$flows[region$flows$sector == "health", ], ids = s$id)
d_m <- as.matrix(dist(s[c("x", "y")]))
fh <- fit_interaction(health, attractiveness = region$services[, "hospital"], dist = d_m,
                      self = TRUE, min_dist = 1000)
fh

## -----------------------------------------------------------------------------
with_hospital <- which(region$services[, "hospital"] > 0)
pts <- s[c("id", "x", "y")]
p_huff <- huff(pts, pts[with_hospital, ], attractiveness = region$services[with_hospital, "hospital"],
               alpha = 1, beta = 2, min_dist = 1000)$P
full <- matrix(0, nrow(s), nrow(s), dimnames = list(s$id, s$id))
full[, with_hospital] <- round(0.3 * s$population * p_huff)
fit_full <- fit_interaction(full, attractiveness = region$services[, "hospital"], dist = d_m,
                            self = TRUE, min_dist = 1000)
round(c(alpha = fit_full$alpha, beta = fit_full$beta), 3)

## -----------------------------------------------------------------------------
fd <- fit_interaction(full, dist = d_m, model = "doubly", self = TRUE, min_dist = 1000)
fd

## ----accessibility, fig.height = 5.6------------------------------------------
hosp <- data.frame(id = s$id, x = s$x, y = s$y, capacity = region$services[, "hospital"])
hosp <- hosp[hosp$capacity > 0, ]
acc <- accessibility_2sfca(s, hosp, d0 = 15000)
acc
# illustrative linear decay from 1 at the hospital to 0.2 at 15 km
acc_decay <- accessibility_2sfca(s, hosp, d0 = 15000, decay = function(d) 1 - 0.8 * d / 15000)
per_100k <- 1e5 * acc$accessibility$accessibility
shade <- c("grey80", grDevices::hcl.colors(4, "Blues 3", rev = TRUE))
quartiles <- quantile(per_100k[per_100k > 0], c(0.25, 0.5, 0.75))
klass <- ifelse(per_100k == 0, 1, 2 + findInterval(per_100k, quartiles))
op <- par(mar = c(4, 4, 1, 1))
plot(s$x / 1000, s$y / 1000, asp = 1, pch = 19, col = shade[klass],
     cex = tier_cex[s$true_level] + 0.3, xlab = "x (km)", ylab = "y (km)")
points(hosp$x / 1000, hosp$y / 1000, pch = 3, cex = 1.6, lwd = 2, col = "#B91C1C")
par(op)

## -----------------------------------------------------------------------------
c(plain = sum(acc$accessibility$population * acc$accessibility$accessibility),
  with_decay = sum(acc_decay$accessibility$population * acc_decay$accessibility$accessibility))

## -----------------------------------------------------------------------------
u <- hierarchy_uncertainty(region$flows, ids = s$id, n = 200, seed = 1)
u
round(u$breaks, 3)
table(baseline_level = u$units$baseline_level, stable = u$units$p_baseline >= 0.9)
low <- u$units[order(u$units$p_baseline), c("id", "baseline_score", "baseline_level", "p_baseline")]
low$baseline_score <- round(low$baseline_score, 3)
head(low)

## ----hill, fig.width = 5.5, fig.height = 4.5----------------------------------
hl <- hill_alpha(s$population, k = 40)
hl
plot(hl)
hl$kplot[hl$kplot$k %in% c(10, 20, 40, 80, 120), ]

## ----powerlaw, fig.width = 5.5, fig.height = 4.5------------------------------
pl <- power_law_tail(s$population, n_boot = 200, seed = 1)
pl
plot(pl)

## -----------------------------------------------------------------------------
h <- settlement_hierarchy(region$settlements, region$services, region$flows)
h
summary(h)
head(h$settlements[, c("id", "population", "centrality", "functional_level", "pagerank",
                       "parent", "integrated_level", "nearest_higher")])

