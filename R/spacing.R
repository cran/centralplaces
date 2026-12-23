#' Clark-Evans nearest-neighbour ratio
#'
#' Compares the mean distance from each settlement to its nearest neighbour
#' with the mean expected under complete spatial randomness at the same
#' density (Clark and Evans 1954):
#' \deqn{\bar r_{\mathrm{obs}} = \frac{1}{n} \sum_i d_i, \qquad
#'   \bar r_{\mathrm{exp}} = \frac{1}{2 \sqrt{\rho}}, \qquad
#'   R = \frac{\bar r_{\mathrm{obs}}}{\bar r_{\mathrm{exp}}}, \qquad
#'   z = \frac{\bar r_{\mathrm{obs}} - \bar r_{\mathrm{exp}}}{0.26136 / \sqrt{n \rho}}}{r_obs = mean
#'   nearest-neighbour distance, r_exp = 1 / (2 sqrt(rho)), R = r_obs / r_exp,
#'   z = (r_obs - r_exp) / (0.26136 / sqrt(n rho))}
#' with density \eqn{\rho = n / A}{rho = n / A}. \eqn{R = 1}{R = 1} for a random
#' pattern, \eqn{R < 1}{R < 1} for clustering and \eqn{R > 1}{R > 1} for a regular
#' spacing, up to 2.1491 for a triangular (hexagonal) lattice; a square lattice
#' gives 2. No edge correction is made, so settlements near the edge of the
#' study area, whose nearest neighbour may lie outside it, push \eqn{R}{R} up.
#' Distances are computed in blocks of rows: time is \eqn{O(n^2)}{O(n^2)},
#' memory linear.
#'
#' @param x,y Projected coordinates (for example metres).
#' @param area Study area in the squared unit of the coordinates; default the
#'   area of the convex hull of the settlements.
#' @return A list with \code{n}, \code{area}, \code{density}, \code{r_obs},
#'   \code{r_exp}, \code{R}, \code{se} (standard error of
#'   \eqn{\bar r_{\mathrm{obs}}}{r_obs}), \code{z} and \code{p} (two-sided).
#' @references
#' Clark, P. J. and Evans, F. C. (1954). Distance to nearest neighbor as a
#' measure of spatial relationships in populations. *Ecology*, 35(4), 445-453.
#' \doi{10.2307/1931034}
#' @seealso [nearest_higher()]
#' @examples
#' # square lattice with 1 km spacing: R = 2
#' g <- expand.grid(x = 1:10 * 1000, y = 1:10 * 1000)
#' clark_evans(g$x, g$y, area = 100 * 1000^2)$R
#'
#' s <- demo_region()$settlements
#' clark_evans(s$x, s$y)[c("r_obs", "r_exp", "R", "p")]
#' @export
clark_evans <- function(x, y, area = NULL) {
  check_xy(x, y)
  n <- length(x)
  if (n < 2L) stop("At least two settlements are needed.", call. = FALSE)
  if (is.null(area)) {
    area <- hull_area(x, y)
    if (!(area > 0)) stop("The convex hull has no area (collinear points); give 'area'.", call. = FALSE)
  } else {
    area <- check_number(area, "area", 0)
    if (area <= 0) stop("'area' must be positive.", call. = FALSE)
  }
  nn <- nearest_point(x, y, x, y, exclude = seq_len(n))
  density <- n / area
  r_obs <- mean(nn$dist)
  r_exp <- 1 / (2 * sqrt(density))
  se <- 0.26136 / sqrt(n * density)
  z <- (r_obs - r_exp) / se
  list(n = n, area = area, density = density, r_obs = r_obs, r_exp = r_exp, R = r_obs / r_exp,
       se = se, z = z, p = 2 * stats::pnorm(-abs(z)))
}

#' Nearest higher-order centre
#'
#' For every settlement, the nearest settlement of a strictly higher order
#' (smaller level number) and its distance. In a central place system the
#' distance to the nearest higher-order centre grows with the order of the
#' centre, and so does the spacing of centres of the same order: in
#' Christaller's (1966) marketing principle (\eqn{K = 3}{K = 3}) the spacing
#' grows by \eqn{\sqrt 3}{sqrt(3)} from one level to the next.
#'
#' Distances are computed in blocks of rows: time is \eqn{O(n^2)}{O(n^2)},
#' memory linear.
#'
#' @inheritParams clark_evans
#' @param level Level of each settlement, 1 = highest (as returned by
#'   [classify_hierarchy()]); settlements with a missing level are skipped.
#' @param ids Settlement ids; default \code{1..n}.
#' @return A data frame in input order with \code{id}, \code{level},
#'   \code{nearest_higher} (id of the nearest higher-order centre, \code{NA}
#'   at the top level), \code{higher_level} (its level) and \code{distance}.
#'   Attribute \code{spacing} is a data frame with, for each level \eqn{L}, the
#'   number \code{n} of settlements of level \eqn{L} or higher and the mean
#'   nearest-neighbour distance \code{spacing} among them.
#' @references
#' Christaller, W. (1966). *Central Places in Southern Germany*. Translated by
#' C. W. Baskin. Prentice-Hall.
#' @seealso [clark_evans()]
#' @examples
#' s <- demo_region()$settlements
#' nh <- nearest_higher(s$x, s$y, s$true_level, ids = s$id)
#' head(nh)
#' attr(nh, "spacing")
#' @export
nearest_higher <- function(x, y, level, ids = NULL) {
  check_xy(x, y)
  n <- length(x)
  if (length(level) != n) stop("'level' must have one value per settlement.", call. = FALSE)
  lev <- if (is.factor(level)) as.integer(level) else level
  if (!is.numeric(lev)) stop("'level' must be numeric (or a factor of ordered levels).", call. = FALSE)
  if (is.null(ids)) ids <- seq_len(n)
  if (length(ids) != n) stop("'ids' must have one value per settlement.", call. = FALSE)
  higher <- rep(NA_integer_, n)
  dist <- rep(NA_real_, n)
  lv <- sort(unique(lev[!is.na(lev)]))
  for (L in lv[-1L]) {
    from <- which(lev == L)
    to <- which(lev < L)
    nn <- nearest_point(x[from], y[from], x[to], y[to])
    higher[from] <- to[nn$index]
    dist[from] <- nn$dist
  }
  spacing <- vapply(lv, function(L) {
    set <- which(lev <= L)
    if (length(set) < 2L) return(NA_real_)
    mean(nearest_point(x[set], y[set], x[set], y[set], exclude = seq_along(set))$dist)
  }, 0)
  out <- data.frame(id = ids, level = lev, nearest_higher = ids[higher], higher_level = lev[higher],
                    distance = dist, stringsAsFactors = FALSE)
  attr(out, "spacing") <- data.frame(level = lv, n = vapply(lv, function(L) sum(lev <= L, na.rm = TRUE), 0L),
                                     spacing = spacing)
  out
}
