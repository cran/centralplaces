#' Two-step floating catchment area accessibility
#'
#' Spatial accessibility of a service (doctors, school places, hospital beds)
#' for every demand point by the two-step floating catchment area (2SFCA)
#' method of Luo and Wang (2003), optionally with distance-decay weights inside
#' the catchment as in the enhanced 2SFCA of Luo and Qi (2009). With
#' populations \eqn{P_k}{P_k}, supply capacities \eqn{S_j}{S_j}, distances
#' \eqn{d}, catchment size \eqn{d_0}{d0} and weights \eqn{w(d)}{w(d)}
#' (\eqn{w = 1}{w = 1} without decay):
#' \deqn{R_j = \frac{S_j}{\sum_{k:\, d_{kj} \le d_0} w(d_{kj})\, P_k}, \qquad
#'   A_i = \sum_{j:\, d_{ij} \le d_0} w(d_{ij})\, R_j .}{R_j = S_j / sum over k with d_kj <= d0 of w(d_kj) P_k;
#'   A_i = sum over j with d_ij <= d0 of w(d_ij) R_j.}
#' Step 1 gives each supply point a supply-to-demand ratio over the population
#' within its catchment; step 2 adds up the ratios of the supply points within
#' reach of each demand point. \eqn{A_i}{A_i} is supply per person (multiply by
#' 1000 for a rate per 1000 residents). When every supply point has
#' population within reach, the accessibility of all residents adds up to the
#' total supply, \eqn{\sum_i P_i A_i = \sum_j S_j}{sum_i P_i A_i = sum_j S_j},
#' with or without decay. A supply point with no population within reach gets
#' the ratio \code{NA} and adds nothing. Distances and weights are held in
#' \eqn{n \times m}{n x m} matrices for \eqn{n} demand and \eqn{m} supply points.
#'
#' @param demand Demand points: a data frame (or 'sf' object) with columns
#'   \code{x}, \code{y} and the population column, and optionally \code{id}.
#' @param supply Supply points in the same form, with the capacity column.
#' @param d0 Catchment size, in the unit of the distances; \code{Inf} puts
#'   every supply point within reach of every demand point.
#' @param dist Optional matrix of distances (demand points x supply points),
#'   for example travel times; coordinates are then not needed. Rows and
#'   columns are taken in the order of the rows of \code{demand} and
#'   \code{supply}; their names are not used.
#' @param decay Optional distance-decay function: it takes a vector of
#'   distances (all at most \code{d0}) and returns weights \eqn{\ge 0}{>= 0}.
#'   \code{NULL} gives weight 1 inside the catchment.
#' @param population,capacity Name of the population column of \code{demand}
#'   and of the capacity column of \code{supply}, or numeric vectors with one
#'   value per row.
#' @return An object of class \code{cp_2sfca}, a list with
#'   \item{accessibility}{data frame of \code{id}, \code{population} and
#'     \code{accessibility} \eqn{A_i}{A_i} for each demand point (also returned
#'     by \code{as.data.frame()});}
#'   \item{supply}{data frame of \code{id}, \code{capacity},
#'     \code{demand_in_reach} (the weighted population in the catchment) and
#'     \code{ratio} \eqn{R_j}{R_j} for each supply point;}
#'   \item{d0, decay}{the catchment size and whether a decay function was
#'     used.}
#'   \code{print()} returns \code{x} invisibly.
#' @references
#' Luo, W. and Wang, F. (2003). Measures of spatial accessibility to health
#' care in a GIS environment: synthesis and a case study in the Chicago
#' region. *Environment and Planning B*, 30(6), 865-884.
#' \doi{10.1068/b29120}
#'
#' Luo, W. and Qi, Y. (2009). An enhanced two-step floating catchment area
#' (E2SFCA) method for measuring spatial accessibility to primary care
#' physicians. *Health and Place*, 15(4), 1100-1107.
#' \doi{10.1016/j.healthplace.2009.06.002}
#' @seealso [huff()]
#' @examples
#' demand <- data.frame(id = c("a", "b", "c"), x = c(0, 4, 10), y = 0,
#'                      population = c(100, 200, 300))
#' clinics <- data.frame(id = c("p", "q"), x = c(1, 9), y = 0, capacity = c(2, 3))
#' acc <- accessibility_2sfca(demand, clinics, d0 = 5)
#' acc$accessibility
#' # the accessibility of all residents adds up to the total supply
#' sum(acc$accessibility$population * acc$accessibility$accessibility)
#' # a linear decay inside the catchment (illustrative weights)
#' accessibility_2sfca(demand, clinics, d0 = 5, decay = function(d) 1 - d / 10)$accessibility
#' @export
accessibility_2sfca <- function(demand, supply, d0, dist = NULL, decay = NULL,
                                population = "population", capacity = "capacity") {
  dm <- read_points(demand, "demand", need_xy = is.null(dist), weights = FALSE)
  sp <- read_points(supply, "supply", need_xy = is.null(dist), weights = FALSE)
  if (anyNA(sp$id) || anyDuplicated(sp$id)) {
    stop(sprintf("Supply ids must be unique; duplicated: %s.", list_ids(sp$id[duplicated(sp$id)])),
         call. = FALSE)
  }
  pop <- point_sizes(demand, population, "population", "demand")
  cap <- point_sizes(supply, capacity, "capacity", "supply")
  n <- length(dm$id)
  m <- length(sp$id)
  if (!(is.numeric(d0) && length(d0) == 1L && identical(as.numeric(d0), Inf))) d0 <- check_number(d0, "d0", 0)
  if (d0 <= 0) stop("'d0' must be positive.", call. = FALSE)
  if (is.null(dist)) {
    D <- sqrt(outer(dm$x, sp$x, "-")^2 + outer(dm$y, sp$y, "-")^2)
  } else {
    D <- as.matrix(dist)
    if (!is.numeric(D) || !identical(dim(D), c(n, m)) || any(!is.finite(D)) || any(D < 0)) {
      stop(sprintf("'dist' must be a %d x %d matrix of finite distances >= 0.", n, m), call. = FALSE)
    }
  }
  inside <- D <= d0
  W <- matrix(0, n, m)
  if (is.null(decay)) {
    W[inside] <- 1
  } else {
    if (!is.function(decay)) stop("'decay' must be a function of distance (or NULL).", call. = FALSE)
    wv <- decay(D[inside])
    if (!is.numeric(wv) || length(wv) != sum(inside) || any(!is.finite(wv)) || any(wv < 0)) {
      stop("'decay' must return one finite weight >= 0 per distance.", call. = FALSE)
    }
    W[inside] <- wv
  }
  reach <- drop(crossprod(W, pop))
  ratio <- ifelse(reach > 0, cap / ifelse(reach > 0, reach, 1), NA_real_)
  acc <- drop(W %*% ifelse(is.na(ratio), 0, ratio))
  structure(list(accessibility = data.frame(id = dm$id, population = pop, accessibility = acc,
                                            stringsAsFactors = FALSE),
                 supply = data.frame(id = sp$id, capacity = cap, demand_in_reach = reach, ratio = ratio,
                                     stringsAsFactors = FALSE),
                 d0 = d0, decay = !is.null(decay)),
            class = "cp_2sfca")
}

# Population or capacity of every point: a column name or a numeric vector.
point_sizes <- function(p, size, what, name) {
  if (is.character(size) && length(size) == 1L) {
    p <- drop_geometry(if (is.matrix(p)) as.data.frame(p) else p)
    if (!size %in% names(p)) stop(sprintf("Column '%s' not found in '%s'.", size, name), call. = FALSE)
    v <- p[[size]]
  } else {
    v <- size
  }
  rows <- if (is.matrix(p) || is.data.frame(p)) nrow(p) else length(v)
  if (!is.numeric(v) || length(v) != rows || any(!is.finite(v)) || any(v < 0)) {
    stop(sprintf("The %s of '%s' must be finite numbers >= 0, one per row.", what, name), call. = FALSE)
  }
  as.numeric(v)
}

#' @rdname accessibility_2sfca
#' @param x A \code{cp_2sfca} object.
#' @param ... Not used.
#' @export
print.cp_2sfca <- function(x, ...) {
  a <- x$accessibility
  cat(sprintf("Two-step floating catchment area accessibility%s, catchment %s\n",
              if (x$decay) " with distance decay" else "", format(x$d0)))
  cat(sprintf("  %d demand points, %d supply points (%d without population in reach)\n",
              nrow(a), nrow(x$supply), sum(is.na(x$supply$ratio))))
  tot <- sum(a$population)
  cat(sprintf("  population-weighted mean accessibility = %s; %s %% of the population has zero accessibility\n",
              format(signif(if (tot > 0) sum(a$population * a$accessibility) / tot else NA_real_, 4)),
              num(if (tot > 0) 100 * sum(a$population[a$accessibility == 0]) / tot else NA_real_, 1)))
  invisible(x)
}

#' @rdname accessibility_2sfca
#' @param row.names,optional Not used; present for compatibility with the
#'   generic.
#' @export
as.data.frame.cp_2sfca <- function(x, row.names = NULL, optional = FALSE, ...) {
  x$accessibility
}
