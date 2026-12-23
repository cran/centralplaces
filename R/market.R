#' Huff market areas
#'
#' Probability that people at each demand point use each centre, by the
#' gravity model of Huff (1964):
#' \deqn{P_{ij} = \frac{A_j^{\alpha}\, d_{ij}^{-\beta}}{\sum_k A_k^{\alpha}\, d_{ik}^{-\beta}},}{P_ij = A_j^alpha d_ij^-beta / sum_k A_k^alpha d_ik^-beta,}
#' with \eqn{A_j}{A_j} the attractiveness of centre \eqn{j} (outlets, floor
#' space, population, a centrality score) and \eqn{d_{ij}}{d_ij} the distance.
#' Huff (1964) used the attractiveness itself (\eqn{\alpha = 1}{alpha = 1}); the
#' exponent \eqn{\alpha}{alpha} on attractiveness is a later generalisation of
#' his model.
#' A demand point that coincides with a centre would have an infinite
#' utility, so zero distances are replaced by \code{min_dist}, by default half
#' the smallest positive distance in the matrix (a stand-in for the internal
#' distance of a settlement). The expected patronage of centre \eqn{j} is
#' \eqn{\sum_i w_i P_{ij}}{sum_i w_i P_ij} with demand weights \eqn{w_i}{w_i}
#' (population). The probabilities are computed on the log scale, so large
#' exponents do not underflow. Time and memory are \eqn{O(n m)}{O(n m)} for
#' \eqn{n} demand points and \eqn{m} centres.
#'
#' @param demand Demand points: a data frame (or 'sf' object) with columns
#'   \code{x}, \code{y} and optionally \code{weight} and \code{id}, or a
#'   two-column coordinate matrix. 'sf' POINT geometries supply the
#'   coordinates when \code{x} and \code{y} are missing.
#' @param centres Centres, in the same form (\code{weight} is not used); their
#'   ids must be unique.
#' @param attractiveness Attractiveness \eqn{A_j \ge 0}{A_j >= 0} of each centre
#'   (at least one positive).
#' @param alpha Exponent of attractiveness, \eqn{\ge 0}{>= 0}.
#' @param beta Distance-decay exponent, \eqn{\ge 0}{>= 0}.
#' @param dist Optional matrix of distances (demand points x centres), for
#'   example network distances or travel times; coordinates are then not
#'   needed. Rows and columns are taken in the order of the rows of
#'   \code{demand} and \code{centres}; their names are not used.
#' @param min_dist Distance used in place of zero distances.
#' @return An object of class \code{cp_huff}, a list with
#'   \item{P}{matrix of probabilities, demand points x centres (rows sum to 1);}
#'   \item{patronage}{expected users of each centre;}
#'   \item{dominant}{data frame of \code{id}, \code{centre} (the most likely
#'     centre) and \code{probability} for each demand point (also returned by
#'     \code{as.data.frame()});}
#'   \item{alpha, beta, min_dist}{the parameters used.}
#'   \code{print()} returns \code{x} invisibly.
#' @references
#' Huff, D. L. (1964). Defining and estimating a trading area. *Journal of
#' Marketing*, 28(3), 34-38. \doi{10.2307/1249154}
#' @seealso [breaking_point()]
#' @examples
#' demand <- data.frame(x = c(0, 4, 6, 10), y = 0, weight = c(100, 50, 50, 100))
#' centres <- data.frame(id = c("A", "B"), x = c(0, 10), y = 0)
#' h <- huff(demand, centres, attractiveness = c(4, 1))
#' round(h$P, 3)
#' h$patronage
#'
#' region <- demo_region()
#' s <- region$settlements
#' top <- s[s$true_level <= 2, ]
#' h <- huff(s, top, attractiveness = top$population)
#' table(h$dominant$centre)
#' @export
huff <- function(demand, centres, attractiveness, alpha = 1, beta = 2, dist = NULL, min_dist = NULL) {
  dm <- read_points(demand, "demand", need_xy = is.null(dist))
  ct <- read_points(centres, "centres", need_xy = is.null(dist), weights = FALSE)
  n <- length(dm$id)
  m <- length(ct$id)
  if (anyNA(ct$id) || anyDuplicated(ct$id)) {
    stop(sprintf("Centre ids must be unique; duplicated: %s.", list_ids(ct$id[duplicated(ct$id)])),
         call. = FALSE)
  }
  alpha <- check_number(alpha, "alpha", 0)
  beta <- check_number(beta, "beta", 0)
  if (!is.numeric(attractiveness) || length(attractiveness) != m || any(!is.finite(attractiveness)) ||
      any(attractiveness < 0) || !any(attractiveness > 0)) {
    stop(sprintf("'attractiveness' must give %d finite values >= 0 (one per centre, at least one positive).", m),
         call. = FALSE)
  }
  if (is.null(dist)) {
    D <- sqrt(outer(dm$x, ct$x, "-")^2 + outer(dm$y, ct$y, "-")^2)
  } else {
    D <- as.matrix(dist)
    if (!is.numeric(D) || !identical(dim(D), c(n, m)) || any(!is.finite(D)) || any(D < 0)) {
      stop(sprintf("'dist' must be a %d x %d matrix of finite distances >= 0.", n, m), call. = FALSE)
    }
  }
  if (is.null(min_dist)) {
    pos <- D[D > 0]
    if (!length(pos)) stop("All distances are zero; give 'min_dist'.", call. = FALSE)
    min_dist <- min(pos) / 2
  } else {
    min_dist <- check_number(min_dist, "min_dist", 0)
    if (min_dist <= 0) stop("'min_dist' must be positive.", call. = FALSE)
  }
  D[D == 0] <- min_dist
  la <- if (alpha == 0) rep(0, m) else alpha * log(attractiveness)
  lu <- matrix(la, n, m, byrow = TRUE) - beta * log(D)
  lu <- lu - apply(lu, 1L, max)
  U <- exp(lu)
  P <- U / rowSums(U)
  dimnames(P) <- list(dm$id, ct$id)
  best <- max.col(P, ties.method = "first")
  structure(list(P = P, patronage = colSums(dm$w * P),
                 dominant = data.frame(id = dm$id, centre = ct$id[best], probability = P[cbind(seq_len(n), best)],
                                       stringsAsFactors = FALSE),
                 alpha = alpha, beta = beta, min_dist = min_dist),
            class = "cp_huff")
}

# Points as a list of id, x, y and weight from a data frame, sf object or matrix.
read_points <- function(p, name, need_xy = TRUE, weights = TRUE) {
  if (is.matrix(p)) {
    if (!is.numeric(p) || ncol(p) < 2L) stop(sprintf("'%s' must have x and y columns.", name), call. = FALSE)
    cn <- colnames(p)
    p <- data.frame(x = p[, if (!is.null(cn) && "x" %in% cn) "x" else 1L],
                    y = p[, if (!is.null(cn) && "y" %in% cn) "y" else 2L],
                    row.names = rownames(p))
  }
  if (!is.data.frame(p)) stop(sprintf("'%s' must be a data frame, an 'sf' object or a matrix.", name), call. = FALSE)
  xy <- sf_xy(p)
  p <- drop_geometry(p)
  n <- nrow(p)
  if (!n) stop(sprintf("'%s' has no rows.", name), call. = FALSE)
  id <- if ("id" %in% names(p)) id_chr(p[["id"]]) else row.names(p)
  x <- if ("x" %in% names(p)) p[["x"]] else if (!is.null(xy)) xy[, 1L] else NULL
  y <- if ("y" %in% names(p)) p[["y"]] else if (!is.null(xy)) xy[, 2L] else NULL
  if (need_xy) {
    if (is.null(x) || is.null(y)) stop(sprintf("'%s' needs columns x and y.", name), call. = FALSE)
    check_xy(x, y)
  }
  w <- if (weights && "weight" %in% names(p)) p[["weight"]] else rep(1, n)
  if (!is.numeric(w) || any(!is.finite(w)) || any(w < 0)) {
    stop(sprintf("Column 'weight' of '%s' must hold finite values >= 0.", name), call. = FALSE)
  }
  list(id = id, x = x, y = y, w = as.numeric(w))
}

#' @rdname huff
#' @param x A \code{cp_huff} object.
#' @param ... Not used.
#' @export
print.cp_huff <- function(x, ...) {
  cat(sprintf("Huff model: %d demand points, %d centres (alpha = %s, beta = %s)\n",
              nrow(x$P), ncol(x$P), format(x$alpha), format(x$beta)))
  pat <- sort(x$patronage, decreasing = TRUE)
  shown <- first_n(names(pat), 8L)
  cat("  expected patronage:", paste0(shown, " ", format(round(pat[shown], 1), trim = TRUE), collapse = ", "),
      if (length(pat) > 8L) ", ..." else "", "\n")
  invisible(x)
}

#' @rdname huff
#' @param row.names,optional Not used; present for compatibility with the
#'   generic.
#' @export
as.data.frame.cp_huff <- function(x, row.names = NULL, optional = FALSE, ...) {
  x$dominant
}

#' Breaking point between two centres
#'
#' Converse's (1949) breaking point of the law of retail gravitation: the
#' place between centres A and B where their pulls are equal lies at distance
#' \deqn{d_B = \frac{d_{AB}}{1 + \sqrt{P_A / P_B}}}{d_B = d_AB / (1 + sqrt(P_A / P_B))}
#' from B. The larger centre pushes the breaking point towards the smaller
#' one; for equal populations it lies half-way.
#'
#' @param d Distance between the two centres.
#' @param pop_a,pop_b Populations (or other masses) of A and B, positive.
#' @return Distance of the breaking point from B (vectorised over all
#'   arguments with the usual recycling).
#' @references
#' Converse, P. D. (1949). New laws of retail gravitation. *Journal of
#' Marketing*, 14(3), 379-384. \doi{10.2307/1248191}
#' @seealso [huff()]
#' @examples
#' breaking_point(30, 250000, 25000)  # km from the smaller town
#' breaking_point(c(10, 20), 1000, 1000)
#' @export
breaking_point <- function(d, pop_a, pop_b) {
  if (!is.numeric(d) || !is.numeric(pop_a) || !is.numeric(pop_b)) {
    stop("'d', 'pop_a' and 'pop_b' must be numeric.", call. = FALSE)
  }
  if (any(d < 0, na.rm = TRUE)) stop("'d' must be >= 0.", call. = FALSE)
  if (any(pop_a <= 0, na.rm = TRUE) || any(pop_b <= 0, na.rm = TRUE)) {
    stop("'pop_a' and 'pop_b' must be positive.", call. = FALSE)
  }
  d / (1 + sqrt(pop_a / pop_b))
}
