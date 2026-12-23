#' Intramax functional regions
#'
#' Hierarchical aggregation of an interaction matrix into functional regions
#' by the Intramax procedure of Masser and Brown (1975). Starting from the
#' settlements, each step merges the two regions \eqn{a} and \eqn{b} that
#' maximise
#' \deqn{I_{ab} = \frac{T_{ab}}{O_a D_b} + \frac{T_{ba}}{O_b D_a},}{I_ab = T_ab / (O_a D_b) + T_ba / (O_b D_a),}
#' where \eqn{T_{ab}}{T_ab} is the flow from region \eqn{a} to region \eqn{b} and
#' \eqn{O}, \eqn{D} are the row and column totals (outflow and inflow) of the
#' current, aggregated matrix. The totals include flows within a region (the
#' diagonal); the objective uses only the flows between the two regions. After
#' a merge, the rows and the columns of the two regions are added, so flows
#' between them become flows within the new region. The interaction is
#' measured relative to the size of both regions, so small regions with strong
#' mutual flows merge first.
#'
#' The procedure uses the flows alone and has no contiguity constraint, so a
#' region need not be a connected area. Trips within a settlement (the
#' diagonal of \code{od}) count in its totals; to leave them out, set the
#' diagonal to zero before the call (\code{diag(od) <- 0}). Flows between
#' settlements that have been merged always count in the totals of their
#' region.
#'
#' A term with no flow is 0; it is never undefined, because a positive flow
#' implies positive totals. Regions without flows to each other therefore
#' have an objective of 0, and when no remaining pair exchanges flow the
#' remaining regions are merged in the order of their first settlement, with
#' objective 0, so the tree is complete; cutting the tree above those merges
#' gives regions that are not linked by any flow. Ties go to the pair with the
#' first settlement in matrix order.
#'
#' The objective of every pair is kept in an \eqn{n \times n}{n x n} matrix, and
#' the best partner of each region is cached, so a step usually costs
#' \eqn{O(n)}; the worst case is \eqn{O(n^2)} per step, and memory is
#' \eqn{O(n^2)}{O(n^2)}.
#'
#' @param od Square origin-destination matrix of flows, as from [flow_matrix()]
#'   (origins in rows, destinations in columns).
#' @param k Optional number of regions; the regions are then returned in
#'   \code{regions}.
#' @return An object of class \code{cp_intramax}, a list with
#'   \item{merge}{\eqn{(n - 1) \times 2}{(n - 1) x 2} matrix of the merges in
#'     the convention of [stats::hclust()]: a negative entry \eqn{-i} is
#'     settlement \eqn{i}, a positive entry \eqn{s} the region formed at step
#'     \eqn{s};}
#'   \item{objective}{the objective \eqn{I_{ab}}{I_ab} of each merge;}
#'   \item{labels}{the settlement ids;}
#'   \item{order}{an order of the settlements for drawing the tree;}
#'   \item{regions}{with \code{k}: the region (1 to \code{k}, numbered in the
#'     order of their first settlement) of every settlement, named by id;}
#'   \item{k}{the number of regions asked for.}
#'   \code{as.hclust()} turns the result into an \code{hclust} object with
#'   the merge step as height: cutting it into \code{k} groups with
#'   \code{cutree()} gives the same regions, and \code{plot()} draws the
#'   tree. \code{print()} returns \code{x} invisibly.
#' @references
#' Masser, I. and Brown, P. J. B. (1975). Hierarchical aggregation procedures
#' for interaction data. *Environment and Planning A*, 7(5), 509-523.
#' \doi{10.1068/a070509}
#' @seealso [dominant_flows()], [flow_matrix()]
#' @examples
#' # two groups of three settlements with strong flows inside each group
#' od <- matrix(1, 6, 6, dimnames = list(letters[1:6], letters[1:6]))
#' od[1:3, 1:3] <- 20
#' od[4:6, 4:6] <- 20
#' im <- intramax(od, k = 2)
#' im$regions
#'
#' region <- demo_region()
#' od <- flow_matrix(region$flows, ids = region$settlements$id)
#' im <- intramax(od, k = 7)
#' table(im$regions)
#' @export
intramax <- function(od, k = NULL) {
  od <- check_flow_matrix(od)
  n <- nrow(od)
  if (n < 2L) stop("At least two settlements are needed.", call. = FALSE)
  if (!is.null(k)) k <- check_number(k, "k", 1, n, integer = TRUE)
  ids <- rownames(od)
  flows <- od
  out_tot <- rowSums(flows)
  in_tot <- colSums(flows)
  # objective of every pair: share[i, j] = T_ij / (O_i D_j), 0 without flow
  share <- flows / outer(out_tot, in_tot)
  share[flows <= 0] <- 0
  obj <- share + t(share)
  diag(obj) <- -Inf
  best <- max.col(obj, ties.method = "first")
  best_val <- obj[cbind(seq_len(n), best)]
  node <- -seq_len(n)
  active <- rep(TRUE, n)
  merge <- matrix(0L, n - 1L, 2L)
  value <- numeric(n - 1L)
  pair_row <- function(a) {
    r <- ifelse(flows[a, ] > 0, flows[a, ] / (out_tot[a] * in_tot), 0) +
      ifelse(flows[, a] > 0, flows[, a] / (out_tot * in_tot[a]), 0)
    r[!active] <- -Inf
    r[a] <- -Inf
    r
  }
  for (s in seq_len(n - 1L)) {
    a <- which.max(best_val)
    b <- best[a]
    if (b < a) {
      tmp <- a
      a <- b
      b <- tmp
    }
    value[s] <- obj[a, b]
    pair <- c(node[a], node[b])
    merge[s, ] <- if (all(pair < 0)) pair[order(-pair)] else if (any(pair < 0)) pair[order(pair > 0)] else sort(pair)
    # region b joins region a: add rows and columns, then drop b
    flows[a, ] <- flows[a, ] + flows[b, ]
    flows[, a] <- flows[, a] + flows[, b]
    flows[b, ] <- 0
    flows[, b] <- 0
    out_tot[a] <- out_tot[a] + out_tot[b]
    in_tot[a] <- in_tot[a] + in_tot[b]
    out_tot[b] <- 0
    in_tot[b] <- 0
    active[b] <- FALSE
    node[a] <- s
    if (s == n - 1L) break
    obj[b, ] <- -Inf
    obj[, b] <- -Inf
    row_a <- pair_row(a)
    obj[a, ] <- row_a
    obj[, a] <- row_a
    best_val[b] <- -Inf
    best[a] <- which.max(row_a)
    best_val[a] <- row_a[best[a]]
    # other regions: rescan those whose best partner was a or b, compare the rest with a
    others <- which(active)
    others <- others[others != a]
    rescan <- others[best[others] == a | best[others] == b]
    keep <- others[!(best[others] == a | best[others] == b)]
    if (length(rescan)) {
      best[rescan] <- max.col(obj[rescan, , drop = FALSE], ties.method = "first")
      best_val[rescan] <- obj[cbind(rescan, best[rescan])]
    }
    gain <- keep[obj[keep, a] > best_val[keep] | (obj[keep, a] == best_val[keep] & a < best[keep])]
    best[gain] <- a
    best_val[gain] <- obj[gain, a]
  }
  structure(list(merge = merge, objective = value, labels = ids, order = merge_order(merge),
                 regions = if (!is.null(k)) stats::setNames(cut_merges(merge, n, k), ids),
                 k = k),
            class = "cp_intramax")
}

# Leaf order of an hclust-style merge matrix, for drawing the tree.
merge_order <- function(merge) {
  m <- nrow(merge)
  if (!m) return(1L)
  out <- integer(0)
  stack <- m
  while (length(stack)) {
    top <- stack[length(stack)]
    stack <- stack[-length(stack)]
    if (top < 0) {
      out <- c(out, -top)
    } else {
      stack <- c(stack, merge[top, 2L], merge[top, 1L])
    }
  }
  out
}

# Regions after the first n - k merges, numbered by their first settlement.
cut_merges <- function(merge, n, k) {
  parent <- seq_len(n)
  find <- function(x) {
    while (parent[x] != x) x <- parent[x]
    x
  }
  leaf <- integer(nrow(merge))
  first_leaf <- function(e) if (e < 0) -e else leaf[e]
  for (s in seq_len(nrow(merge))) leaf[s] <- first_leaf(merge[s, 1L])
  for (s in seq_len(n - k)) {
    ra <- find(first_leaf(merge[s, 1L]))
    rb <- find(first_leaf(merge[s, 2L]))
    if (ra != rb) parent[max(ra, rb)] <- min(ra, rb)
  }
  roots <- vapply(seq_len(n), find, 0L)
  match(roots, unique(roots))
}

#' @rdname intramax
#' @param x A \code{cp_intramax} object.
#' @param ... Not used.
#' @export
print.cp_intramax <- function(x, ...) {
  n <- length(x$labels)
  cat(sprintf("Intramax aggregation of %d settlements (%d merges)\n", n, nrow(x$merge)))
  lab <- function(e) if (e < 0) x$labels[-e] else paste0("step ", e)
  shown <- seq_len(min(5L, nrow(x$merge)))
  for (s in shown) {
    cat(sprintf("  step %d: %s + %s (objective %s)\n", s, lab(x$merge[s, 1L]), lab(x$merge[s, 2L]),
                formatC(x$objective[s], digits = 3, format = "g")))
  }
  if (nrow(x$merge) > length(shown)) cat("  ...\n")
  if (!is.null(x$regions)) {
    cat(sprintf("  %s: %s\n", count_of(x$k, "region"),
                paste0(names(table(x$regions)), " (", table(x$regions), ")", collapse = ", ")))
  }
  invisible(x)
}

#' @rdname intramax
#' @importFrom stats as.hclust
#' @export
as.hclust.cp_intramax <- function(x, ...) {
  structure(list(merge = x$merge, height = seq_len(nrow(x$merge)), order = x$order, labels = x$labels,
                 method = "intramax", call = match.call(), dist.method = NULL),
            class = "hclust")
}
