#' Flow matrix from a table of flows
#'
#' Builds the origin-destination matrix of flows of people (trips to schools,
#' clinics, markets or offices, from a survey or from mobile-phone data).
#' Rows are origins, columns destinations. Duplicated origin-destination pairs
#' are summed; flows within a settlement (origin = destination) stay on the
#' diagonal.
#'
#' The matrix is dense: memory grows with the square of the number of
#' settlements (about 72 MB for 3000 settlements).
#'
#' @param flows Data frame with one row per flow (an 'sf' object is accepted;
#'   its geometry is dropped).
#' @param ids Settlement ids, in the order wanted for the matrix; default the
#'   sorted ids found in \code{flows}. Flows from or to an id not in \code{ids}
#'   are an error.
#' @param origin,destination Names of the origin and destination columns.
#' @param weight Name of the weight column (number of persons or trips). With
#'   \code{weight = NULL} every row counts as one trip; when the default column
#'   \code{"weight"} is absent, every row counts as one trip as well and a
#'   message says so.
#' @param sector Optional name of a sector column; one matrix per sector is
#'   then returned.
#' @return A square numeric matrix with settlement ids as row and column
#'   names, or, with \code{sector}, a named list of such matrices (sectors in
#'   sorted order).
#' @seealso [dominant_flows()], [flow_centrality()], [flow_system()],
#'   [sector_scores()]
#' @examples
#' fl <- data.frame(origin = c("a", "a", "b", "c", "a"),
#'                  destination = c("b", "b", "a", "a", "a"),
#'                  weight = c(10, 5, 3, 8, 20))
#' flow_matrix(fl)
#' region <- demo_region()
#' od <- flow_matrix(region$flows, ids = region$settlements$id)
#' dim(od)
#' names(flow_matrix(region$flows, ids = region$settlements$id, sector = "sector"))
#' @export
flow_matrix <- function(flows, ids = NULL, origin = "origin", destination = "destination",
                        weight = "weight", sector = NULL) {
  f <- parse_flows(flows, ids, origin, destination, weight, sector)
  n <- length(f$ids)
  build <- function(rows) {
    M <- matrix(0, n, n, dimnames = list(f$ids, f$ids))
    if (length(rows)) {
      key <- (f$d[rows] - 1) * n + f$o[rows]
      s <- rowsum(f$w[rows], key)
      M[as.numeric(rownames(s))] <- s[, 1L]
    }
    M
  }
  if (is.null(sector)) return(build(seq_along(f$o)))
  sectors <- sort(unique(f$sector), method = "radix")
  stats::setNames(lapply(sectors, function(s) build(which(f$sector == s))), sectors)
}

#' Dominant flows and nodal regions
#'
#' The graph-theoretic nodal regions of Nystuen and Dacey (1961). With
#' \eqn{F}{F} the origin-destination matrix \code{od}, the largest outflow of
#' each settlement \eqn{i} goes to
#' \eqn{j^{*} = \arg\max_{j \ne i} F_{ij}}{j* = argmax over j != i of F_ij}
#' (ties: the larger destination, then the first). Settlement \eqn{i} is
#' subordinate to \eqn{j^{*}}{j*} when
#' \deqn{F_{ij^{*}} > 0, \qquad \mathrm{size}(j^{*}) > \mathrm{size}(i), \qquad
#'   \frac{F_{ij^{*}}}{\sum_{j \ne i} F_{ij}} \ge \mathrm{min\_share};}{F_ij* > 0,
#'   size(j*) > size(i) and F_ij* / sum over j != i of F_ij >= min_share;}
#' otherwise it is a dominant (terminal) centre. Following parents climbs to
#' ever larger settlements, so the parent links form a forest whose trees are
#' the nodal regions, each rooted at a terminal centre.
#'
#' By default the size of a settlement is the flow it receives from other
#' settlements (its column sum without the diagonal), as in Nystuen and Dacey
#' (1961); population or a centrality score can be used instead. With
#' \code{self = TRUE} flows within a settlement count in the default size and
#' in the denominator of the share.
#'
#' A settlement that receives no flow from others (size 0) is subordinate to
#' the destination of its largest outflow, as the rule of Nystuen and Dacey
#' implies. In a comparison on the demo region, the function
#' \code{nodal_flows()} of 'flows' gave the same parents for the settlements
#' that receive flow, but left out the settlements that receive none, because
#' its dominance test divides by the settlement's own inflow.
#'
#' @param od Square origin-destination matrix of flows, as from [flow_matrix()]
#'   (origins in rows, destinations in columns).
#' @param size Optional size of every settlement: a vector in matrix order, or
#'   named by settlement id (the names must then cover every settlement).
#' @param self Count flows within a settlement (the diagonal)?
#' @param min_share Smallest share of the outflow that the largest flow must
#'   carry for a settlement to be subordinate, in \[0, 1\].
#' @return A data frame of class \code{cp_nodal} with one row per settlement:
#'   \code{id}, \code{parent} (the dominant centre it is subordinate to,
#'   \code{NA} for a terminal centre), \code{target} (destination of its
#'   largest outflow), \code{flow} and \code{share} (that flow and its share
#'   of the outflow), \code{size}, \code{terminal}, \code{region} (the terminal
#'   centre at the root of its tree) and \code{depth} (1 for a terminal
#'   centre, 2 for its direct subordinates, and so on). \code{print()} returns
#'   \code{x} invisibly.
#' @references
#' Nystuen, J. D. and Dacey, M. F. (1961). A graph theory interpretation of
#' nodal regions. *Papers of the Regional Science Association*, 7(1), 29-42.
#' \doi{10.1007/BF01969070}
#' @seealso [flow_matrix()], [flow_centrality()]
#' @examples
#' # b and c send most of their trips to a, d to b, e to a
#' od <- matrix(0, 5, 5, dimnames = list(letters[1:5], letters[1:5]))
#' od["b", "a"] <- 30; od["c", "a"] <- 20; od["c", "b"] <- 5
#' od["d", "b"] <- 12; od["d", "a"] <- 4; od["e", "a"] <- 6; od["a", "b"] <- 8
#' dominant_flows(od)
#' @export
dominant_flows <- function(od, size = NULL, self = FALSE, min_share = 0) {
  od <- check_flow_matrix(od)
  min_share <- check_number(min_share, "min_share", 0, 1)
  ids <- rownames(od)
  n <- nrow(od)
  off <- od
  diag(off) <- 0
  size <- if (is.null(size)) unname(colSums(if (self) od else off)) else match_vector(size, ids, "size")
  if (any(!is.finite(size))) stop("'size' must be finite.", call. = FALSE)
  out_total <- unname(rowSums(if (self) od else off))
  mx <- apply(off, 1L, max)
  # among the largest outflows of a row, take the destination with the largest size
  S <- matrix(size, n, n, byrow = TRUE)
  S[off != mx | off <= 0] <- -Inf
  target <- max.col(S, ties.method = "first")
  target[mx <= 0] <- NA_integer_
  flow <- ifelse(is.na(target), 0, mx)
  share <- ifelse(out_total > 0, flow / out_total, NA_real_)
  sub <- !is.na(target) & size[ifelse(is.na(target), 1L, target)] > size & !is.na(share) &
    share >= min_share
  parent <- ifelse(sub, target, NA_integer_)
  region <- integer(n)
  depth <- integer(n)
  # parents are strictly larger, so visiting by decreasing size meets every parent first
  for (i in order(-size)) {
    if (is.na(parent[i])) {
      region[i] <- i
      depth[i] <- 1L
    } else {
      region[i] <- region[parent[i]]
      depth[i] <- depth[parent[i]] + 1L
    }
  }
  out <- data.frame(id = ids, parent = ids[parent], target = ids[target], flow = flow, share = share,
                    size = size, terminal = !sub, region = ids[region], depth = depth,
                    stringsAsFactors = FALSE)
  class(out) <- c("cp_nodal", "data.frame")
  out
}

#' @rdname dominant_flows
#' @param x A \code{cp_nodal} object.
#' @param n Number of rows of the table to print.
#' @param ... Not used.
#' @export
print.cp_nodal <- function(x, n = 10L, ...) {
  term <- x$id[x$terminal]
  cat(sprintf("Nodal regions (dominant flows): %d settlements, %s, depth up to %d\n",
              nrow(x), count_of(length(term), "terminal centre"), if (nrow(x)) max(x$depth) else 0L))
  if (length(term)) {
    members <- table(factor(x$region, levels = term))
    members <- sort(members, decreasing = TRUE)
    shown <- first_n(names(members), 12L)
    cat("  region sizes:", paste0(shown, " (", members[shown], ")", collapse = ", "),
        if (length(members) > 12L) ", ..." else "", "\n")
  }
  d <- x
  class(d) <- "data.frame"
  print(first_rows(d, n))
  if (nrow(d) > n) cat(sprintf("  ... %d more rows\n", nrow(d) - n))
  invisible(x)
}

first_rows <- function(d, n) d[seq_len(min(nrow(d), n)), , drop = FALSE]

#' Flow centrality of settlements
#'
#' Node-level measures of a weighted, directed origin-destination matrix
#' \eqn{F}{F} (argument \code{od}, origins in rows). Without \code{self} the
#' diagonal is set to zero first.
#' * Degree and strength: \eqn{k^{in}_i}{k_in} and \eqn{k^{out}_i}{k_out} count the
#'   settlements sending flow to and receiving flow from \eqn{i};
#'   \eqn{s^{in}_i = \sum_j F_{ji}}{s_in = column sum} and
#'   \eqn{s^{out}_i = \sum_j F_{ij}}{s_out = row sum}; \code{net_flow} is
#'   \eqn{s^{in} - s^{out}}{s_in - s_out} (Freeman 1978 for the concepts).
#' * \code{opsahl_in}: \eqn{(k^{in}_i)^{1 - \alpha} (s^{in}_i)^{\alpha}}{k_in^(1 - alpha) s_in^alpha}, the
#'   degree centrality of Opsahl et al. (2010) that rewards both many
#'   origins and large flows (\eqn{\alpha = 0}{alpha = 0}: degree,
#'   \eqn{\alpha = 1}{alpha = 1}: strength).
#' * \code{pagerank} (Brin and Page 1998): stationary distribution of a walk
#'   that follows flows with probability \eqn{d} (\code{damping}) and jumps to
#'   a random settlement otherwise; settlements without outflow jump
#'   uniformly. \eqn{x_j = (1 - d)/n + d \left(\sum_i x_i F_{ij}/s^{out}_i +
#'   \sum_{i: s^{out}_i = 0} x_i / n\right)}{x_j = (1 - d)/n + d (sum_i x_i F_ij / s_out_i
#'   + sum over dangling i of x_i / n)}, solved by power iteration; the scores
#'   sum to 1 and equal those of \code{igraph::page_rank()} with weights.
#' * \code{hub} and \code{authority} (Kleinberg 1999): principal eigenvectors
#'   of \eqn{F F^{\top}}{F F'} and \eqn{F^{\top} F}{F' F}, scaled to a maximum of 1,
#'   by power iteration; a hub sends flow to strong authorities and an
#'   authority receives flow from strong hubs. When the leading eigenvalue is
#'   not unique (for example in disconnected systems with identical parts) the
#'   scores are not unique either.
#' * \code{dominance}: \eqn{s^{in}_i / \bar{s}^{in}}{s_in / mean(s_in)}, the dominance
#'   index of Limtanakool et al. (2007); values above 1 mark settlements that
#'   attract more than the average.
#'
#' Time is \eqn{O(n^2)}{O(n^2)} per iteration on the dense matrix.
#'
#' @inheritParams dominant_flows
#' @param alpha Tuning parameter of the Opsahl degree, in \[0, 1\].
#' @param damping PageRank damping factor in (0, 1).
#' @param tol Convergence tolerance of the power iterations (sum of absolute
#'   changes for PageRank, largest change for the hub and authority scores).
#' @param max_iter Largest number of iterations; a warning is given when it is
#'   reached.
#' @return A data frame with one row per settlement. Its columns are the
#'   \code{id}; the degrees \code{in_degree} and \code{out_degree}; the
#'   strengths \code{in_strength} and \code{out_strength} and their
#'   difference \code{net_flow}; the Opsahl degree \code{opsahl_in}; the
#'   scores \code{pagerank}, \code{hub} and \code{authority}; and the
#'   \code{dominance}.
#' @references
#' Brin, S. and Page, L. (1998). The anatomy of a large-scale hypertextual Web
#' search engine. *Computer Networks and ISDN Systems*, 30(1-7), 107-117.
#' \doi{10.1016/S0169-7552(98)00110-X}
#'
#' Freeman, L. C. (1978). Centrality in social networks: conceptual
#' clarification. *Social Networks*, 1(3), 215-239.
#' \doi{10.1016/0378-8733(78)90021-7}
#'
#' Kleinberg, J. M. (1999). Authoritative sources in a hyperlinked environment.
#' *Journal of the ACM*, 46(5), 604-632. \doi{10.1145/324133.324140}
#'
#' Limtanakool, N., Dijst, M. and Schwanen, T. (2007). A theoretical framework
#' and methodology for characterising national urban systems on the basis of
#' flows of people: empirical evidence for France and Germany. *Urban Studies*,
#' 44(11), 2123-2145.
#' \doi{10.1080/00420980701518990}
#'
#' Opsahl, T., Agneessens, F. and Skvoretz, J. (2010). Node centrality in
#' weighted networks: generalizing degree and shortest paths. *Social
#' Networks*, 32(3), 245-251. \doi{10.1016/j.socnet.2010.03.006}
#' @seealso [flow_system()], [dominant_flows()]
#' @examples
#' region <- demo_region()
#' od <- flow_matrix(region$flows, ids = region$settlements$id)
#' fc <- flow_centrality(od)
#' top <- order(-fc$pagerank)[1:6]
#' fc[top, c("id", "in_degree", "in_strength", "pagerank", "dominance")]
#' sum(fc$pagerank)
#' @export
flow_centrality <- function(od, self = FALSE, alpha = 0.5, damping = 0.85, tol = 1e-10, max_iter = 1000) {
  od <- check_flow_matrix(od)
  alpha <- check_number(alpha, "alpha", 0, 1)
  damping <- check_number(damping, "damping", 0, 1)
  if (damping <= 0 || damping >= 1) stop("'damping' must lie strictly between 0 and 1.", call. = FALSE)
  tol <- check_number(tol, "tol", 0)
  max_iter <- check_number(max_iter, "max_iter", 1, integer = TRUE)
  if (!self) diag(od) <- 0
  A <- od > 0
  k_in <- unname(colSums(A))
  k_out <- unname(rowSums(A))
  s_in <- unname(colSums(od))
  s_out <- unname(rowSums(od))
  pr <- pagerank_scores(od, damping, tol, max_iter)
  hits <- hits_power(od, tol, max_iter)
  data.frame(id = rownames(od), in_degree = as.integer(k_in), out_degree = as.integer(k_out),
             in_strength = s_in, out_strength = s_out, net_flow = s_in - s_out,
             opsahl_in = k_in^(1 - alpha) * s_in^alpha, pagerank = pr, hub = hits$hub,
             authority = hits$authority,
             dominance = if (mean(s_in) > 0) s_in / mean(s_in) else rep(NA_real_, length(s_in)),
             stringsAsFactors = FALSE)
}

pagerank_scores <- function(od, damping, tol, max_iter) {
  n <- nrow(od)
  out <- rowSums(od)
  dangling <- out == 0
  P <- od / ifelse(dangling, 1, out)
  x <- rep(1 / n, n)
  for (it in seq_len(max_iter)) {
    xn <- damping * (drop(crossprod(P, x)) + sum(x[dangling]) / n) + (1 - damping) / n
    xn <- xn / sum(xn)
    change <- sum(abs(xn - x))
    x <- xn
    if (change < tol) return(unname(x))
  }
  warning("PageRank did not converge within 'max_iter' iterations.", call. = FALSE)
  unname(x)
}

hits_power <- function(od, tol, max_iter) {
  n <- nrow(od)
  if (!any(od > 0)) return(list(hub = rep(0, n), authority = rep(0, n)))
  a <- rep(1, n)
  converged <- FALSE
  for (it in seq_len(max_iter)) {
    h <- drop(od %*% a)
    h <- h / max(h)
    an <- drop(crossprod(od, h))
    an <- an / max(an)
    change <- max(abs(an - a))
    a <- an
    if (change < tol) {
      converged <- TRUE
      break
    }
  }
  if (!converged) warning("Hub and authority scores did not converge within 'max_iter' iterations.", call. = FALSE)
  h <- drop(od %*% a)
  list(hub = unname(h / max(h)), authority = unname(a))
}

#' Indicators of a flow system
#'
#' System-level description of an origin-destination matrix \eqn{F}{F}
#' (argument \code{od}) with \eqn{n} settlements. Without \code{self} the
#' diagonal is ignored and there are \eqn{L = n(n - 1)}{L = n(n - 1)} possible
#' directed links, with \code{self} \eqn{L = n^2}{L = n^2}.
#' * \code{links}: directed pairs with a positive flow; \code{density}:
#'   \code{links} / \eqn{L}.
#' * \code{reciprocity}: share of the linked unordered pairs that have flows
#'   in both directions (the \code{"ratio"} reciprocity of 'igraph').
#' * \code{entropy}: \eqn{E = -\sum_k z_k \ln z_k / \ln L}{E = -sum z ln z / ln L},
#'   with \eqn{z_k}{z_k} the share of all flow on directed link \eqn{k}; 1 when
#'   every possible link carries the same flow, 0 when one link carries all of
#'   it (the entropy measure of Limtanakool et al. 2007).
#' * \code{functional_polycentricity}: with \eqn{s_i}{s_i} the in-strengths
#'   (flow received) and \eqn{\sigma}{sd} the sample standard deviation
#'   (denominator \eqn{n - 1}),
#'   \deqn{\mathrm{PC} = 1 - \frac{\sigma(s_1, \dots, s_n)}{\sigma(\max_i s_i, 0)}
#'     = 1 - \frac{\sqrt{2}\, \sigma(s)}{\max_i s_i},}{PC = 1 - sd(s) / sd(c(max(s), 0))
#'     = 1 - sqrt(2) sd(s) / max(s),}
#'   the standard deviation of the in-strengths relative to that of a
#'   two-settlement system in which one settlement receives the largest flow
#'   and the other nothing (functional polycentricity after Green 2007, as
#'   used by Burger and Meijers 2012). It lies in \[0, 1\] for
#'   \eqn{n \ge 2}{n >= 2} and is 1 when every settlement receives the same
#'   flow, but it is not monotone in concentration when it is taken over many
#'   settlements: when one settlement receives everything it is
#'   \eqn{1 - \sqrt{2 / n}}{1 - sqrt(2 / n)}, 0 for two settlements but 0.891
#'   for 169 (higher than the 0.889 of the demo region, where several centres
#'   receive flows), and among ten settlements one receiver gives 0.553 while
#'   five equal receivers give 0.255. Use it among centres: compute it on the
#'   main centres of a region (as [settlement_hierarchy()] does for its level 1
#'   and 2 centres) and compare regions with the same number of centres. Green
#'   (2007) also combines such a balance term with the density of the network,
#'   which is returned separately.
#' * \code{top_share}: share of all flow received by the largest receiver.
#'
#' @inheritParams dominant_flows
#' @return A list with \code{n}, \code{total_flow}, \code{links},
#'   \code{density}, \code{reciprocity}, \code{entropy},
#'   \code{functional_polycentricity} and \code{top_share}.
#' @references
#' Burger, M. and Meijers, E. (2012). Form follows function? Linking
#' morphological and functional polycentricity. *Urban Studies*, 49(5),
#' 1127-1149. \doi{10.1177/0042098011407095}
#'
#' Green, N. (2007). Functional polycentricity: a formal definition in terms
#' of social network analysis. *Urban Studies*, 44(11), 2077-2103.
#' \doi{10.1080/00420980701518941}
#'
#' Limtanakool, N., Dijst, M. and Schwanen, T. (2007). A theoretical framework
#' and methodology for characterising national urban systems on the basis of
#' flows of people: empirical evidence for France and Germany. *Urban Studies*,
#' 44(11), 2123-2145.
#' \doi{10.1080/00420980701518990}
#' @seealso [flow_centrality()], [settlement_hierarchy()]
#' @examples
#' # three settlements exchanging equal flows: entropy and polycentricity are 1
#' flow_system(matrix(5, 3, 3))
#' # one receiver among ten settlements, and five equal receivers among ten
#' one <- matrix(0, 10, 10)
#' one[-1, 1] <- 1
#' five <- matrix(0, 10, 10)
#' five[6:10, 1:5] <- 1
#' c(one = flow_system(one)$functional_polycentricity,
#'   five = flow_system(five)$functional_polycentricity)
#' @export
flow_system <- function(od, self = FALSE) {
  od <- check_flow_matrix(od)
  n <- nrow(od)
  if (!self) diag(od) <- 0
  cells <- if (self) n * n else n * (n - 1)
  total <- sum(od)
  links <- sum(od > 0)
  A <- od > 0
  diag(A) <- FALSE
  up <- upper.tri(A)
  linked <- sum((A | t(A))[up])
  mutual <- sum((A & t(A))[up])
  z <- od[od > 0] / total
  s <- unname(colSums(od))
  pc <- polycentricity_of(s)
  list(n = n, total_flow = total, links = links,
       density = if (cells > 0) links / cells else NA_real_,
       reciprocity = if (linked > 0) mutual / linked else NA_real_,
       entropy = if (cells > 1 && total > 0) -sum(z * log(z)) / log(cells) else NA_real_,
       functional_polycentricity = pc$functional_polycentricity,
       top_share = pc$top_share)
}
