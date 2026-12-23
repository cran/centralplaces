#' Sector providers from flows
#'
#' For every settlement and service sector (education, health, trade,
#' administration, ...): how many other settlements send people to it and how
#' many people they send. A settlement is a provider of a sector when at least
#' \code{min_origins} other settlements use it. Flows within a settlement do
#' not count unless \code{self = TRUE}.
#'
#' With \eqn{F^{s}}{F^s} the flow matrix of sector \eqn{s},
#' \eqn{k_{is} = \#\{j \ne i : F^{s}_{ji} > 0\}}{k_is = number of j != i with F^s_ji > 0}
#' (in-degree) and \eqn{w_{is} = \sum_{j \ne i} F^{s}_{ji}}{w_is = sum over j != i of F^s_ji}
#' (in-strength). The flows are aggregated without building dense matrices, so
#' memory grows with the number of flows only.
#'
#' @inheritParams flow_matrix
#' @param ids Settlement ids; settlements without flows get zeros. Default the
#'   sorted ids found in \code{flows}.
#' @param sector Name of the sector column; \code{NULL} treats all flows as
#'   one sector called \code{"all"}.
#' @param min_origins Smallest number of origins that makes a provider, at
#'   least 1.
#' @param self Count flows within a settlement as served flows (and the
#'   settlement as one of its own origins)?
#' @return An object of class \code{cp_sectors}, a list with
#'   \item{scores}{long data frame: \code{id}, \code{sector}, \code{n_origins},
#'     \code{served} and \code{provider} (also returned by
#'     \code{as.data.frame()});}
#'   \item{degree, strength, provider}{matrices, settlements x sectors, of
#'     \eqn{k_{is}}{k_is}, \eqn{w_{is}}{w_is} and the provider flag;}
#'   \item{min_origins, self}{the arguments used.}
#'   \code{print()} returns \code{x} invisibly.
#' @seealso [integrated_degree()], [flow_matrix()]
#' @examples
#' region <- demo_region()
#' sec <- sector_scores(region$flows, ids = region$settlements$id)
#' sec
#' head(sec$strength[order(-rowSums(sec$strength)), ])
#' @export
sector_scores <- function(flows, ids = NULL, sector = "sector", weight = "weight", min_origins = 1,
                          self = FALSE, origin = "origin", destination = "destination") {
  min_origins <- check_number(min_origins, "min_origins", 1)
  f <- parse_flows(flows, ids, origin, destination, weight, sector)
  n <- length(f$ids)
  if (!n) stop("No settlements: 'flows' is empty and no 'ids' were given.", call. = FALSE)
  sec <- if (is.null(sector)) rep("all", length(f$o)) else f$sector
  sectors <- if (length(sec)) sort(unique(sec), method = "radix") else "all"
  tab <- sector_tables(f$o, f$d, f$w, match(sec, sectors), f$ids, sectors, self, min_origins)
  scores <- data.frame(id = rep(f$ids, length(sectors)), sector = rep(sectors, each = n),
                       n_origins = c(tab$degree), served = c(tab$strength), provider = c(tab$provider),
                       stringsAsFactors = FALSE)
  structure(list(scores = scores, degree = tab$degree, strength = tab$strength, provider = tab$provider,
                 min_origins = min_origins, self = self), class = "cp_sectors")
}

# In-degree, in-strength and provider flag of every settlement and sector, from flows
# given as origin and destination indices, weights and sector indices.
sector_tables <- function(o, d, w, si, ids, sectors, self, min_origins) {
  n <- length(ids)
  S <- length(sectors)
  keep <- (self | o != d) & w > 0
  deg <- matrix(0L, n, S, dimnames = list(ids, sectors))
  str <- matrix(0, n, S, dimnames = list(ids, sectors))
  if (any(keep)) {
    # total of every (sector, destination, origin) triple, then per (destination, sector) cell
    key <- ((si[keep] - 1) * n + (d[keep] - 1)) * n + (o[keep] - 1)
    tot <- rowsum(w[keep], key)
    cell <- as.numeric(rownames(tot)) %/% n + 1
    deg[] <- tabulate(cell, n * S)
    s <- rowsum(tot[, 1L], cell)
    str[as.numeric(rownames(s))] <- s[, 1L]
  }
  list(degree = deg, strength = str, provider = deg >= min_origins)
}

# Sector scores of the providers normalised to (0, 1]; non-providers 0.
normalise_scores <- function(X, providers, method) {
  P <- matrix(0, nrow(X), ncol(X), dimnames = dimnames(X))
  for (s in seq_len(ncol(X))) {
    pr <- which(providers[, s])
    if (!length(pr)) next
    v <- X[pr, s]
    P[pr, s] <- switch(method,
      percentile = rank(v, ties.method = "max") / length(v),
      minmax = if (max(v) > 0) v / max(v) else rep(1, length(v)),
      rank = rank(v, ties.method = "average") / length(v))
  }
  P
}

#' @rdname sector_scores
#' @param x A \code{cp_sectors} object.
#' @param ... Not used.
#' @export
print.cp_sectors <- function(x, ...) {
  cat(sprintf("Sector scores: %d settlements x %d sectors; provider = at least %s origin%s%s\n",
              nrow(x$degree), ncol(x$degree), format(x$min_origins), if (x$min_origins == 1) "" else "s",
              if (x$self) " (own residents counted)" else ""))
  np <- colSums(x$provider)
  cat("  providers:", paste0(names(np), " ", np, collapse = ", "), "\n")
  served <- colSums(x$strength)
  cat("  served from other settlements:", paste0(names(served), " ", format(served, big.mark = ",", trim = TRUE),
                                                 collapse = "; "), "\n")
  invisible(x)
}

#' @rdname sector_scores
#' @param row.names,optional Not used; present for compatibility with the
#'   generic.
#' @export
as.data.frame.cp_sectors <- function(x, row.names = NULL, optional = FALSE, ...) {
  x$scores
}

#' Integrated degree of settlements across service sectors
#'
#' Combines sector scores (for example the flows each settlement receives in
#' education, health, trade and administration) into one integrated score and
#' classifies it into levels: a generic composite whose weights and classes
#' are chosen by the user.
#'
#' For every sector \eqn{s} the scores \eqn{x_{is}}{x_is} of its providers
#' \eqn{\mathcal{P}_s}{P_s} (by default the settlements with a positive score)
#' are normalised to \eqn{p_{is} \in (0, 1]}{p_is in (0, 1]}; non-providers get 0:
#' * \code{"percentile"}: the empirical distribution function among providers,
#'   \eqn{p_{is} = \#\{j \in \mathcal{P}_s : x_{js} \le x_{is}\} / |\mathcal{P}_s|}{p_is = share of providers with a score <= x_is};
#' * \code{"minmax"}: min-max scaling anchored at zero, the score of a
#'   settlement that serves no one, \eqn{p_{is} = x_{is} / \max_{j \in \mathcal{P}_s} x_{js}}{p_is = x_is / largest provider score}
#'   (1 for every provider when that maximum is 0);
#' * \code{"rank"}: mid-ranks among providers,
#'   \eqn{p_{is} = \mathrm{rank}(x_{is}) / |\mathcal{P}_s|}{p_is = rank / number of providers},
#'   ties sharing their average rank (the percentile gives ties the upper
#'   end instead).
#'
#' The integrated score is \eqn{S_i = \sum_s w_s p_{is}}{S_i = sum_s w_s p_is} with
#' weights normalised to sum to 1 (equal by default), and the integrated
#' degree is \code{classify_hierarchy(S, ...)} with the arguments in
#' \code{classes}. When the in-degrees \eqn{k_{is}}{k_is} are given, the
#' overlapping degree \eqn{o_i = \sum_s k_{is}}{o_i = sum_s k_is} and the
#' participation coefficient (Battiston et al. 2014)
#' \deqn{P_i = \frac{M}{M - 1} \left[ 1 - \sum_{s=1}^{M} \left( \frac{k_{is}}{o_i} \right)^2 \right]}{P_i = M / (M - 1) (1 - sum_s (k_is / o_i)^2)}
#' for \eqn{M} sectors are added: \eqn{P_i}{P_i} is 1 when a settlement draws
#' the same number of origins in every sector and 0 when it serves one sector
#' only (\code{NA} when \eqn{o_i = 0}{o_i = 0} or \eqn{M = 1}).
#'
#' @param scores Sector scores, settlements x sectors: a matrix or data frame
#'   such as the \code{strength} matrix of [sector_scores()], or a
#'   \code{cp_sectors} object, whose strengths, providers and degrees are then
#'   used.
#' @param weights Optional sector weights, named by sector (the names must
#'   cover every sector) or unnamed in column order; normalised to sum to 1.
#' @param method Normalisation: \code{"percentile"}, \code{"minmax"} or
#'   \code{"rank"}.
#' @param providers Optional logical matrix of providers with the dimensions
#'   of \code{scores}; default \code{scores > 0}. Rows and columns with names
#'   are matched to the settlement ids and sectors of \code{scores} (they must
#'   be the same sets); without names they are taken in order.
#' @param classes List of arguments passed to [classify_hierarchy()].
#' @param degree Optional matrix of in-degrees (number of origins) with the
#'   dimensions of \code{scores}, for the overlapping degree and the
#'   participation coefficient; names are matched as for \code{providers}.
#' @return An object of class \code{cp_integrated}, a list with
#'   \item{table}{data frame with the columns \code{id}, \code{score},
#'     \code{level} and \code{n_sectors} (sectors provided), and with
#'     \code{overlapping} and \code{participation} when degrees are
#'     available; also returned by \code{as.data.frame()};}
#'   \item{normalised}{matrix of \eqn{p_{is}}{p_is};}
#'   \item{weights, method, classes, breaks, gvf}{the weights used, the
#'     normalisation, the classification arguments, its breaks and goodness of
#'     variance fit.}
#'   \code{print()} returns \code{x} invisibly.
#' @references
#' Battiston, F., Nicosia, V. and Latora, V. (2014). Structural measures for
#' multiplex networks. *Physical Review E*, 89(3), 032804.
#' \doi{10.1103/PhysRevE.89.032804}
#' @seealso [sector_scores()], [classify_hierarchy()], [hierarchy_agreement()]
#' @examples
#' region <- demo_region()
#' sec <- sector_scores(region$flows, ids = region$settlements$id)
#' ig <- integrated_degree(sec)
#' ig
#' table(integrated = ig$table$level, true = region$settlements$true_level)
#' # trade counts double
#' w <- c(administration = 1, education = 1, health = 1, trade = 2)
#' ig2 <- integrated_degree(sec, weights = w)
#' ig2$weights
#' @export
integrated_degree <- function(scores, weights = NULL, method = c("percentile", "minmax", "rank"),
                              providers = NULL, classes = list(method = "fisher", k = 4), degree = NULL) {
  method <- match.arg(method)
  if (inherits(scores, "cp_sectors")) {
    if (is.null(providers)) providers <- scores$provider
    if (is.null(degree)) degree <- scores$degree
    scores <- scores$strength
  }
  X <- as_services(scores, "scores")
  n <- nrow(X)
  S <- ncol(X)
  ids <- rownames(X)
  sectors <- colnames(X)
  as_flag_matrix <- function(M, name, logical) {
    M <- align_matrix(M, X, name)
    if (logical && !is.logical(M)) stop(sprintf("'%s' must be logical.", name), call. = FALSE)
    if (!logical && (!is.numeric(M) || any(!is.finite(M)) || any(M < 0))) {
      stop(sprintf("'%s' must hold finite numbers >= 0.", name), call. = FALSE)
    }
    if (anyNA(M)) stop(sprintf("Missing values in '%s'.", name), call. = FALSE)
    M
  }
  providers <- if (is.null(providers)) X > 0 else as_flag_matrix(providers, "providers", TRUE)
  if (is.null(weights)) {
    w <- rep(1, S)
  } else {
    w <- match_vector(weights, sectors, "weights", what = "sector")
    if (any(!is.finite(w)) || any(w < 0) || sum(w) <= 0) {
      stop("'weights' must be finite, >= 0 and not all 0.", call. = FALSE)
    }
  }
  w <- stats::setNames(w / sum(w), sectors)
  P <- normalise_scores(X, providers, method)
  score <- drop(P %*% w)
  if (!is.list(classes)) stop("'classes' must be a list of arguments for classify_hierarchy().", call. = FALSE)
  level <- do.call(classify_hierarchy, c(list(unname(score)), classes))
  table <- data.frame(id = ids, score = unname(score), level = as.vector(level),
                      n_sectors = as.integer(rowSums(providers)), stringsAsFactors = FALSE)
  if (is.factor(level)) table$level <- factor(as.vector(level), levels = levels(level))
  if (!is.null(degree)) {
    K <- as_flag_matrix(degree, "degree", FALSE)
    o <- rowSums(K)
    table$overlapping <- unname(o)
    table$participation <- if (S > 1L) {
      unname(ifelse(o > 0, S / (S - 1) * (1 - rowSums((K / ifelse(o > 0, o, 1))^2)), NA_real_))
    } else rep(NA_real_, n)
  }
  structure(list(table = table, normalised = P, weights = w, method = method, classes = classes,
                 breaks = attr(level, "breaks"), gvf = attr(level, "gvf")),
            class = "cp_integrated")
}

#' @rdname integrated_degree
#' @param x A \code{cp_integrated} object.
#' @param ... Not used.
#' @export
print.cp_integrated <- function(x, ...) {
  cat(sprintf("Integrated degree of %d settlements over %d sectors (%s normalisation)\n",
              nrow(x$table), length(x$weights), x$method))
  cat("  weights:", paste0(names(x$weights), " ", num(x$weights), collapse = ", "), "\n")
  cnt <- table(x$table$level)
  cat("  settlements per level:", paste0(names(cnt), ": ", cnt, collapse = ", "), "\n")
  cat(sprintf("  goodness of variance fit = %s\n", num(x$gvf)))
  invisible(x)
}

#' @rdname integrated_degree
#' @param row.names,optional Not used; present for compatibility with the
#'   generic.
#' @export
as.data.frame.cp_integrated <- function(x, row.names = NULL, optional = FALSE, ...) {
  x$table
}

#' Agreement between two hierarchies
#'
#' Compares two level assignments of the same settlements, for example the
#' functional levels from the services inventory and the integrated degree
#' from the flows, or a classification and an official tier list.
#'
#' Levels are taken as ordered numbers (factor levels in their order). On the
#' union of the observed levels \eqn{l_1 < \dots < l_K}{l_1 < ... < l_K}, with
#' observed proportions \eqn{o_{ab}}{o_ab}, the proportions
#' \eqn{e_{ab}}{e_ab} expected from the margins and disagreement weights
#' \eqn{v_{ab} = |l_a - l_b| / (l_K - l_1)}{v_ab = |l_a - l_b| / (l_K - l_1)}
#' (linear) or their squares (quadratic), Cohen's (1968) weighted kappa is
#' \deqn{\kappa_w = 1 - \frac{\sum_{a,b} v_{ab}\, o_{ab}}{\sum_{a,b} v_{ab}\, e_{ab}}.}{kappa_w = 1 - sum(v o) / sum(v e).}
#' It is 1 for identical assignments, 0 for agreement at chance level and
#' \code{NA} with a single level. Pairs with a missing level are left out.
#'
#' @param a,b Levels of the same settlements (integer, numeric or factor).
#' @param weights \code{"linear"} or \code{"quadratic"} disagreement weights.
#' @return A list with \code{n} (pairs compared), \code{agreement} (share of
#'   exact agreement), \code{kappa} (weighted kappa), \code{weights},
#'   \code{spearman} (rank correlation; \code{NA} if a side is constant) and
#'   \code{table} (confusion table, \code{a} in rows).
#' @references
#' Cohen, J. (1968). Weighted kappa: nominal scale agreement provision
#' for scaled disagreement or partial credit. *Psychological Bulletin*, 70(4),
#' 213-220. \doi{10.1037/h0026256}
#' @seealso [classify_hierarchy()], [integrated_degree()]
#' @examples
#' hierarchy_agreement(c(1, 2, 2, 3, 3, 3), c(1, 2, 3, 3, 3, 3))
#' @export
hierarchy_agreement <- function(a, b, weights = c("linear", "quadratic")) {
  weights <- match.arg(weights)
  as_level <- function(v, name) {
    if (is.factor(v)) return(as.integer(v))
    if (!is.numeric(v)) stop(sprintf("'%s' must be numeric levels or a factor.", name), call. = FALSE)
    as.numeric(v)
  }
  a <- as_level(a, "a")
  b <- as_level(b, "b")
  if (length(a) != length(b)) stop("'a' and 'b' must have the same length.", call. = FALSE)
  ok <- !is.na(a) & !is.na(b)
  n <- sum(ok)
  if (!n) stop("No pair of non-missing levels to compare.", call. = FALSE)
  a <- a[ok]
  b <- b[ok]
  lv <- sort(unique(c(a, b)))
  tab <- table(a = factor(a, levels = lv), b = factor(b, levels = lv))
  O <- unclass(tab) / n
  E <- outer(rowSums(O), colSums(O))
  kappa <- NA_real_
  if (length(lv) > 1L) {
    V <- abs(outer(lv, lv, "-")) / (max(lv) - min(lv))
    if (weights == "quadratic") V <- V^2
    kappa <- 1 - sum(V * O) / sum(V * E)
  }
  rho <- if (n > 1L && stats::sd(a) > 0 && stats::sd(b) > 0) stats::cor(a, b, method = "spearman") else NA_real_
  list(n = n, agreement = sum(diag(O)), kappa = kappa, weights = weights, spearman = rho, table = tab)
}
