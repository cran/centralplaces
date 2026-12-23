#' Stability of the integrated degree
#'
#' Monte Carlo analysis of how firmly each settlement holds its level of the
#' integrated degree of [integrated_degree()] when the flows and the sector
#' weights are uncertain, in the spirit of the uncertainty analysis of
#' composite indicators (Saisana et al. 2005). Every draw
#' * resamples the flows: with \code{"multinomial"}, the trips of each origin
#'   in each sector (flows within the origin included) are redrawn from a
#'   multinomial distribution with the observed total and shares; with
#'   \code{"poisson"}, each flow is drawn from a Poisson distribution with the
#'   observed value as mean; with \code{"none"}, the flows are kept. The
#'   multinomial draws treat the weights as counts of trips: a group of flows
#'   with total \eqn{t}{t} is drawn with
#'   \eqn{\max(1, \mathrm{round}(t))}{max(1, round(t))} trips and rescaled to
#'   the exact total, so the draws are unbiased for any weights, but their
#'   variance is that of trip counts (a warning is given when the weights are
#'   not whole numbers). Resampling moves trips between the observed flows of
#'   an origin and can remove a link in a draw, but it never creates a flow
#'   that was not observed;
#' * draws the sector weights from a Dirichlet distribution around the given
#'   weights \eqn{w}{w} (scaled to sum to 1), with parameters
#'   \eqn{\kappa w}{kappa w}
#'   (\code{concentration} \eqn{\kappa}{kappa}); a weight then has mean
#'   \eqn{w_s}{w_s} and standard deviation
#'   \eqn{\sqrt{w_s (1 - w_s) / (\kappa + 1)}}{sqrt(w_s (1 - w_s) / (kappa + 1))},
#'   and \code{Inf} keeps the weights fixed;
#' * recomputes the sector scores, the normalised scores and the integrated
#'   score, and assigns levels with the class limits of the baseline
#'   classification, or with a new classification of the draw when
#'   \code{refit = TRUE}.
#'
#' The class limits of the baseline are the limits of [classify_hierarchy()],
#' except that a limit equal to a baseline score (Fisher's limits are the
#' largest score of each class) is moved half-way to the next higher baseline
#' score. The baseline levels do not change, but a settlement at the top of
#' its class no longer leaves it whenever its score rises by any amount.
#'
#' With \eqn{N}{N} draws, settlement \eqn{i} has level probabilities
#' \eqn{p_{il} = \#\{\mathrm{draws\ with\ level}\ l\} / N}{p_il = share of draws with level l},
#' each with a Monte Carlo standard error of about
#' \eqn{\sqrt{p_{il}(1 - p_{il}) / N}}{sqrt(p_il (1 - p_il) / N)}, a modal level
#' (ties to the higher tier), a confidence \eqn{\max_l p_{il}}{max_l p_il}, a
#' normalised entropy \eqn{-\sum_l p_{il} \ln p_{il} / \ln L}{-sum_l p_il ln p_il / ln L}
#' for \eqn{L}{L} possible levels (the baseline levels, or more when a
#' classification of a draw with \code{refit = TRUE} has more), and the
#' probability \code{p_baseline} of its baseline level.
#'
#' @inheritParams sector_scores
#' @param weights Baseline sector weights (see [integrated_degree()]); equal by
#'   default.
#' @param n Number of draws.
#' @param resample How the flows are resampled: \code{"multinomial"},
#'   \code{"poisson"} or \code{"none"}.
#' @param concentration Concentration \eqn{\kappa > 0}{kappa > 0} of the
#'   Dirichlet distribution of the sector weights; \code{Inf} keeps them
#'   fixed.
#' @param method,classes As in [integrated_degree()]: the normalisation and
#'   the classification arguments.
#' @param refit Classify every draw anew instead of using the class limits of
#'   the baseline?
#' @param seed Seed of the draws; the caller's random number stream is left
#'   unchanged. \code{NULL} draws from the current stream.
#' @return An object of class \code{cp_uncertainty}, a list with
#'   \item{units}{data frame with one row per settlement: \code{id},
#'     \code{baseline_score}, \code{baseline_level}, \code{mean_score},
#'     \code{sd_score}, \code{q05} and \code{q95} of the score,
#'     \code{modal_level}, \code{confidence}, \code{entropy} and
#'     \code{p_baseline} (also returned by \code{as.data.frame()});}
#'   \item{level_prob}{matrix of level probabilities (settlements x levels);}
#'   \item{weights}{matrix of the sector weights of the draws;}
#'   \item{n, resample, concentration, refit}{the settings;}
#'   \item{breaks}{the class limits used for the draws without \code{refit}:
#'     the lowest and highest baseline score and the inner limits, moved
#'     half-way to the next score where they equal a baseline score.}
#'   \code{print()} returns \code{x} invisibly.
#' @references
#' Saisana, M., Saltelli, A. and Tarantola, S. (2005). Uncertainty and
#' sensitivity analysis techniques as tools for the quality assessment of
#' composite indicators. *Journal of the Royal Statistical Society A*, 168(2),
#' 307-323. \doi{10.1111/j.1467-985X.2005.00350.x}
#' @seealso [integrated_degree()], [sector_scores()]
#' @examples
#' region <- demo_region()
#' u <- hierarchy_uncertainty(region$flows, ids = region$settlements$id, n = 50, seed = 1)
#' u
#' head(u$units[order(u$units$p_baseline), ])
#' @export
hierarchy_uncertainty <- function(flows, ids = NULL, sector = "sector", weights = NULL, n = 200,
                                  resample = c("multinomial", "poisson", "none"), concentration = 100,
                                  method = c("percentile", "minmax", "rank"),
                                  classes = list(method = "fisher", k = 4), refit = FALSE,
                                  min_origins = 1, self = FALSE, seed = NULL,
                                  origin = "origin", destination = "destination", weight = "weight") {
  resample <- match.arg(resample)
  method <- match.arg(method)
  n <- check_number(n, "n", 1, integer = TRUE)
  if (!is.numeric(concentration) || length(concentration) != 1L || is.na(concentration) || concentration <= 0) {
    stop("'concentration' must be a single positive number (Inf for fixed weights).", call. = FALSE)
  }
  if (!is.list(classes)) stop("'classes' must be a list of arguments for classify_hierarchy().", call. = FALSE)
  min_origins <- check_number(min_origins, "min_origins", 1)
  if (!is.null(seed)) seed <- check_number(seed, "seed", integer = TRUE)
  f <- parse_flows(flows, ids, origin, destination, weight, sector)
  if (resample == "multinomial" && any(abs(f$w - round(f$w)) > 1e-8)) {
    warning(paste("Flow weights are not whole numbers; the multinomial draws treat them as counts of trips,",
                  "so their variance is that of trip counts."), call. = FALSE)
  }
  ids <- f$ids
  ns <- length(ids)
  if (!ns) stop("No settlements: 'flows' is empty and no 'ids' were given.", call. = FALSE)
  sec <- if (is.null(sector)) rep("all", length(f$o)) else f$sector
  sectors <- if (length(sec)) sort(unique(sec), method = "radix") else "all"
  si <- match(sec, sectors)
  S <- length(sectors)
  w0 <- if (is.null(weights)) rep(1, S) else match_vector(weights, sectors, "weights", what = "sector")
  if (any(!is.finite(w0)) || any(w0 < 0) || sum(w0) <= 0) {
    stop("'weights' must be finite, >= 0 and not all 0.", call. = FALSE)
  }
  w0 <- w0 / sum(w0)
  # baseline integrated degree and its class limits
  tab <- sector_tables(f$o, f$d, f$w, si, ids, sectors, self, min_origins)
  score0 <- unname(drop(normalise_scores(tab$strength, tab$provider, method) %*% w0))
  lev0 <- do.call(classify_hierarchy, c(list(score0), classes))
  brk <- draw_limits(attr(lev0, "breaks"), score0)
  K <- length(brk) - 1L
  inner <- brk[-c(1L, K + 1L)]
  base <- as.integer(lev0)
  draws <- with_seed(seed, list(W = resample_flows(f$w, f$o, si, ns, n, resample),
                                G = draw_weights(w0, n, concentration)))
  level <- matrix(NA_integer_, ns, n)
  score <- matrix(NA_real_, ns, n)
  for (d in seq_len(n)) {
    tab <- sector_tables(f$o, f$d, draws$W[, d], si, ids, sectors, self, min_origins)
    sc <- drop(normalise_scores(tab$strength, tab$provider, method) %*% draws$G[d, ])
    score[, d] <- sc
    level[, d] <- if (refit) {
      as.integer(suppressWarnings(do.call(classify_hierarchy, c(list(sc), classes))))
    } else {
      K - findInterval(sc, inner, left.open = TRUE)
    }
  }
  nl <- max(K, level, na.rm = TRUE)
  prob <- t(apply(level, 1L, function(l) tabulate(l, nl) / n))
  if (nl == 1L) prob <- matrix(prob, ncol = 1L)
  lab <- if (is.factor(lev0)) c(levels(lev0), if (nl > K) as.character((K + 1L):nl)) else as.character(seq_len(nl))
  dimnames(prob) <- list(ids, lab)
  entropy <- if (nl > 1L) -rowSums(ifelse(prob > 0, prob * log(prob), 0)) / log(nl) else rep(NA_real_, ns)
  modal <- max.col(prob, ties.method = "first")
  units <- data.frame(id = ids, baseline_score = score0, baseline_level = base,
                      mean_score = rowMeans(score), sd_score = if (n > 1L) apply(score, 1L, stats::sd) else NA_real_,
                      q05 = apply(score, 1L, stats::quantile, 0.05, names = FALSE),
                      q95 = apply(score, 1L, stats::quantile, 0.95, names = FALSE),
                      modal_level = modal, confidence = prob[cbind(seq_len(ns), modal)],
                      entropy = entropy, p_baseline = prob[cbind(seq_len(ns), base)],
                      stringsAsFactors = FALSE)
  if (is.factor(lev0)) {
    units$baseline_level <- factor(lab[base], levels = lab)
    units$modal_level <- factor(lab[modal], levels = lab)
  }
  colnames(draws$G) <- sectors
  structure(list(units = units, level_prob = prob, weights = draws$G, n = n, resample = resample,
                 concentration = concentration, refit = refit, breaks = brk),
            class = "cp_uncertainty")
}

# Class limits for the draws: an inner limit equal to a baseline score moves half-way to the
# next higher score, which leaves the baseline classes as they are.
draw_limits <- function(brk, score0) {
  K <- length(brk) - 1L
  inner <- vapply(brk[-c(1L, K + 1L)], function(b) {
    above <- score0[score0 > b]
    if (any(score0 == b) && length(above)) (b + min(above)) / 2 else b
  }, 0)
  c(brk[1L], inner, brk[K + 1L])
}

# Flow weights of n draws (flows x draws).
resample_flows <- function(w, o, si, ns, n, resample) {
  m <- length(w)
  if (resample == "none" || !m) return(matrix(w, m, n))
  if (resample == "poisson") return(matrix(stats::rpois(m * n, rep(w, n)), m, n))
  W <- matrix(0, m, n)
  grp <- (si - 1L) * ns + o
  for (g in split(seq_len(m), grp)) {
    total <- sum(w[g])
    if (total <= 0) next
    if (length(g) == 1L) {
      W[g, ] <- total
    } else {
      # at least one trip, rescaled to the exact total: unbiased for any weights
      size <- max(1, round(total))
      W[g, ] <- stats::rmultinom(n, size, w[g] / total) * (total / size)
    }
  }
  W
}

# Sector weights of n draws from a Dirichlet distribution with parameters kappa * w0.
draw_weights <- function(w0, n, concentration) {
  S <- length(w0)
  if (is.infinite(concentration)) return(matrix(w0, n, S, byrow = TRUE))
  G <- matrix(stats::rgamma(n * S, shape = rep(concentration * w0, each = n)), n, S)
  tot <- rowSums(G)
  bad <- tot <= 0
  if (any(bad)) {
    G[bad, ] <- matrix(w0, sum(bad), S, byrow = TRUE)
    tot[bad] <- 1
  }
  G / tot
}

#' @rdname hierarchy_uncertainty
#' @param x A \code{cp_uncertainty} object.
#' @param ... Not used.
#' @export
print.cp_uncertainty <- function(x, ...) {
  u <- x$units
  cat(sprintf("Stability of the integrated degree: %d draws (flows: %s; sector weights: %s; %s)\n",
              x$n, x$resample,
              if (is.infinite(x$concentration)) "fixed" else paste("Dirichlet, concentration", format(x$concentration)),
              if (x$refit) "classified anew in every draw" else "baseline class limits"))
  cat(sprintf("  mean probability of keeping the baseline level %s; %s %% of settlements keep it with probability >= 0.9\n",
              num(mean(u$p_baseline)), num(100 * mean(u$p_baseline >= 0.9), 1)))
  by_level <- tapply(u$p_baseline, u$baseline_level, mean)
  cat("  mean p_baseline by baseline level:", paste0(names(by_level), ": ", num(by_level), collapse = ", "), "\n")
  invisible(x)
}

#' @rdname hierarchy_uncertainty
#' @param row.names,optional Not used; present for compatibility with the
#'   generic.
#' @export
as.data.frame.cp_uncertainty <- function(x, row.names = NULL, optional = FALSE, ...) {
  x$units
}
