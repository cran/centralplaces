#' Centrality scores from a services inventory
#'
#' Functional centrality of each settlement from the outlets of central
#' functions it holds.
#'
#' With \eqn{t_{ij}}{t_ij} the outlets of function \eqn{j} in settlement \eqn{i},
#' \eqn{T_j = \sum_i t_{ij}}{T_j = sum_i t_ij} and \eqn{n_j}{n_j} the number of
#' settlements having \eqn{j}:
#' * \code{"location_coefficient"} (Davies 1967; Marshall 1969): every function
#'   is worth 100 points, shared among its outlets,
#'   \eqn{C_j = 100 / T_j}{C_j = 100 / T_j} and
#'   \eqn{c_i = \sum_j t_{ij} C_j}{c_i = sum_j t_ij C_j};
#' * \code{"ubiquity"}: every function is worth 100 points, shared among the
#'   settlements having it, \eqn{w_j = 100 / n_j}{w_j = 100 / n_j} and
#'   \eqn{c_i = \sum_j 1[t_{ij} > 0] \, w_j}{c_i = sum_j 1[t_ij > 0] w_j};
#' * \code{"count"}: the number of distinct functions.
#'
#' The scores of all settlements add up to 100 times the number of functions
#' present somewhere (for the first two methods). A function that no settlement
#' has gets weight \code{NA} and contributes nothing.
#'
#' @inheritParams scalogram
#' @param method \code{"location_coefficient"}, \code{"ubiquity"} or
#'   \code{"count"}.
#' @return A data frame with one row per settlement, in input order, and the
#'   columns \code{id}, \code{n_functions}, \code{n_outlets} and
#'   \code{centrality}. The attribute \code{weights} holds the weight of each
#'   function (\eqn{C_j}{C_j}, \eqn{w_j}{w_j} or 1), and the attribute
#'   \code{method} the method.
#' @references
#' Davies, W. K. D. (1967). Centrality and the central place hierarchy. *Urban
#' Studies*, 4(1), 61-79. \doi{10.1080/00420986720080041}
#'
#' Marshall, J. U. (1969). *The Location of Service Towns*. University of
#' Toronto Press.
#' @seealso [classify_hierarchy()] to turn the scores into levels.
#' @examples
#' s <- rbind(a = c(grocery = 4, bank = 2, hospital = 1),
#'            b = c(grocery = 3, bank = 1, hospital = 0),
#'            c = c(grocery = 1, bank = 0, hospital = 0))
#' centrality_scores(s)
#' attr(centrality_scores(s), "weights")
#' centrality_scores(s, "ubiquity")
#' @export
centrality_scores <- function(services, method = c("location_coefficient", "ubiquity", "count")) {
  method <- match.arg(method)
  counts <- as_services(services)
  P <- counts > 0
  tot <- colSums(counts)
  ub <- colSums(P)
  w <- switch(method,
    location_coefficient = ifelse(tot > 0, 100 / tot, NA_real_),
    ubiquity = ifelse(ub > 0, 100 / ub, NA_real_),
    count = rep(1, ncol(counts)))
  w0 <- ifelse(is.na(w), 0, w)
  score <- switch(method,
    location_coefficient = drop(counts %*% w0),
    ubiquity = drop((P * 1) %*% w0),
    count = rowSums(P))
  out <- data.frame(id = rownames(counts), n_functions = as.integer(rowSums(P)),
                    n_outlets = unname(rowSums(counts)), centrality = unname(score),
                    stringsAsFactors = FALSE)
  attr(out, "weights") <- stats::setNames(w, colnames(counts))
  attr(out, "method") <- method
  out
}

#' Population thresholds of central functions
#'
#' The threshold of a function is the population a settlement needs before it
#' usually offers the function, the threshold concept of Berry and Garrison
#' (1958). It is estimated here from presence and population in two ways:
#' * \code{"logistic"}: the logistic regression
#'   \eqn{\mathrm{logit}\, P(\mathrm{present}) = b_0 + b_1 \log_{10} P}{logit P(present) = b0 + b1 log10(P)}
#'   of presence on the base-10 logarithm of population; the threshold is the
#'   population at which the fitted probability is one half,
#'   \eqn{10^{-b_0 / b_1}}{10^(-b0 / b1)}. When presence is perfectly separated
#'   by population (every settlement with the function is at least as large as
#'   every settlement without it) the maximum-likelihood estimate does not
#'   exist; the threshold is then the geometric mean of the largest population
#'   without and the smallest population with the function, and
#'   \code{separable} is \code{TRUE}.
#' * \code{"minimum"}: the smallest population having the function.
#'
#' Settlements with a zero or missing population are left out (with a warning
#' for missing values), and the ubiquity counts the remaining settlements.
#' Functions present everywhere or nowhere, presence that falls with
#' population and fits that do not converge give \code{NA}, with the reason in
#' \code{note}; a function present in a single settlement gets a note too, as
#' its threshold rests on that one settlement.
#'
#' @inheritParams scalogram
#' @param population Population of every settlement: a vector in the row order
#'   of \code{services}, or a vector named by settlement id (the names must
#'   then cover every settlement).
#' @param method \code{"logistic"} or \code{"minimum"}.
#' @return A data frame with one row per function in input order:
#'   \code{function_name}, \code{ubiquity} (settlements having it),
#'   \code{threshold}, \code{separable}, \code{order} (rank of the threshold,
#'   1 = the lowest, i.e. the lowest-order function), \code{intercept} and
#'   \code{slope} (\eqn{b_0}{b0} and \eqn{b_1}{b1} of the logistic fit, \code{NA}
#'   otherwise) and \code{note}.
#' @references
#' Berry, B. J. L. and Garrison, W. L. (1958). The functional bases of the
#' central place hierarchy. *Economic Geography*, 34(2), 145-154.
#' \doi{10.2307/142299}
#' @examples
#' region <- demo_region()
#' ft <- function_thresholds(region$services, region$settlements$population)
#' head(ft[order(ft$threshold), c("function_name", "ubiquity", "threshold", "separable")])
#'
#' # a perfectly separated function: geometric mean of 900 and 1600
#' function_thresholds(cbind(bank = c(0, 0, 1, 1)), c(400, 900, 1600, 2500))$threshold
#' @export
function_thresholds <- function(services, population, method = c("logistic", "minimum")) {
  method <- match.arg(method)
  counts <- as_services(services)
  pop <- match_vector(population, rownames(counts), "population")
  if (anyNA(pop)) {
    warning(sprintf("%d settlements with a missing population are left out.", sum(is.na(pop))),
            call. = FALSE)
  }
  if (any(pop < 0, na.rm = TRUE)) stop("'population' must be >= 0.", call. = FALSE)
  keep <- !is.na(pop) & pop > 0
  if (sum(keep) < 3L) stop("At least three settlements with a positive population are needed.", call. = FALSE)
  P <- counts[keep, , drop = FALSE] > 0
  pop <- pop[keep]
  lp <- log10(pop)
  rows <- lapply(seq_len(ncol(P)), function(j) one_threshold(P[, j], pop, lp, method))
  out <- data.frame(function_name = colnames(P), ubiquity = as.integer(colSums(P)),
                    threshold = vapply(rows, `[[`, 0, "threshold"),
                    separable = vapply(rows, `[[`, NA, "separable"),
                    order = NA_integer_,
                    intercept = vapply(rows, `[[`, 0, "intercept"),
                    slope = vapply(rows, `[[`, 0, "slope"),
                    note = vapply(rows, `[[`, "", "note"), stringsAsFactors = FALSE)
  out$order <- as.integer(rank(out$threshold, na.last = "keep", ties.method = "min"))
  single <- out$ubiquity == 1L
  out$note[single] <- ifelse(nzchar(out$note[single]),
                             paste0(out$note[single], "; present in one settlement only"),
                             "present in one settlement only")
  attr(out, "method") <- method
  out
}

one_threshold <- function(has, pop, lp, method) {
  res <- list(threshold = NA_real_, separable = NA, intercept = NA_real_, slope = NA_real_, note = "")
  if (!any(has)) return(utils::modifyList(res, list(note = "absent everywhere")))
  if (all(has)) return(utils::modifyList(res, list(note = "present everywhere")))
  without <- max(pop[!has])
  with <- min(pop[has])
  res$separable <- without <= with
  if (method == "minimum") return(utils::modifyList(res, list(threshold = with)))
  if (res$separable) {
    res$threshold <- sqrt(without * with)
    res$note <- "perfect separation: geometric mean of the largest population without and the smallest with"
    return(res)
  }
  if (max(pop[has]) <= min(pop[!has])) {
    return(utils::modifyList(res, list(note = "presence falls with population")))
  }
  # no separation was found above, so a warning about fitted probabilities of 0 or 1
  # only reflects a steep curve and is not passed on
  fit <- suppressWarnings(stats::glm.fit(cbind(1, lp), as.numeric(has), family = stats::binomial()))
  b <- unname(fit$coefficients)
  if (!isTRUE(fit$converged) || !all(is.finite(b))) {
    return(utils::modifyList(res, list(note = "logistic fit did not converge")))
  }
  res$intercept <- b[1L]
  res$slope <- b[2L]
  if (b[2L] <= 0) return(utils::modifyList(res, list(note = "presence does not rise with population")))
  res$threshold <- 10^(-b[1L] / b[2L])
  res
}
