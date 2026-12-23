#' Rank-size regression
#'
#' Estimates the exponent of the rank-size rule
#' \eqn{\mathrm{rank} \propto \mathrm{size}^{-\alpha}}{rank ~ size^(-alpha)}
#' by ordinary least squares of the log rank on the log size,
#' \deqn{\ln(r_i - s) = a - \alpha \ln P_i ,}{log(r - s) = a - alpha log(P),}
#' with ranks \eqn{r_i = 1, \dots, n}{r = 1, ..., n} from the largest settlement
#' down. The shift \eqn{s = 1/2} of Gabaix and Ibragimov (2011) removes most of
#' the small-sample bias of the plain regression (\eqn{s = 0}); their
#' asymptotic standard error is
#' \eqn{\mathrm{SE}(\hat\alpha) = \hat\alpha \sqrt{2 / n}}{SE = alpha * sqrt(2 / n)}.
#' \eqn{\alpha = 1}{alpha = 1} is Zipf's law (Zipf 1949): the second settlement
#' has half the size of the first, the third a third, and so on. Values above
#' 1 indicate a more even settlement system, values below 1 a more uneven one.
#' \eqn{\alpha}{alpha} is the tail index of the size distribution, the
#' exponent of the share of settlements larger than a size: the same quantity
#' as the estimate of [hill_alpha()], and the density exponent of
#' [power_law_tail()] minus 1.
#'
#' @param population Settlement populations, finite and \eqn{\ge 0}{>= 0}
#'   (a named vector keeps the ids).
#' @param min_size Smallest population included; settlements with a zero or
#'   missing population are always left out.
#' @param shift Rank shift \eqn{s} in \[0, 1).
#' @return An object of class \code{cp_rank_size}, a list with \code{alpha},
#'   \code{se}, \code{intercept}, \code{r_squared}, \code{n}, \code{shift},
#'   \code{min_size} and \code{data} (data frame of \code{id}, \code{size} and
#'   \code{rank} of the settlements used, largest first; also returned by
#'   \code{as.data.frame()}). \code{print()} and \code{plot()} return \code{x}
#'   invisibly.
#' @references
#' Gabaix, X. and Ibragimov, R. (2011). Rank - 1/2: a simple way to improve the
#' OLS estimation of tail exponents. *Journal of Business and Economic
#' Statistics*, 29(1), 24-39. \doi{10.1198/jbes.2009.06157}
#'
#' Zipf, G. K. (1949). *Human Behavior and the Principle of Least Effort*.
#' Addison-Wesley.
#' @seealso [primacy()], [hill_alpha()], [power_law_tail()]
#' @examples
#' rank_size(1e6 / (1:50), shift = 0)$alpha  # exact Zipf sizes
#' region <- demo_region()
#' rs <- rank_size(stats::setNames(region$settlements$population, region$settlements$id))
#' rs
#' plot(rs)
#' @export
rank_size <- function(population, min_size = 0, shift = 0.5) {
  if (!is.numeric(population)) stop("'population' must be numeric.", call. = FALSE)
  shift <- check_number(shift, "shift", 0, 1)
  if (shift >= 1) stop("'shift' must be below 1.", call. = FALSE)
  min_size <- check_number(min_size, "min_size")
  if (any(population < 0 | is.infinite(population), na.rm = TRUE)) {
    stop("'population' must be finite and >= 0 (missing values are left out).", call. = FALSE)
  }
  ids <- if (is.null(names(population))) as.character(seq_along(population)) else names(population)
  pop <- as.numeric(population)
  keep <- !is.na(pop) & pop > 0 & pop >= min_size
  ord <- which(keep)[order(-pop[keep])]
  size <- pop[ord]
  n <- length(size)
  if (n < 3L) stop("At least three settlements are needed for a rank-size regression.", call. = FALSE)
  if (size[1L] == size[n]) stop("All sizes are equal; the rank-size slope is undefined.", call. = FALSE)
  rank <- seq_len(n)
  yv <- log(rank - shift)
  xv <- log(size)
  fit <- stats::lm.fit(cbind(1, xv), yv)
  b <- unname(fit$coefficients)
  alpha <- -b[2L]
  r2 <- 1 - sum(fit$residuals^2) / sum((yv - mean(yv))^2)
  structure(list(alpha = alpha, se = alpha * sqrt(2 / n), intercept = b[1L], r_squared = r2,
                 n = n, shift = shift, min_size = min_size,
                 data = data.frame(id = ids[ord], size = size, rank = rank, stringsAsFactors = FALSE)),
            class = "cp_rank_size")
}

#' @rdname rank_size
#' @param x A \code{cp_rank_size} object.
#' @param ... Passed to [graphics::plot()] by \code{plot()}, where they
#'   override the defaults; ignored by \code{print()} and
#'   \code{as.data.frame()}.
#' @export
print.cp_rank_size <- function(x, ...) {
  cat(sprintf("Rank-size regression of log(rank - %s) on log(size), %d settlements\n",
              format(x$shift), x$n))
  cat(sprintf("  alpha = %s (SE %s), R^2 = %s; Zipf's law is alpha = 1\n",
              num(x$alpha), num(x$se), num(x$r_squared)))
  invisible(x)
}

#' @rdname rank_size
#' @param row.names,optional Not used; present for compatibility with the
#'   generic.
#' @export
as.data.frame.cp_rank_size <- function(x, row.names = NULL, optional = FALSE, ...) {
  x$data
}

#' @rdname rank_size
#' @param main Plot title.
#' @export
plot.cp_rank_size <- function(x, main = "Rank-size plot", ...) {
  d <- x$data
  args <- list(x = d$rank, y = d$size, log = "xy", xlab = "Rank", ylab = "Size", main = main,
               pch = 19, col = grDevices::adjustcolor("grey20", 0.6))
  do.call(graphics::plot, utils::modifyList(args, list(...)))
  # fitted relation: size = exp((a - log(rank - shift)) / alpha)
  r <- exp(seq(log(1), log(max(d$rank)), length.out = 200))
  r <- r[r > x$shift]
  graphics::lines(r, exp((x$intercept - log(r - x$shift)) / x$alpha), col = "#C2410C", lwd = 2)
  graphics::legend("topright", bty = "n", legend = sprintf("alpha = %s", num(x$alpha, 2)),
                   lwd = 2, col = "#C2410C")
  invisible(x)
}

#' Primacy indices
#'
#' Size of the largest settlement relative to the next ones: the two-city
#' index \eqn{P_1 / P_2}{P1 / P2} of Jefferson (1939), the four-city index
#' \eqn{P_1 / (P_2 + P_3 + P_4)}{P1 / (P2 + P3 + P4)} and the eleven-city index
#' \eqn{2 P_1 / (P_2 + \dots + P_{11})}{2 P1 / (P2 + ... + P11)}, with
#' \eqn{P_1 \ge P_2 \ge \dots}{P1 >= P2 >= ...} the sorted populations. Under
#' Zipf's law they are 2, 0.923 and 0.990.
#'
#' @param population Settlement populations, finite and \eqn{\ge 0}{>= 0};
#'   missing values are left out.
#' @return Named numeric vector \code{two_city}, \code{four_city},
#'   \code{eleven_city}; \code{NA} when there are too few settlements.
#' @references
#' Jefferson, M. (1939). The law of the primate city. *Geographical Review*,
#' 29(2), 226-232. \doi{10.2307/209944}
#' @seealso [rank_size()]
#' @examples
#' primacy(1e6 / (1:20))
#' primacy(demo_region()$settlements$population)
#' @export
primacy <- function(population) {
  if (!is.numeric(population)) stop("'population' must be numeric.", call. = FALSE)
  p <- sort(as.numeric(population[!is.na(population)]), decreasing = TRUE)
  if (any(p < 0 | is.infinite(p))) {
    stop("'population' must be finite and >= 0 (missing values are left out).", call. = FALSE)
  }
  n <- length(p)
  c(two_city = if (n >= 2L) p[1L] / p[2L] else NA_real_,
    four_city = if (n >= 4L) p[1L] / sum(p[2:4]) else NA_real_,
    eleven_city = if (n >= 11L) 2 * p[1L] / sum(p[2:11]) else NA_real_)
}

#' Hill estimator of the tail exponent
#'
#' Estimates the tail index \eqn{\alpha}{alpha} of a Pareto (power-law) upper
#' tail of settlement sizes, the exponent of the share of settlements larger
#' than a size, from the \eqn{k} largest settlements (Hill 1975), a complement
#' to the regression of [rank_size()]; the density exponent of
#' [power_law_tail()] is \eqn{\alpha + 1}{alpha + 1}. With the sizes in decreasing
#' order \eqn{P_{(1)} \ge P_{(2)} \ge \dots}{P(1) >= P(2) >= ...},
#' \deqn{\hat\alpha_k = \left[ \frac{1}{k} \sum_{i=1}^{k} \ln P_{(i)} - \ln P_{(k+1)} \right]^{-1},
#'   \qquad \mathrm{SE}(\hat\alpha_k) = \frac{\hat\alpha_k}{\sqrt{k}} .}{alpha_k = 1 / (mean of log P(i) for i <= k - log P(k+1)),
#'   SE = alpha_k / sqrt(k).}
#' The estimate depends on \eqn{k}: a small \eqn{k} is noisy, a large one mixes
#' in the body of the distribution. The \code{kplot} table gives
#' \eqn{\hat\alpha_k}{alpha_k} for every \eqn{k}, and \code{plot()} draws it with
#' approximate 95 % bands (the Hill plot); a range of \eqn{k} where the estimate
#' is flat supports a power-law tail. \eqn{\alpha = 1}{alpha = 1} corresponds to
#' Zipf's law. When the \eqn{k + 1} largest sizes are all equal the estimate is
#' \code{NA}.
#'
#' @param population Settlement populations, finite and \eqn{\ge 0}{>= 0};
#'   zero and missing values are left out.
#' @param k Number of largest settlements used, from 1 to one less than the
#'   number of settlements.
#' @return An object of class \code{cp_hill}, a list with \code{alpha},
#'   \code{se}, \code{k}, \code{threshold} (the size \eqn{P_{(k+1)}}{P(k+1)}),
#'   \code{n} (settlements used) and \code{kplot} (data frame of \code{k},
#'   \code{alpha}, \code{se} and \code{threshold} for every \eqn{k}; also
#'   returned by \code{as.data.frame()}). \code{print()} and \code{plot()}
#'   return \code{x} invisibly.
#' @references
#' Hill, B. M. (1975). A simple general approach to inference about the tail
#' of a distribution. *The Annals of Statistics*, 3(5), 1163-1174.
#' \doi{10.1214/aos/1176343247}
#' @seealso [rank_size()], [power_law_tail()]
#' @examples
#' # Pareto sample with alpha = 1.5
#' set.seed(2)
#' size <- 1000 * runif(2000)^(-1 / 1.5)
#' hill_alpha(size, k = 200)
#' h <- hill_alpha(demo_region()$settlements$population, k = 40)
#' h
#' plot(h)
#' @export
hill_alpha <- function(population, k) {
  if (!is.numeric(population)) stop("'population' must be numeric.", call. = FALSE)
  if (any(population < 0 | is.infinite(population), na.rm = TRUE)) {
    stop("'population' must be finite and >= 0 (missing values are left out).", call. = FALSE)
  }
  x <- sort(as.numeric(population[!is.na(population) & population > 0]), decreasing = TRUE)
  n <- length(x)
  if (n < 2L) stop("At least two settlements with a positive population are needed.", call. = FALSE)
  k <- check_number(k, "k", 1, n - 1, integer = TRUE)
  lx <- log(x)
  kk <- seq_len(n - 1L)
  h <- cumsum(lx)[kk] / kk - lx[kk + 1L]
  alpha <- ifelse(h > 0, 1 / h, NA_real_)
  kplot <- data.frame(k = kk, alpha = alpha, se = alpha / sqrt(kk), threshold = x[kk + 1L])
  structure(list(alpha = alpha[k], se = alpha[k] / sqrt(k), k = as.integer(k), threshold = x[k + 1L],
                 n = n, kplot = kplot),
            class = "cp_hill")
}

#' @rdname hill_alpha
#' @param x A \code{cp_hill} object.
#' @param ... Passed to [graphics::plot()] by \code{plot()}, where they
#'   override the defaults (for example \code{ylim}); ignored otherwise.
#' @export
print.cp_hill <- function(x, ...) {
  cat(sprintf("Hill estimate of the tail exponent from the %d largest of %d settlements (above %s)\n",
              x$k, x$n, format(signif(x$threshold, 4), big.mark = ",")))
  cat(sprintf("  alpha = %s (SE %s); Zipf's law is alpha = 1\n", num(x$alpha), num(x$se)))
  invisible(x)
}

#' @rdname hill_alpha
#' @param row.names,optional Not used; present for compatibility with the
#'   generic.
#' @export
as.data.frame.cp_hill <- function(x, row.names = NULL, optional = FALSE, ...) {
  x$kplot
}

#' @rdname hill_alpha
#' @param main Plot title.
#' @export
plot.cp_hill <- function(x, main = "Hill plot", ...) {
  d <- x$kplot
  lo <- d$alpha - 1.96 * d$se
  hi <- d$alpha + 1.96 * d$se
  show <- d$k >= min(5L, max(d$k)) & is.finite(d$alpha)
  if (!any(show)) stop("There is no finite estimate to plot.", call. = FALSE)
  args <- list(x = d$k[show], y = d$alpha[show], type = "l", xlab = "k (largest settlements used)",
               ylab = "alpha", ylim = range(c(lo[show], hi[show])), main = main)
  do.call(graphics::plot, utils::modifyList(args, list(...)))
  graphics::lines(d$k[show], lo[show], lty = 3)
  graphics::lines(d$k[show], hi[show], lty = 3)
  graphics::abline(h = 1, col = "grey60")
  graphics::points(x$k, x$alpha, pch = 19, col = "#C2410C")
  invisible(x)
}
