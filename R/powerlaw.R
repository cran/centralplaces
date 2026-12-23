#' Power-law tail of settlement sizes
#'
#' Fits a continuous power law to the upper tail of the settlement sizes by
#' maximum likelihood and chooses where the tail starts by the
#' Kolmogorov-Smirnov distance, after Clauset, Shalizi and Newman (2009). Above
#' \eqn{x_{\min}}{xmin} the density is
#' \eqn{p(x) = \frac{\alpha - 1}{x_{\min}} (x / x_{\min})^{-\alpha}}{p(x) = (alpha - 1) / xmin (x / xmin)^-alpha},
#' and with the \eqn{n} sizes \eqn{x_i \ge x_{\min}}{x_i >= xmin}
#' \deqn{\hat\alpha = 1 + n \left[ \sum_{x_i \ge x_{\min}} \ln \frac{x_i}{x_{\min}} \right]^{-1}, \qquad
#'   \mathrm{SE}(\hat\alpha) = \frac{\hat\alpha - 1}{\sqrt n} .}{alpha = 1 + n / sum(log(x_i / xmin)), SE = (alpha - 1) / sqrt(n).}
#' The standard error treats \eqn{x_{\min}}{xmin} as known; Clauset et al.
#' (2009) use a nonparametric bootstrap for the joint uncertainty of both.
#' Without \code{xmin}, every observed size that leaves at least
#' \code{min_tail} sizes at or above it is tried, and the one whose fitted law
#' is closest to the sizes of its tail is kept: the distance is
#' \eqn{D = \max_{x \ge x_{\min}} |S(x) - P(x)|}{D = max |S(x) - P(x)|}, with
#' \eqn{S} the empirical and \eqn{P(x) = 1 - (x / x_{\min})^{1 - \hat\alpha}}{P(x) = 1 - (x / xmin)^(1 - alpha)}
#' the fitted distribution function of the tail. This is the two-sided
#' supremum of the formula of Clauset et al. (2009) and of [stats::ks.test()];
#' the 'poweRlaw' package and the authors' own code compare \eqn{P} only with
#' the empirical distribution just below each size, \eqn{(i - 1) / n}{(i - 1) / n},
#' which gives distances up to \eqn{1 / n}{1 / n} smaller and can move
#' \eqn{x_{\min}}{xmin} by a few sizes. Settlement populations are counts, but
#' they are large enough to be treated as continuous.
#'
#' \eqn{\alpha}{alpha} is the exponent of the density. The share of
#' settlements larger than \eqn{x} falls as \eqn{x^{-(\alpha - 1)}}{x^-(alpha - 1)},
#' so \eqn{\alpha - 1}{alpha - 1} is the tail index, the exponent that
#' [rank_size()] estimates by regression and [hill_alpha()] by the Hill
#' estimator; it is returned as \code{tail_index}, and Zipf's law is
#' \eqn{\alpha = 2}{alpha = 2}, a tail index of 1. With \code{xmin} equal to the
#' threshold \eqn{P_{(k+1)}}{P(k+1)} of [hill_alpha()], and no other size equal
#' to it, the tail holds the \eqn{k} largest sizes and \eqn{x_{\min}}{xmin}
#' itself, which adds a zero to the sum, so the tail index is
#' \eqn{(k + 1) / k}{(k + 1) / k} times the Hill estimate.
#'
#' With \code{n_boot > 0} the fit is tested by the semi-parametric bootstrap of
#' Clauset et al. (2009): a synthetic sample has as many sizes as the data;
#' with probability \eqn{n / N}{n / N} a size is drawn from the fitted power law
#' above \eqn{x_{\min}}{xmin}, otherwise one of the observed sizes below
#' \eqn{x_{\min}}{xmin} is drawn at random. Every synthetic sample is fitted in
#' the same way (with \eqn{x_{\min}}{xmin} chosen anew when it was chosen for
#' the data), and the p-value is the share of synthetic samples whose
#' distance \eqn{D} is at least that of the data (among the samples that could
#' be fitted, whose number is returned); Clauset et al. take
#' \eqn{p \le 0.1}{p <= 0.1} as ruling the power law out. A plausible power law
#' does not exclude other heavy-tailed laws, such as the log-normal. Every
#' replicate repeats the search for \eqn{x_{\min}}{xmin}, which takes of the
#' order of \eqn{N^2}{N^2} operations for \eqn{N} sizes: measured on one desktop
#' computer, 1000 replicates took about 2.5 s for 169 settlements, and 100
#' replicates about 5 s for 1000.
#'
#' @param population Settlement populations, finite and \eqn{\ge 0}{>= 0};
#'   zero and missing values are left out.
#' @param xmin Optional start of the tail; by default it is chosen by the
#'   Kolmogorov-Smirnov distance.
#' @param n_boot Number of bootstrap samples for the goodness-of-fit p-value
#'   (0 for none). Clauset et al. (2009) suggest about
#'   \eqn{1 / (4 \varepsilon^2)}{1 / (4 eps^2)} samples for a p-value accurate to
#'   \eqn{\varepsilon}{eps}: 2500 for 0.01.
#' @param seed Seed of the bootstrap; the caller's random number stream is
#'   left unchanged. \code{NULL} draws from the current stream.
#' @param min_tail Smallest number of sizes in the tail when \code{xmin} is
#'   chosen. This is a heuristic of this package, not part of the method of
#'   Clauset et al. (2009): it keeps the search away from tails too small to be
#'   compared.
#' @return An object of class \code{cp_power_law}, a list with
#'   \item{alpha, se}{the density exponent and its standard error;}
#'   \item{tail_index}{\eqn{\alpha - 1}{alpha - 1}, comparable with
#'     [rank_size()] and [hill_alpha()];}
#'   \item{xmin, n_tail, n}{the start of the tail, the number of sizes in it
#'     and the number of positive sizes;}
#'   \item{ks}{the Kolmogorov-Smirnov distance \eqn{D} of the fit;}
#'   \item{p_value, n_boot, n_valid}{the bootstrap p-value (\code{NA} without
#'     bootstrap), the number of bootstrap samples and the number of them that
#'     could be fitted;}
#'   \item{scan}{data frame of the tried \code{xmin} with \code{n_tail},
#'     \code{alpha} and \code{ks} (\code{NULL} when \code{xmin} was given);
#'     \code{as.data.frame()} returns it, or a one-row summary of the fit when
#'     \code{xmin} was given;}
#'   \item{sizes}{the positive sizes, sorted.}
#'   \code{print()} and \code{plot()} return \code{x} invisibly; \code{plot()}
#'   draws the share of settlements at least as large as each size on
#'   logarithmic axes, with the fitted law above \eqn{x_{\min}}{xmin}.
#' @references
#' Clauset, A., Shalizi, C. R. and Newman, M. E. J. (2009). Power-law
#' distributions in empirical data. *SIAM Review*, 51(4), 661-703.
#' \doi{10.1137/070710111}
#' @seealso [rank_size()], [hill_alpha()]
#' @examples
#' # Pareto sample with density exponent 2.5 above 1000
#' set.seed(3)
#' size <- 1000 * runif(500)^(-1 / 1.5)
#' power_law_tail(size, xmin = 1000)
#' pl <- power_law_tail(demo_region()$settlements$population, n_boot = 50, seed = 1)
#' pl
#' plot(pl)
#' @export
power_law_tail <- function(population, xmin = NULL, n_boot = 0, seed = NULL, min_tail = 10) {
  if (!is.numeric(population)) stop("'population' must be numeric.", call. = FALSE)
  if (any(population < 0 | is.infinite(population), na.rm = TRUE)) {
    stop("'population' must be finite and >= 0 (missing values are left out).", call. = FALSE)
  }
  x <- sort(as.numeric(population[!is.na(population) & population > 0]))
  N <- length(x)
  n_boot <- check_number(n_boot, "n_boot", 0, integer = TRUE)
  min_tail <- check_number(min_tail, "min_tail", 2, integer = TRUE)
  if (!is.null(seed)) seed <- check_number(seed, "seed", integer = TRUE)
  given <- !is.null(xmin)
  if (given) {
    xmin <- check_number(xmin, "xmin", 0)
    if (xmin <= 0) stop("'xmin' must be positive.", call. = FALSE)
    fit <- power_law_at(x, xmin)
    if (is.null(fit)) stop("At least two different sizes at or above 'xmin' are needed.", call. = FALSE)
    scan <- NULL
  } else {
    if (N < min_tail) stop(sprintf("At least 'min_tail' = %d positive sizes are needed.", min_tail), call. = FALSE)
    scan <- power_law_scan(x, min_tail)
    if (is.null(scan)) stop("No size leaves a tail of 'min_tail' sizes that are not all equal.", call. = FALSE)
    fit <- as.list(scan[which.min(scan$ks), ])
  }
  p_value <- NA_real_
  n_valid <- 0L
  if (n_boot > 0) {
    below <- x[x < fit$xmin]
    ks_boot <- with_seed(seed, vapply(seq_len(n_boot), function(b) {
      n_pl <- stats::rbinom(1L, N, fit$n_tail / N)
      synth <- c(fit$xmin * (1 - stats::runif(n_pl))^(-1 / (fit$alpha - 1)),
                 below[sample.int(max(length(below), 1L), N - n_pl, replace = TRUE)])
      synth <- sort(synth)
      if (given) {
        f <- power_law_at(synth, fit$xmin)
        if (is.null(f)) NA_real_ else f$ks
      } else {
        s <- power_law_scan(synth, min_tail)
        if (is.null(s)) NA_real_ else min(s$ks)
      }
    }, 0))
    n_valid <- sum(!is.na(ks_boot))
    if (n_valid < n_boot) {
      warning(sprintf("%d of the %d bootstrap samples could not be fitted and are left out.", n_boot - n_valid,
                      n_boot), call. = FALSE)
    }
    if (n_valid > 0) p_value <- mean(ks_boot >= fit$ks, na.rm = TRUE)
  }
  structure(list(alpha = fit$alpha, se = (fit$alpha - 1) / sqrt(fit$n_tail), tail_index = fit$alpha - 1,
                 xmin = fit$xmin, n_tail = as.integer(fit$n_tail), n = N, ks = fit$ks, p_value = p_value,
                 n_boot = as.integer(n_boot), n_valid = as.integer(n_valid), scan = scan, sizes = x),
            class = "cp_power_law")
}

# Maximum-likelihood exponent and Kolmogorov-Smirnov distance of the tail at or above xmin
# (x sorted); NULL when the tail has fewer than two different sizes.
power_law_at <- function(x, xmin) {
  z <- log(x[x >= xmin] / xmin)
  n <- length(z)
  if (n < 2L || sum(z) <= 0) return(NULL)
  alpha <- 1 + n / sum(z)
  list(xmin = xmin, n_tail = n, alpha = alpha, ks = ks_distance(z, alpha))
}

# Kolmogorov-Smirnov distance between the sorted log ratios z = log(x / xmin) of a tail and the
# fitted power law, whose distribution function is 1 - exp((1 - alpha) z).
ks_distance <- function(z, alpha) {
  n <- length(z)
  P <- 1 - exp((1 - alpha) * z)
  i <- seq_len(n)
  max(i / n - P, P - (i - 1) / n)
}

# Fits at every observed size that leaves at least min_tail sizes at or above it (x sorted).
power_law_scan <- function(x, min_tail) {
  N <- length(x)
  lx <- log(x)
  first <- which(!duplicated(x))
  first <- first[N - first + 1L >= min_tail]
  suffix <- rev(cumsum(rev(lx)))
  out <- lapply(first, function(k) {
    n <- N - k + 1L
    s <- suffix[k] - n * lx[k]
    if (s <= 0) return(NULL)
    alpha <- 1 + n / s
    c(xmin = x[k], n_tail = n, alpha = alpha, ks = ks_distance(lx[k:N] - lx[k], alpha))
  })
  out <- do.call(rbind, out)
  if (is.null(out)) return(NULL)
  as.data.frame(out)
}

#' @rdname power_law_tail
#' @param x A \code{cp_power_law} object.
#' @param ... Passed to [graphics::plot()] by \code{plot()}, where they
#'   override the defaults; ignored otherwise.
#' @export
print.cp_power_law <- function(x, ...) {
  cat(sprintf("Power-law tail: alpha = %s (SE %s) above xmin = %s, %d of %d sizes\n", num(x$alpha), num(x$se),
              format(signif(x$xmin, 4), big.mark = ","), x$n_tail, x$n))
  cat(sprintf("  tail index alpha - 1 = %s (as in rank_size() and hill_alpha(); Zipf's law is 1)\n",
              num(x$tail_index)))
  cat(sprintf("  Kolmogorov-Smirnov distance %s%s\n", num(x$ks),
              if (x$n_boot > 0) {
                sprintf("; bootstrap p-value %s (%s samples)", num(x$p_value, 2),
                        if (x$n_valid < x$n_boot) sprintf("%d of %d", x$n_valid, x$n_boot) else x$n_boot)
              } else ""))
  invisible(x)
}

#' @rdname power_law_tail
#' @param row.names,optional Not used; present for compatibility with the
#'   generic.
#' @export
as.data.frame.cp_power_law <- function(x, row.names = NULL, optional = FALSE, ...) {
  if (is.null(x$scan)) {
    data.frame(xmin = x$xmin, n_tail = x$n_tail, alpha = x$alpha, ks = x$ks)
  } else {
    x$scan
  }
}

#' @rdname power_law_tail
#' @param main Plot title.
#' @export
plot.cp_power_law <- function(x, main = "Power-law tail", ...) {
  s <- x$sizes
  N <- length(s)
  # share of sizes at least as large (tied sizes share the value of the first of them)
  args <- list(x = s, y = (N - match(s, s) + 1) / N, log = "xy", xlab = "Size",
               ylab = "Share at least as large", main = main, pch = 19,
               col = grDevices::adjustcolor("grey20", 0.6))
  do.call(graphics::plot, utils::modifyList(args, list(...)))
  xs <- exp(seq(log(x$xmin), log(max(s)), length.out = 200))
  graphics::lines(xs, (x$n_tail / N) * (xs / x$xmin)^(1 - x$alpha), col = "#C2410C", lwd = 2)
  graphics::abline(v = x$xmin, lty = 3, col = "grey40")
  graphics::legend("bottomleft", bty = "n", lwd = 2, col = "#C2410C",
                   legend = sprintf("alpha = %s above %s", num(x$alpha, 2), format(signif(x$xmin, 3), big.mark = ",")))
  invisible(x)
}
