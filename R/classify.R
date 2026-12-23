#' Classify scores into hierarchy levels
#'
#' Cuts a centrality (or any other) score into levels, level 1 being the
#' highest tier.
#'
#' Classes are intervals \eqn{(b_{c-1}, b_c]}{(b[c-1], b[c]]} of the sorted
#' breaks (the lowest class also holds its lower end); the class with the
#' largest values is level 1. Methods:
#' * \code{"fisher"} (Fisher 1958): the exact partition of the sorted values
#'   into \code{k} contiguous classes with the smallest within-class sum of
#'   squares, by dynamic programming on cumulative sums. Tied values are kept
#'   in one class (the partition runs on the distinct values weighted by their
#'   counts). The leftmost optimal start of the last class never moves left
#'   as the end of the class moves right, which bounds the search; time is
#'   at most \eqn{O(k\,u^2)}{O(k u^2)} for \eqn{u} distinct values and memory
#'   \eqn{O(k\,u)}{O(k u)}.
#' * \code{"headtail"} (head/tail breaks, Jiang 2013): split the values at their
#'   mean; while the head (values above the mean) holds fewer than
#'   \code{head_share} of the current values, keep the split and repeat on the
#'   head, as long as the head still holds more than one value. A split whose
#'   head holds \code{head_share} or more of the values is not kept: a head of
#'   exactly 40 % is not a minority. The number of levels is the number of
#'   splits plus one; \code{k} is not used. On the ten values
#'   \eqn{1, 1/2, \dots, 1/10}{1, 1/2, ..., 1/10} this gives the three classes
#'   of Jiang (2013). The function \code{classIntervals()} of 'classInt' with
#'   \code{style = "headtails"} and \code{thr = 0.4} keeps that last split
#'   (and accepts a head of exactly 40 %), so it can return more classes: for
#'   \eqn{1, 1/2, \dots, 1/100}{1, 1/2, ..., 1/100} it gives 5 classes where
#'   this function gives 3 levels.
#' * \code{"quantile"}: breaks at the quantiles
#'   \eqn{0, 1/k, \dots, 1}{0, 1/k, ..., 1} (type 7); duplicated breaks are
#'   merged, which gives fewer levels.
#' * \code{"equal"}: \code{k} intervals of equal width (some may be empty).
#' * \code{"fixed"}: the class limits in \code{breaks}.
#'
#' The goodness of variance fit of the result is stored in attribute
#' \code{gvf} (see [gvf()]). Missing and non-finite values get level \code{NA}.
#'
#' @param x Numeric vector of scores.
#' @param method \code{"fisher"}, \code{"headtail"}, \code{"quantile"},
#'   \code{"equal"} or \code{"fixed"}.
#' @param k Number of levels for \code{"fisher"}, \code{"quantile"} and
#'   \code{"equal"}.
#' @param breaks For \code{"fixed"}: increasing class limits including the
#'   lowest and the highest (use \code{-Inf} and \code{Inf} for open classes);
#'   values outside them get \code{NA} with a warning.
#' @param head_share For \code{"headtail"}: a split is kept only while the head
#'   holds fewer than this share of the current values; strictly between 0 and
#'   1.
#' @param labels Optional names of the levels, from level 1 down; the result is
#'   then a factor with these labels.
#' @return An integer vector of levels (1 = highest tier), or a factor when
#'   \code{labels} are given, with attributes \code{breaks} (class limits in
#'   increasing order of \code{x}), \code{method} and \code{gvf}.
#' @references
#' Fisher, W. D. (1958). On grouping for maximum homogeneity. *Journal of the
#' American Statistical Association*, 53(284), 789-798.
#' \doi{10.1080/01621459.1958.10501479}
#'
#' Jiang, B. (2013). Head/tail breaks: a new classification scheme for data
#' with a heavy-tailed distribution. *The Professional Geographer*, 65(3),
#' 482-494. \doi{10.1080/00330124.2012.700499}
#' @seealso [gvf()], [centrality_scores()]
#' @examples
#' x <- c(1, 2, 2.5, 9, 10, 11, 40, 42, 100)
#' classify_hierarchy(x, k = 3)
#' classify_hierarchy(1 / (1:10), "headtail")
#' classify_hierarchy(x, "fixed", breaks = c(-Inf, 5, 50, Inf),
#'                    labels = c("centre", "town", "village"))
#' @export
classify_hierarchy <- function(x, method = c("fisher", "headtail", "quantile", "equal", "fixed"),
                               k = 4, breaks = NULL, head_share = 0.4, labels = NULL) {
  method <- match.arg(method)
  if (!is.numeric(x)) stop("'x' must be numeric.", call. = FALSE)
  x <- as.numeric(x)
  ok <- is.finite(x)
  v <- x[ok]
  if (!length(v)) stop("'x' has no finite values to classify.", call. = FALSE)
  if (method %in% c("fisher", "quantile", "equal")) k <- check_number(k, "k", 1, Inf, integer = TRUE)
  if (method == "headtail") {
    head_share <- check_number(head_share, "head_share", 0, 1)
    if (head_share <= 0 || head_share >= 1) {
      stop("'head_share' must lie strictly between 0 and 1.", call. = FALSE)
    }
  }
  rng <- range(v)
  brk <- if (rng[1L] == rng[2L] && method != "fixed") {
    if (method != "headtail" && k > 1L) warning("All values are equal; one level.", call. = FALSE)
    rng
  } else switch(method,
    fisher = fisher_breaks(v, k),
    headtail = headtail_breaks(v, head_share),
    quantile = quantile_breaks(v, k),
    equal = seq(rng[1L], rng[2L], length.out = k + 1L),
    fixed = fixed_breaks(breaks))
  nb <- length(brk) - 1L
  cls <- rep(NA_integer_, length(x))
  inner <- brk[-c(1L, nb + 1L)]
  cls[ok] <- findInterval(v, inner, left.open = TRUE) + 1L
  if (method == "fixed") {
    out <- ok & (x < brk[1L] | x > brk[nb + 1L])
    if (any(out)) {
      warning(sprintf("%d values outside 'breaks' get level NA.", sum(out)), call. = FALSE)
      cls[out] <- NA_integer_
    }
  }
  level <- nb + 1L - cls
  g <- gvf(x, level)
  if (!is.null(labels)) {
    if (length(labels) != nb) {
      stop(sprintf("'labels' must name the %d levels.", nb), call. = FALSE)
    }
    level <- factor(level, levels = seq_len(nb), labels = labels)
  }
  attr(level, "breaks") <- brk
  attr(level, "method") <- method
  attr(level, "gvf") <- g
  level
}

#' Goodness of variance fit
#'
#' Share of the variance of \code{x} explained by a classification, the
#' goodness of variance fit of Jenks (1967):
#' \deqn{\mathrm{GVF} = 1 - \frac{\mathrm{SDCM}}{\mathrm{SDAM}}, \qquad
#'   \mathrm{SDAM} = \sum_i (x_i - \bar x)^2, \qquad
#'   \mathrm{SDCM} = \sum_c \sum_{i \in c} (x_i - \bar x_c)^2}{GVF = 1 - SDCM / SDAM,
#'   SDAM = sum (x - mean)^2, SDCM = sum over classes of sum (x - class mean)^2}
#' It lies in \[0, 1\] and is 1 when every class holds equal values. Pairs with a
#' missing value or level are left out; \code{NA} when all values are equal.
#'
#' @param x Numeric vector.
#' @param level Class of each value (integer, factor or any labels).
#' @return A number in \[0, 1\] or \code{NA}.
#' @references
#' Jenks, G. F. (1967). The data model concept in statistical mapping.
#' *International Yearbook of Cartography*, 7, 186-190.
#' @seealso [classify_hierarchy()]
#' @examples
#' x <- c(1, 2, 3, 10, 11, 12)
#' gvf(x, c(1, 1, 1, 2, 2, 2))
#' gvf(x, seq_along(x))
#' @export
gvf <- function(x, level) {
  if (!is.numeric(x) || length(x) != length(level)) {
    stop("'x' must be numeric and 'level' of the same length.", call. = FALSE)
  }
  ok <- is.finite(x) & !is.na(level)
  x <- as.numeric(x[ok])
  g <- as.character(level[ok])
  if (!length(x)) return(NA_real_)
  sdam <- sum((x - mean(x))^2)
  if (sdam <= 0) return(NA_real_)
  sdcm <- sum((x - stats::ave(x, g))^2)
  max(0, min(1, 1 - sdcm / sdam))
}

# Fisher's exact optimal partition of the distinct values (weighted by their counts)
# into k contiguous classes; returns c(min, upper limits of classes 1..k-1, max).
fisher_breaks <- function(v, k) {
  u <- sort(unique(v))
  nu <- length(u)
  if (nu <= k) {
    if (nu < k) warning(sprintf("Only %d distinct values; %d levels.", nu, nu), call. = FALSE)
    return(c(u[1L], u))  # every distinct value is a class of its own
  }
  if (k == 1L) return(c(u[1L], u[nu]))
  w <- tabulate(match(v, u), nu)
  cu <- u - mean(v)  # centred for precision of the cumulative sums
  W <- c(0, cumsum(w))
  S1 <- c(0, cumsum(w * cu))
  S2 <- c(0, cumsum(w * cu^2))
  ssq <- function(a, b) {
    nn <- W[b + 1L] - W[a]
    s <- S1[b + 1L] - S1[a]
    pmax(S2[b + 1L] - S2[a] - s * s / nn, 0)
  }
  D <- matrix(Inf, k, nu)
  first <- matrix(1L, k, nu)
  D[1L, ] <- ssq(rep(1L, nu), seq_len(nu))
  for (m in 2:k) {
    lo <- m
    for (i in m:nu) {
      # the leftmost optimal start of the last class never moves left as i grows,
      # so the search starts where the previous one ended
      j <- lo:i
      cand <- D[m - 1L, j - 1L] + ssq(j, rep(i, length(j)))
      best <- which.min(cand)
      D[m, i] <- cand[best]
      first[m, i] <- lo <- j[best]
    }
  }
  ends <- integer(k)
  i <- nu
  for (m in k:1) {
    ends[m] <- i
    i <- first[m, i] - 1L
  }
  c(u[1L], u[ends[-k]], u[nu])
}

headtail_breaks <- function(v, head_share) {
  cur <- v
  means <- numeric(0)
  while (length(cur) > 1L) {
    m <- mean(cur)
    head <- cur[cur > m]
    if (!length(head) || length(head) >= head_share * length(cur)) break
    means <- c(means, m)
    cur <- head
  }
  c(min(v), means, max(v))
}

quantile_breaks <- function(v, k) {
  b <- stats::quantile(v, probs = seq(0, 1, length.out = k + 1L), type = 7, names = FALSE)
  u <- unique(b)
  if (length(u) < length(b)) {
    warning(sprintf("Tied quantiles merged: %d levels instead of %d.", length(u) - 1L, k), call. = FALSE)
  }
  u
}

fixed_breaks <- function(breaks) {
  if (is.null(breaks) || !is.numeric(breaks) || length(breaks) < 2L || anyNA(breaks) ||
      any(diff(breaks) <= 0)) {
    stop("'breaks' must be at least two strictly increasing numbers.", call. = FALSE)
  }
  as.numeric(breaks)
}
