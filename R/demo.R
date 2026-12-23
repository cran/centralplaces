#' A synthetic region with planted settlement tiers
#'
#' Builds a region of 169 settlements in four planted tiers, with a services
#' inventory and sector flows, for examples, tests and the vignette. No real
#' place is represented. The construction follows a central place pattern:
#' * one regional centre at (0, 0);
#' * six towns about 18 km away on a hexagon;
#' * twelve market villages at the positions of the marketing principle
#'   (\eqn{K = 3}{K = 3}) between the towns, \eqn{18 / \sqrt{3} \approx 10.4}{18 / sqrt(3) = 10.4}
#'   and 20.8 km from the centre;
#' * 150 villages placed at random within 30 km, at least 1.2 km from each
#'   other and from the market villages, 2.5 km from the towns and 4 km from
#'   the regional centre.
#'
#' Positions of the towns and market villages are jittered by a normal error
#' with a standard deviation of 600 m; coordinates are in metres, rounded to
#' 1 m. Populations are log-normal around \eqn{250\,000}{250 000},
#' \eqn{25\,000}{25 000}, 4000 and 400 by tier
#' (standard deviations of the logarithm 0.1, 0.25, 0.3 and 0.6), rounded, and
#' at least 20. Thirty named functions have log-spaced population thresholds
#' \eqn{T_j}{T_j} from 200 (grocery) to \eqn{150\,000}{150 000} (university), rounded to two
#' significant digits; settlement \eqn{i} has function \eqn{j} with
#' probability \eqn{\mathrm{logit}^{-1}(2 (\ln P_i - \ln T_j))}{plogis(2 (log P_i - log T_j))}
#' and then \eqn{\max(1, N)}{max(1, N)} outlets with \eqn{N}{N} Poisson
#' distributed with mean \eqn{P_i / T_j}{P_i / T_j}.
#'
#' Flows cover four sectors, each tied to one service: education (high
#' school, 0.2 trips per resident), health (hospital, 0.3), trade (weekly
#' market, 0.6) and administration (district office, 0.1). The residents of
#' every settlement choose among the settlements offering the service by a
#' Huff model ([huff()]) with the number of outlets as attractiveness,
#' \eqn{\alpha = 1}{alpha = 1}, \eqn{\beta = 2}{beta = 2} and an internal
#' distance of 1 km for their own settlement; the three most likely
#' destinations with a probability of at least 1 % are kept, their shares
#' rescaled to sum to 1, and the flows rounded to whole persons (zero flows
#' are dropped). Flows within a settlement are part of the table. If no
#' settlement offers a sector's service, the regional centre is given one
#' outlet of it.
#'
#' @param seed Seed of the random draws; the caller's random number stream is
#'   left unchanged. \code{NULL} draws from the current stream.
#' @return A list with
#'   \item{settlements}{data frame: \code{id}, \code{name}, \code{x},
#'     \code{y} (metres), \code{population} and \code{true_level} (1 regional
#'     centre, 2 town, 3 market village, 4 village);}
#'   \item{services}{integer matrix of outlets, settlements x functions (row
#'     names are the ids), functions in increasing order of threshold;}
#'   \item{flows}{data frame: \code{origin}, \code{destination}, \code{sector}
#'     and \code{weight} (persons);}
#'   \item{functions}{data frame of the planted functions:
#'     \code{function_name}, \code{threshold} and \code{sector} (the sector it
#'     defines, or \code{""}).}
#' @examples
#' region <- demo_region()
#' str(region$settlements)
#' table(region$settlements$true_level)
#' region$services[1:5, 1:6]
#' head(region$flows)
#' @export
demo_region <- function(seed = 1) {
  if (!is.null(seed)) seed <- check_number(seed, "seed", integer = TRUE)
  with_seed(seed, make_region())
}

demo_function_table <- function() {
  fn <- c("grocery", "primary_school", "place_of_worship", "cafe", "bakery", "barber", "health_post",
          "pharmacy", "post_office", "butcher", "petrol_station", "weekly_market", "secondary_school",
          "bank", "supermarket", "police_station", "dentist", "high_school", "district_office",
          "fire_station", "hospital", "sports_hall", "courthouse", "cinema", "vocational_college",
          "department_store", "specialist_clinic", "theatre", "shopping_mall", "university")
  sector <- c(weekly_market = "trade", high_school = "education", district_office = "administration",
              hospital = "health")
  data.frame(function_name = fn,
             threshold = signif(exp(seq(log(200), log(150000), length.out = length(fn))), 2),
             sector = ifelse(fn %in% names(sector), sector[fn], ""), stringsAsFactors = FALSE)
}

make_region <- function() {
  km <- 1000
  jitter <- function(k) stats::rnorm(k, 0, 0.6 * km)
  # regional centre and six towns on a hexagon
  a_t <- seq(0, 300, by = 60) * pi / 180
  tx <- 18 * km * cos(a_t) + jitter(6)
  ty <- 18 * km * sin(a_t) + jitter(6)
  # market villages at the K = 3 positions between the towns
  a_m <- rep(seq(30, 330, by = 60) * pi / 180, 2)
  r_m <- rep(c(1, 2) * 18 / sqrt(3), each = 6) * km
  mx <- r_m * cos(a_m) + jitter(12)
  my <- r_m * sin(a_m) + jitter(12)
  # villages: uniform in the disc, kept clear of each other and of the larger places
  px <- c(0, tx, mx)
  py <- c(0, ty, my)
  clear <- c(4, rep(2.5, 6), rep(1.2, 12)) * km
  vx <- numeric(0)
  vy <- numeric(0)
  while (length(vx) < 150L) {
    r <- 30 * km * sqrt(stats::runif(1L))
    a <- 2 * pi * stats::runif(1L)
    cx <- r * cos(a)
    cy <- r * sin(a)
    if (any((px - cx)^2 + (py - cy)^2 < clear^2)) next
    if (length(vx) && any((vx - cx)^2 + (vy - cy)^2 < (1.2 * km)^2)) next
    vx <- c(vx, cx)
    vy <- c(vy, cy)
  }
  tier <- rep(1:4, c(1L, 6L, 12L, 150L))
  n <- length(tier)
  ids <- c("R1", sprintf("T%d", 1:6), sprintf("M%02d", 1:12), sprintf("V%03d", 1:150))
  settlements <- data.frame(
    id = ids,
    name = c("Regional centre", sprintf("Town %d", 1:6), sprintf("Market village %d", 1:12),
             sprintf("Village %d", 1:150)),
    x = round(c(0, tx, mx, vx)), y = round(c(0, ty, my, vy)),
    population = pmax(20, round(stats::rlnorm(n, log(c(250000, 25000, 4000, 400)[tier]),
                                              c(0.1, 0.25, 0.3, 0.6)[tier]))),
    true_level = tier, stringsAsFactors = FALSE)
  # services: presence by a logistic curve around the threshold, Poisson outlets
  fn <- demo_function_table()
  pop <- settlements$population
  m <- nrow(fn)
  prob <- stats::plogis(2 * outer(log(pop), log(fn$threshold), "-"))
  present <- matrix(stats::runif(n * m) < prob, n, m)
  outlets <- matrix(pmax(1, stats::rpois(n * m, outer(pop, fn$threshold, "/"))), n, m) * present
  storage.mode(outlets) <- "integer"
  dimnames(outlets) <- list(ids, fn$function_name)
  # sector flows: Huff choice among the providers of the sector's service
  sectors <- data.frame(sector = c("education", "health", "trade", "administration"),
                        service = c("high_school", "hospital", "weekly_market", "district_office"),
                        rate = c(0.2, 0.3, 0.6, 0.1), stringsAsFactors = FALSE)
  pts <- settlements[c("id", "x", "y")]
  flows <- vector("list", nrow(sectors))
  for (s in seq_len(nrow(sectors))) {
    j <- sectors$service[s]
    if (!any(outlets[, j] > 0)) outlets[1L, j] <- 1L
    prov <- which(outlets[, j] > 0)
    P <- huff(pts, pts[prov, ], attractiveness = outlets[prov, j], alpha = 1, beta = 2, min_dist = km)$P
    rows <- lapply(seq_len(n), function(i) {
      o <- order(-P[i, ])[seq_len(min(3L, length(prov)))]
      o <- o[P[i, o] >= 0.01]
      w <- round(sectors$rate[s] * pop[i] * P[i, o] / sum(P[i, o]))
      data.frame(origin = ids[i], destination = ids[prov[o]], sector = sectors$sector[s], weight = w,
                 stringsAsFactors = FALSE)[w > 0, , drop = FALSE]
    })
    flows[[s]] <- do.call(rbind, rows)
  }
  flows <- do.call(rbind, flows)
  rownames(flows) <- NULL
  list(settlements = settlements, services = outlets, flows = flows, functions = fn)
}
