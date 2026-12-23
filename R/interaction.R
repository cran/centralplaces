#' Spatial interaction models fitted by Poisson regression
#'
#' Fits a gravity (spatial interaction) model of the flows between settlements
#' by Poisson regression (Flowerdew and Aitkin 1982), in the four members of
#' the family of Wilson (1971):
#' * \code{"production"} (production-constrained):
#'   \deqn{\log E[T_{ij}] = a_i + \alpha \log A_j - \beta \log d_{ij},}{log E[T_ij] = a_i + alpha log A_j - beta log d_ij,}
#'   with a free effect \eqn{a_i}{a_i} for every origin, so the fitted outflow of
#'   every origin equals the observed one;
#' * \code{"attraction"} (attraction-constrained):
#'   \deqn{\log E[T_{ij}] = b_j + \gamma \log M_i - \beta \log d_{ij},}{log E[T_ij] = b_j + gamma log M_i - beta log d_ij,}
#'   with a free effect \eqn{b_j}{b_j} for every destination, so the fitted
#'   inflow of every destination equals the observed one;
#' * \code{"doubly"} (doubly constrained):
#'   \deqn{\log E[T_{ij}] = a_i + b_j - \beta \log d_{ij},}{log E[T_ij] = a_i + b_j - beta log d_ij,}
#'   which keeps both the outflows and the inflows;
#' * \code{"unconstrained"}:
#'   \deqn{\log E[T_{ij}] = c + \gamma \log M_i + \alpha \log A_j - \beta \log d_{ij}.}{log E[T_ij] = c + gamma log M_i + alpha log A_j - beta log d_ij.}
#'
#' \eqn{A_j}{A_j} is the attractiveness of destination \eqn{j},
#' \eqn{M_i}{M_i} a mass of origin \eqn{i} (population) and
#' \eqn{d_{ij}}{d_ij} the distance. Under every model the share of the flow
#' from \eqn{i} that goes to \eqn{j} is a Huff probability
#' \eqn{P_{ij} = W_j d_{ij}^{-\beta} / \sum_k W_k d_{ik}^{-\beta}}{P_ij = W_j d_ij^-beta / sum_k W_k d_ik^-beta},
#' returned in \code{P}, with the destination weight
#' \eqn{W_j = A_j^{\alpha}}{W_j = A_j^alpha} in the production-constrained and
#' unconstrained models and \eqn{W_j = e^{b_j}}{W_j = exp(b_j)}, the estimated
#' destination effect, in the other two. Its choice set is the destinations in
#' the fit, the origin's own settlement only with \code{self = TRUE}. With
#' \code{self = FALSE}, \eqn{P_{ii} = 0}{P_ii = 0}, so \code{P} differs from
#' [huff()], which keeps every centre in the choice set.
#'
#' In the production-constrained model the origin effects can be solved for,
#' and the Poisson likelihood reduces to the multinomial likelihood of the
#' shares \eqn{P_{ij}}{P_ij}; \eqn{\alpha}{alpha} and \eqn{\beta}{beta} and
#' their standard errors are those of the Poisson regression with one dummy
#' per origin (the tests check that both agree), but they are computed by
#' Newton-Raphson on the reduced likelihood, with the flows held in an
#' origins x destinations matrix. The attraction-constrained model is the same
#' computation with origins and destinations exchanged. In the doubly
#' constrained model the balancing factors of the origins and destinations
#' (Wilson 1971) are found by iterative proportional fitting (the Furness
#' method) for a given \eqn{\beta}{beta}, followed by Newton steps when
#' proportional fitting converges slowly (settlements in tight clusters with a
#' steep decay), and \eqn{\hat\beta}{beta} is the root
#' of its likelihood equation, which says that the fitted trips have the same
#' total log distance as the observed ones,
#' \eqn{\sum_{ij} \hat T_{ij} \log d_{ij} = \sum_{ij} T_{ij} \log d_{ij}}{sum fitted T_ij log d_ij = sum T_ij log d_ij};
#' its standard error is that of the Poisson regression with origin and
#' destination dummies. The unconstrained model is fitted with [stats::glm()]
#' (the quasi-Poisson family, which gives the Poisson estimates without
#' warnings for flows that are not whole numbers).
#'
#' Time and memory grow with the square of the number of settlements, as every
#' origin-destination pair enters the fit. Measured on one desktop computer,
#' the production-constrained model took 0.15 s for 300 settlements, against
#' 41 s and 930 MB of memory for the regression with dummies, about 1 s and
#' 250 MB for 1000, and 8 s and 800 MB for 2000. The doubly constrained model,
#' which repeats the balancing for every trial value of \eqn{\beta}{beta},
#' took 0.2 s, 3 to 5 s and 25 s for settlements spread over a region, and
#' 1 s for 300 and 20 s for 1000 settlements in tight clusters with a steep
#' decay (\eqn{\beta}{beta} of 3 to 4).
#'
#' All origin-destination pairs enter the fit, including those without flow;
#' pairs within a settlement only with \code{self = TRUE}. Left out are
#' destinations without attractiveness (production-constrained and
#' unconstrained models), origins without mass (attraction-constrained and
#' unconstrained), origins without outflow (production- and doubly
#' constrained) and destinations without inflow (attraction- and doubly
#' constrained), counting only the pairs in the fit; a warning is given when
#' flows go to destinations without attractiveness or come from origins
#' without mass. The fitted outflows (production- and doubly constrained) and
#' inflows (attraction- and doubly constrained) equal the observed ones over
#' the pairs in the fit. Zero distances are replaced by \code{min_dist}. When
#' the model predicts every trip exactly, for example when every origin sends
#' all its trips to its nearest destination, or when the observed trips are as
#' short as the outflows and inflows allow, the maximum-likelihood estimate
#' does not exist, and the function stops. The doubly constrained fit also
#' stops when the trips come so close to that pattern that the information on
#' \eqn{\beta}{beta} all but vanishes.
#'
#' The pseudo-\eqn{R^2}{R^2} is \eqn{1 - D / D_0}{1 - D / D0}, with \eqn{D}{D} the
#' Poisson deviance and \eqn{D_0}{D0} that of the model without the
#' attractiveness, mass and distance terms: origin effects only, destination
#' effects only, both (independence) or a constant. Flows of people are usually
#' overdispersed; the dispersion (Pearson \eqn{\chi^2}{chi^2} over the residual
#' degrees of freedom) is returned, and \code{se_quasi} multiplies the
#' standard errors by its square root, as a quasi-Poisson model would.
#'
#' @param od Square origin-destination matrix of flows, as from [flow_matrix()]
#'   (origins in rows, destinations in columns).
#' @param attractiveness Attractiveness of every settlement as a destination
#'   (outlets, floor space, a centrality score): a vector in matrix order or
#'   named by settlement id. Needed by the production-constrained and
#'   unconstrained models and ignored, with a warning, by the others.
#' @param dist Distances between the settlements: a square matrix or a
#'   \code{dist} object. Without names, or with the names 1, ..., n that
#'   [stats::dist()] and \code{as.matrix()} give, it is taken in the order of
#'   \code{od}; with the settlement ids as names it is put in that order. When
#'   the ids themselves are the numbers 1 to n in another order, the names are
#'   ambiguous and the function stops: use \code{unname(dist)} to match by
#'   position or \code{dist[ids, ids]} to match by id.
#' @param mass Mass of every settlement as an origin (population), in the same
#'   form. Needed by the attraction-constrained and unconstrained models and
#'   ignored, with a warning, by the others.
#' @param model \code{"production"}, \code{"attraction"}, \code{"doubly"} or
#'   \code{"unconstrained"}.
#' @param self Include flows within a settlement (the diagonal)?
#' @param min_dist Distance used in place of zero distances; default half the
#'   smallest positive distance.
#' @param tol,max_iter Convergence tolerance (positive) and largest number of
#'   iterations: of Newton-Raphson for the production- and
#'   attraction-constrained models, and of the search for \eqn{\beta}{beta}
#'   for the doubly constrained model, whose balancing factors are iterated
#'   until the fitted margins are within about a relative \code{tol} of the
#'   observed ones (the outflows exactly). The unconstrained model uses the
#'   defaults of [stats::glm()] instead.
#' @return An object of class \code{cp_interaction}, a list with
#'   \item{coefficients}{data frame: \code{term}, \code{estimate}, \code{se},
#'     \code{se_quasi};}
#'   \item{alpha, beta, gamma}{the attractiveness exponent, the distance-decay
#'     exponent and the mass exponent (\code{NA} where the model has no such
#'     term);}
#'   \item{fitted}{matrix of fitted flows (0 for pairs left out);}
#'   \item{P}{matrix of Huff probabilities implied by the fit, every origin
#'     over the destinations in the fit;}
#'   \item{deviance, null_deviance, pseudo_r2, dispersion, n_pairs, model,
#'     converged}{fit statistics and settings;}
#'   \item{min_dist}{the distance used in place of zero distances.}
#'   \code{print()} returns \code{x} invisibly.
#' @references
#' Flowerdew, R. and Aitkin, M. (1982). A method of fitting the gravity model
#' based on the Poisson distribution. *Journal of Regional Science*, 22(2),
#' 191-202. \doi{10.1111/j.1467-9787.1982.tb00744.x}
#'
#' Wilson, A. G. (1971). A family of spatial interaction models, and
#' associated developments. *Environment and Planning A*, 3(1), 1-32.
#' \doi{10.1068/a030001}
#' @seealso [huff()], [flow_matrix()]
#' @examples
#' # simulated flows with alpha = 1.2 and beta = 2
#' set.seed(1)
#' n <- 30
#' xy <- cbind(runif(n), runif(n)) * 20000
#' d <- as.matrix(dist(xy))
#' A <- runif(n, 1, 10)
#' u <- outer(rep(1, n), A^1.2) * d^-2
#' diag(u) <- 0
#' od <- matrix(rpois(n * n, 500 * u / rowSums(u)), n)
#' fit <- fit_interaction(od, A, d)
#' fit
#' # every origin keeps its observed outflow
#' range(rowSums(fit$fitted) - rowSums(od))
#' # the doubly constrained model keeps the inflows as well
#' fit2 <- fit_interaction(od, dist = d, model = "doubly")
#' fit2$beta
#' range(colSums(fit2$fitted) - colSums(od))
#' @export
fit_interaction <- function(od, attractiveness = NULL, dist, mass = NULL,
                            model = c("production", "attraction", "doubly", "unconstrained"),
                            self = FALSE, min_dist = NULL, tol = 1e-10, max_iter = 100) {
  model <- match.arg(model)
  od <- check_flow_matrix(od)
  ids <- rownames(od)
  n <- nrow(od)
  D <- interaction_distances(dist, ids)
  label <- model_label(model)
  uses_A <- model %in% c("production", "unconstrained")
  uses_M <- model %in% c("attraction", "unconstrained")
  A <- M <- NULL
  if (uses_A) {
    if (is.null(attractiveness)) stop(sprintf("The %s model needs 'attractiveness'.", label), call. = FALSE)
    A <- match_vector(attractiveness, ids, "attractiveness")
    if (any(!is.finite(A)) || any(A < 0)) stop("'attractiveness' must be finite and >= 0.", call. = FALSE)
  } else if (!is.null(attractiveness)) {
    warning(sprintf("'attractiveness' is ignored by the %s model.", label), call. = FALSE)
  }
  if (uses_M) {
    if (is.null(mass)) stop(sprintf("The %s model needs 'mass' (for example population).", label), call. = FALSE)
    M <- match_vector(mass, ids, "mass")
    if (any(!is.finite(M)) || any(M < 0)) stop("'mass' must be finite and >= 0.", call. = FALSE)
  } else if (!is.null(mass)) {
    warning(sprintf("'mass' is ignored by the %s model.", label), call. = FALSE)
  }
  tol <- check_number(tol, "tol", 0)
  if (tol <= 0) stop("'tol' must be positive.", call. = FALSE)
  max_iter <- check_number(max_iter, "max_iter", 1, integer = TRUE)
  # pairs that can enter the fit
  considered <- matrix(TRUE, n, n)
  if (!self) diag(considered) <- FALSE
  dest_ok <- if (uses_A) A > 0 else rep(TRUE, n)
  orig_ok <- if (uses_M) M > 0 else rep(TRUE, n)
  ok <- considered
  ok[!orig_ok, ] <- FALSE
  ok[, !dest_ok] <- FALSE
  within <- if (self) " (trips within them included)" else ""
  if (uses_A && any(od[, !dest_ok, drop = FALSE][considered[, !dest_ok, drop = FALSE]] > 0)) {
    warning(sprintf("Flows to destinations without attractiveness%s are left out.", within), call. = FALSE)
  }
  if (uses_M && any(od[!orig_ok, , drop = FALSE][considered[!orig_ok, , drop = FALSE]] > 0)) {
    warning(sprintf("Flows from origins without mass%s are left out.", within), call. = FALSE)
  }
  pos <- D[ok & D > 0]
  if (!length(pos)) stop("No positive distance between eligible pairs.", call. = FALSE)
  if (is.null(min_dist)) {
    min_dist <- min(pos) / 2
  } else {
    min_dist <- check_number(min_dist, "min_dist", 0)
    if (min_dist <= 0) stop("'min_dist' must be positive.", call. = FALSE)
  }
  D[D == 0] <- min_dist
  # origins and destinations in the fit: the constrained margins must be positive
  y <- od * ok
  row_in <- if (model %in% c("production", "doubly")) rowSums(y) > 0 else orig_ok
  col_in <- if (model %in% c("attraction", "doubly")) colSums(y) > 0 else dest_ok
  rm(y)
  rows <- which(row_in)
  cols <- which(col_in)
  use <- ok[rows, cols, drop = FALSE]
  rows <- rows[rowSums(use) > 0]
  cols <- cols[colSums(use) > 0]
  if (!length(rows) || !length(cols)) stop("No origin-destination pair can enter the fit.", call. = FALSE)
  use <- ok[rows, cols, drop = FALSE]
  if (uses_A && length(unique(A[cols])) < 2L) stop("'attractiveness' must vary among the destinations.", call. = FALSE)
  if (uses_M && length(unique(M[rows])) < 2L) stop("'mass' must vary among the origins.", call. = FALSE)
  rm(ok)
  Y <- od[rows, cols, drop = FALSE]
  Y[!use] <- 0
  LD <- log(D[rows, cols, drop = FALSE])
  LD[!use] <- 0
  fit <- switch(model,
    production = production_fit(Y, use, log(A[cols]), LD, tol, max_iter, "destination"),
    attraction = {
      f <- production_fit(t(Y), t(use), log(M[rows]), t(LD), tol, max_iter, "origin")
      f$mu <- t(f$mu)
      f$logw <- log(colSums(Y)) - f$lse
      f
    },
    doubly = doubly_fit(Y, use, LD, tol, max_iter),
    unconstrained = unconstrained_fit(Y, use, log(M[rows]), log(A[cols]), LD))
  cf <- fit$coefficients
  est <- stats::setNames(cf$estimate, cf$term)
  beta <- est[["beta"]]
  fitted <- matrix(0, n, n, dimnames = dimnames(od))
  fitted[rows, cols] <- fit$mu
  # Huff probabilities of every origin over the destinations in the fit
  logw <- rep(-Inf, n)
  if (uses_A) {
    logw[dest_ok] <- est[["alpha"]] * log(A[dest_ok])
  } else {
    logw[cols] <- fit$logw
  }
  P <- choice_shares(logw, beta, D, considered)
  dimnames(P) <- dimnames(od)
  yv <- Y[use]
  muv <- fit$mu[use]
  dev <- poisson_deviance(yv, muv)
  disp <- sum((yv - muv)^2 / muv) / fit$df_resid
  cf$se_quasi <- cf$se * sqrt(disp)
  structure(list(coefficients = cf,
                 alpha = if ("alpha" %in% cf$term) est[["alpha"]] else NA_real_, beta = beta,
                 gamma = if ("gamma" %in% cf$term) est[["gamma"]] else NA_real_,
                 fitted = fitted, P = P, deviance = dev, null_deviance = fit$null_deviance,
                 pseudo_r2 = 1 - dev / fit$null_deviance, dispersion = disp, n_pairs = sum(use),
                 model = model, converged = fit$converged, min_dist = min_dist),
            class = "cp_interaction")
}

model_label <- function(model) {
  c(production = "production-constrained", attraction = "attraction-constrained",
    doubly = "doubly constrained", unconstrained = "unconstrained")[[model]]
}

# Distances in the order of the settlement ids. The names 1, ..., n that dist() and
# as.matrix() give are positions; other names must be the settlement ids.
interaction_distances <- function(dist, ids) {
  n <- length(ids)
  lab <- if (inherits(dist, "dist")) attr(dist, "Labels") else rownames(dist)
  D <- as.matrix(dist)
  if (!is.numeric(D) || !identical(dim(D), c(n, n))) {
    stop(sprintf("'dist' must be a %d x %d matrix of distances (or a 'dist' object).", n, n), call. = FALSE)
  }
  positions <- as.character(seq_len(n))
  if (!is.null(lab) && !identical(as.character(lab), ids)) {
    lab <- as.character(lab)
    if (identical(lab, positions)) {
      if (setequal(ids, positions)) {
        stop(paste("The names of 'dist' are 1, ..., n, which may be positions or settlement ids;",
                   "use unname(dist) to match by position or dist[ids, ids] to match by id."), call. = FALSE)
      }
    } else if (setequal(lab, ids) && !anyDuplicated(lab) &&
               (inherits(dist, "dist") || setequal(colnames(D), lab))) {
      D <- D[ids, ids, drop = FALSE]
    } else {
      stop("The names of 'dist' are not the settlement ids of 'od' (use unname() to match by position).",
           call. = FALSE)
    }
  }
  if (any(!is.finite(D)) || any(D < 0)) stop("'dist' must hold finite distances >= 0.", call. = FALSE)
  unname(D)
}

poisson_deviance <- function(y, mu) {
  2 * sum(ifelse(y > 0, y * log(y / mu), 0) - (y - mu))
}

# Huff probabilities from the log weights of the destinations (-Inf where left out).
choice_shares <- function(logw, beta, D, considered) {
  n <- nrow(D)
  lu <- matrix(logw, n, n, byrow = TRUE) - beta * log(D)
  lu[!considered] <- -Inf
  top <- apply(lu, 1L, max)
  util <- exp(lu - ifelse(is.finite(top), top, 0))
  util / ifelse(rowSums(util) > 0, rowSums(util), 1)
}

# Production-constrained Poisson model on an origins x destinations matrix Y (0 outside the
# pairs 'ok'): the origin effects are solved for, which leaves the multinomial (conditional logit)
# likelihood of the destination shares in theta = (alpha, beta). 'la' is the log attractiveness of
# the destinations, LD the log distances. 'side' names the side chosen ("destination", or "origin"
# when the attraction-constrained model is fitted on the transposed matrices).
production_fit <- function(Y, ok, la, LD, tol, max_iter, side = "destination") {
  r <- nrow(Y)
  m <- ncol(Y)
  out_tot <- rowSums(Y)
  LA <- matrix(la, r, m, byrow = TRUE)
  sy <- c(sum(colSums(Y) * la), -sum(Y * LD))
  rows <- seq_len(r)
  out <- !ok
  # log-likelihood, shares and log normalising constants at theta (LD is 0 outside 'ok')
  evaluate <- function(theta) {
    eta <- theta[1L] * LA - theta[2L] * LD
    eta[out] <- -Inf
    top <- eta[cbind(rows, max.col(eta, ties.method = "first"))]
    e <- exp(eta - top)
    s <- rowSums(e)
    lse <- log(s) + top
    list(ll = sum(theta * sy) - sum(out_tot * lse), p = e / s, lse = lse)
  }
  # score and information of the reduced likelihood
  moments <- function(p) {
    PL <- p * LD
    x1 <- drop(p %*% la)
    x2 <- -rowSums(PL)
    v11 <- sum(out_tot * (drop(p %*% la^2) - x1^2))
    v12 <- sum(out_tot * (-drop(PL %*% la) - x1 * x2))
    v22 <- sum(out_tot * (rowSums(PL * LD) - x2^2))
    list(g = sy - c(sum(out_tot * x1), sum(out_tot * x2)), info = matrix(c(v11, v12, v12, v22), 2L))
  }
  term <- if (side == "destination") "Attractiveness" else "Mass"
  no_estimate <- if (side == "destination") {
    paste("The Poisson fit has no finite estimate: attractiveness and distance predict the destination of every",
          "trip exactly (for example, every origin sends all its trips to its nearest destination).")
  } else {
    paste("The Poisson fit has no finite estimate: mass and distance predict the origin of every trip exactly",
          "(for example, every destination receives all its trips from its nearest origin).")
  }
  theta <- c(0, 0)
  ev <- evaluate(theta)
  converged <- FALSE
  for (it in seq_len(max_iter)) {
    mo <- moments(ev$p)
    if (det(mo$info) <= 1e-12 * max(abs(mo$info))^2) {
      # singular at the start: no variation; later: the estimates run off to infinity
      if (it == 1L) stop(sprintf("%s and distance do not vary enough to be told apart.", term), call. = FALSE)
      stop(no_estimate, call. = FALSE)
    }
    step <- solve(mo$info, mo$g)
    ev_new <- evaluate(theta + step)
    halvings <- 0L
    while (ev_new$ll < ev$ll - 1e-12 * abs(ev$ll) && halvings < 30L) {
      step <- step / 2
      ev_new <- evaluate(theta + step)
      halvings <- halvings + 1L
    }
    theta <- theta + step
    ev <- ev_new
    if (max(abs(theta)) > 100 || ev$ll > -1e-8 * sum(Y)) stop(no_estimate, call. = FALSE)
    if (max(abs(step)) < tol) {
      converged <- TRUE
      break
    }
  }
  if (!converged) warning("The interaction model did not converge within 'max_iter' iterations.", call. = FALSE)
  se <- sqrt(diag(solve(moments(ev$p)$info)))
  mu0 <- (out_tot / rowSums(ok)) * ok
  list(coefficients = data.frame(term = c(if (side == "destination") "alpha" else "gamma", "beta"),
                                 estimate = theta, se = se, stringsAsFactors = FALSE),
       mu = out_tot * ev$p, lse = ev$lse, converged = converged,
       null_deviance = poisson_deviance(Y[ok], mu0[ok]), df_resid = sum(ok) - r - 2L)
}

# Doubly constrained Poisson model: for a given beta the balancing factors a_i and b_j of
# mu_ij = a_i b_j d_ij^-beta are found by iterative proportional fitting; beta solves the
# likelihood equation sum(mu * log d) = sum(Y * log d), by Newton-Raphson.
doubly_fit <- function(Y, ok, LD, tol, max_iter) {
  r <- nrow(Y)
  m <- ncol(Y)
  out_tot <- rowSums(Y)
  in_tot <- colSums(Y)
  observed <- sum(Y * LD)
  a <- rep(1, r)
  b <- rep(1, m)
  # fitted flows for beta, warm-started from the previous balancing factors; NULL on failure.
  # The proportional-fitting sweeps are over-relaxed in the log scale with the factor that is
  # optimal for their linear rate (successive over-relaxation of a two-block iteration), once the
  # plain sweeps have shown that rate; the over-relaxation is dropped if the margins stop
  # improving. When 200 sweeps are not enough (settlements in tight clusters with a steep decay
  # make the rate approach 1), Newton steps on log b take over.
  balance <- function(beta, tol_margins) {
    E <- -beta * LD
    E <- E - max(E[ok])
    E[!ok] <- -Inf
    K <- exp(E)
    kb <- drop(K %*% b)
    err <- numeric(0)
    omega <- 1
    relax <- TRUE
    switched <- 0L
    done <- FALSE
    for (it in seq_len(200L)) {
      ka <- drop(crossprod(K, a))
      err[it] <- max(abs(a * kb - out_tot) / out_tot, abs(b * ka - in_tot) / in_tot)
      if (!is.finite(err[it])) {
        a <<- rep(1, r)
        b <<- rep(1, m)
        return(NULL)
      }
      if (err[it] < tol_margins) {
        done <- TRUE
        break
      }
      if (relax && omega == 1 && it >= 20L && it %% 10L == 0L) {
        rate <- (err[it] / err[it - 10L])^0.1
        if (is.finite(rate) && rate > 0.5 && rate < 1) {
          omega <- min(1.95, 2 / (1 + sqrt(1 - rate)))
          switched <- it
        }
      }
      if (omega > 1 && it > switched + 8L &&
          (err[it] > 10 * err[switched] || all(diff(err[(it - 8L):it]) > 0))) {
        omega <- 1
        relax <- FALSE
      }
      b_new <- in_tot / ka
      b <<- if (omega == 1) b_new else b^(1 - omega) * b_new^omega
      kb <- drop(K %*% b)
      a_new <- out_tot / kb
      a <<- if (omega == 1) a_new else a^(1 - omega) * a_new^omega
    }
    if (!done) {
      nb <- newton_balance(K, b, out_tot, in_tot, tol_margins)
      if (is.null(nb)) {
        a <<- rep(1, r)
        b <<- rep(1, m)
        return(NULL)
      }
      b <<- nb$b
      kb <- drop(K %*% b)
      done <- nb$done
    }
    # a last plain row step makes the outflows exact
    a <<- out_tot / kb
    list(mu = K * outer(a, b), done = done)
  }
  no_estimate <- paste("The Poisson fit has no finite estimate: the observed trips are (all but) as short or",
                       "as long as the outflows and inflows allow.")
  # the independence model (beta = 0), the null model of the pseudo-R^2; the spread of the log
  # distances over its trips sets the scale of the information on beta
  fit0 <- balance(0, tol)
  if (is.null(fit0)) stop("The balancing factors could not be found.", call. = FALSE)
  mu0 <- fit0$mu
  spread0 <- sum(mu0 * (LD - stats::weighted.mean(LD, mu0))^2)
  info <- beta_information(mu0, LD, 1e-8)
  if (!is.finite(info) || info <= 1e-10 * spread0) {
    stop("The distances do not vary enough to estimate beta (the origin and destination effects absorb them).",
         call. = FALSE)
  }
  # Newton-Raphson on the score sum(mu * log d) - sum(Y * log d), which falls as beta grows: bounded
  # steps, the root kept bracketed, and loose balancing until the steps are small
  beta <- 0
  score <- sum(mu0 * LD) - observed
  lo <- -Inf
  hi <- Inf
  fit <- fit0
  converged <- score == 0
  cap <- 1
  capped <- FALSE
  for (it in seq_len(max_iter)) {
    if (converged) break
    if (score > 0) lo <- beta else hi <- beta
    # the step bound is 1, and doubles while the steps keep hitting it (the root may lie far out,
    # or at infinity)
    newton <- score / info
    cap <- if (capped) 2 * cap else 1
    capped <- abs(newton) > cap
    new <- beta + max(-cap, min(cap, newton))
    if (!is.finite(new) || new <= lo || new >= hi) new <- if (is.finite(lo) && is.finite(hi)) (lo + hi) / 2 else NA
    if (is.na(new) || abs(new) > 100) stop(no_estimate, call. = FALSE)
    step <- abs(new - beta)
    fit <- balance(new, if (step > 1e-3) max(tol, 1e-6) else tol)
    if (is.null(fit)) stop(no_estimate, call. = FALSE)
    beta <- new
    score <- sum(fit$mu * LD) - observed
    if (step < tol) {
      converged <- fit$done
      break
    }
    info <- beta_information(fit$mu, LD, 1e-8)
    # the fitted trips collapse onto the cheapest pattern the margins allow: no finite estimate
    if (!is.finite(info) || info <= 1e-8 * spread0) stop(no_estimate, call. = FALSE)
  }
  info <- beta_information(fit$mu, LD)
  if (!is.finite(info) || info <= 1e-8 * spread0) stop(no_estimate, call. = FALSE)
  # the null model (independence) must be balanced as well
  converged <- converged && fit0$done
  if (!converged) warning("The interaction model did not converge within 'max_iter' iterations.", call. = FALSE)
  list(coefficients = data.frame(term = "beta", estimate = beta, se = 1 / sqrt(info), stringsAsFactors = FALSE),
       mu = fit$mu, logw = log(b), converged = converged,
       null_deviance = poisson_deviance(Y[ok], mu0[ok]), df_resid = sum(ok) - (r + m - 1L) - 1L)
}

# Poisson information on the distance coefficient with the origin and destination effects
# profiled out: the Schur complement S = sum(mu x^2) - sum(g^2 / R) - r' M^- r, where
# M = diag(C) - mu' diag(1 / R) mu, g and h are the row and column sums of mu * x, and
# r = h - mu' (g / R). M is singular (its null space is the constant vector, to which r is
# orthogonal), so M^- r is found by conjugate gradients, or by a dense solve if they stall.
beta_information <- function(mu, X, cg_tol = 1e-12) {
  R <- rowSums(mu)
  C <- colSums(mu)
  MX <- mu * X
  g <- rowSums(MX)
  h <- colSums(MX)
  rv <- h - drop(crossprod(mu, g / R))
  z <- solve_M(mu, rv, R, C, cg_tol)
  if (is.null(z)) return(NA_real_)
  sum(MX * X) - sum(g^2 / R) - sum(rv * z)
}

# Solves M z = rhs for M = diag(C) - mu' diag(1 / R) mu, with R and C the row and column sums of
# mu. M is singular (its null space is the constant vector, to which rhs must be orthogonal), so
# conjugate gradients are used, or a dense solve with the last destination fixed if they stall;
# NULL on failure.
solve_M <- function(mu, rhs, R, C, cg_tol = 1e-12) {
  # M maps onto vectors that sum to zero; removing the mean keeps rounding out of its null space
  times_M <- function(v) {
    w <- C * v - drop(crossprod(mu, drop(mu %*% v) / R))
    w - mean(w)
  }
  z <- cg_solve(times_M, rhs - mean(rhs), cg_tol)
  if (is.null(z)) {
    k <- length(C)
    if (k < 2L) return(rep(0, k))
    Mm <- diag(C, k) - crossprod(mu / sqrt(R))
    z <- tryCatch(c(solve(Mm[-k, -k, drop = FALSE], rhs[-k]), 0), error = function(e) NULL)
  }
  z
}

# Balancing by Newton steps on log b, with the row factors a = out / (K b) solved for: the steps
# climb the concave dual sum(in log b) - sum(out log(K b)), whose gradient is in - C (C the column
# sums of mu = a K b) and whose Hessian is -M with R = out; step halving keeps the dual from
# falling. Returns the column factors and whether the margins were met; NULL on failure.
newton_balance <- function(K, b, out_tot, in_tot, tol_margins, max_steps = 100L) {
  dual <- function(b) sum(in_tot * log(b)) - sum(out_tot * log(drop(K %*% b)))
  for (k in seq_len(max_steps)) {
    kb <- drop(K %*% b)
    mu <- K * outer(out_tot / kb, b)
    C <- colSums(mu)
    if (max(abs(C - in_tot) / in_tot) < tol_margins) return(list(b = b, done = TRUE))
    delta <- solve_M(mu, in_tot - C, out_tot, C, 1e-8)
    if (is.null(delta) || !all(is.finite(delta))) return(NULL)
    d0 <- dual(b)
    step <- 1
    repeat {
      b_new <- b * exp(step * delta)
      d_new <- if (all(is.finite(b_new)) && all(b_new > 0)) dual(b_new) else -Inf
      if (is.finite(d_new) && d_new >= d0 - 1e-12 * abs(d0)) break
      step <- step / 2
      if (step < 1e-8) return(list(b = b, done = FALSE))
    }
    b <- b_new
  }
  list(b = b, done = FALSE)
}

# Conjugate gradients for a symmetric positive semi-definite operator; NULL without convergence.
cg_solve <- function(times, b, tol = 1e-12, max_iter = 2L * length(b) + 20L) {
  x <- rep(0, length(b))
  res <- b
  p <- res
  rs <- sum(res^2)
  stop_at <- tol^2 * rs
  if (rs == 0) return(x)
  for (i in seq_len(max_iter)) {
    Ap <- times(p)
    pAp <- sum(p * Ap)
    if (!is.finite(pAp) || pAp <= 0) return(NULL)
    step <- rs / pAp
    x <- x + step * p
    res <- res - step * Ap
    rs_new <- sum(res^2)
    if (rs_new <= stop_at) return(x)
    p <- res + (rs_new / rs) * p
    rs <- rs_new
  }
  NULL
}

# Unconstrained model by glm() on the pairs of the fit.
unconstrained_fit <- function(Y, use, lmass, lattr, LD) {
  y <- Y[use]
  origin_mass <- lmass[row(use)[use]]
  dest_attr <- lattr[col(use)[use]]
  log_dist <- LD[use]
  # quasi-Poisson: the Poisson estimates, without warnings for flows that are not whole numbers
  fit <- stats::glm(y ~ origin_mass + dest_attr + log_dist, family = stats::quasipoisson())
  if (anyNA(stats::coef(fit))) {
    stop("The unconstrained model cannot tell mass, attractiveness and distance apart (one of them does not vary).",
         call. = FALSE)
  }
  cf <- stats::coef(summary(fit, dispersion = 1))
  mu <- matrix(0, nrow(Y), ncol(Y))
  mu[use] <- stats::fitted(fit)
  list(coefficients = data.frame(term = c("constant", "gamma", "alpha", "beta"),
                                 estimate = unname(c(cf[1:3, 1L], -cf["log_dist", 1L])),
                                 se = unname(cf[, 2L]), stringsAsFactors = FALSE),
       mu = mu, converged = isTRUE(fit$converged),
       null_deviance = fit$null.deviance, df_resid = fit$df.residual)
}

#' @rdname fit_interaction
#' @param x A \code{cp_interaction} object.
#' @param ... Not used.
#' @export
print.cp_interaction <- function(x, ...) {
  cat(sprintf("Spatial interaction model (%s), Poisson fit on %d origin-destination pairs\n",
              model_label(x$model), x$n_pairs))
  cf <- x$coefficients
  for (r in seq_len(nrow(cf))) {
    cat(sprintf("  %-8s %s (SE %s, quasi-Poisson SE %s)\n", cf$term[r], num(cf$estimate[r]), num(cf$se[r]),
                num(cf$se_quasi[r])))
  }
  cat(sprintf("  pseudo-R^2 = %s, dispersion = %s%s\n", num(x$pseudo_r2), num(x$dispersion, 2),
              if (isTRUE(x$converged)) "" else " (not converged)"))
  invisible(x)
}
