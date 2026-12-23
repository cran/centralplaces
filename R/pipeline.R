#' Settlement hierarchy in one call
#'
#' Runs the core analyses the inputs allow and gathers the results per
#' settlement:
#' * with \code{services}: the scalogram, the centrality score of
#'   [centrality_scores()] (its method is set by \code{centrality}), the
#'   functional level from [classify_hierarchy()] (its arguments are set by
#'   \code{functional_classes}) and, with populations, the function
#'   thresholds;
#' * with \code{flows}, using the flows of all sectors together: flow
#'   centrality ([flow_centrality()]), nodal regions ([dominant_flows()]) and
#'   the indicators of the whole system ([flow_system()]);
#' * with a sector column in \code{flows}: sector providers
#'   ([sector_scores()]) and the integrated degree ([integrated_degree()],
#'   percentile normalisation, classified with \code{integrated_classes});
#' * with both levels: their agreement ([hierarchy_agreement()]);
#' * with flows and a level: the functional polycentricity and top share among
#'   the centres of levels 1 and 2 (by the functional level, or the integrated
#'   level without services), computed from the flow each centre receives
#'   from all other settlements. Taken over all settlements the index is not
#'   monotone in concentration (see [flow_system()]), so it is reported among
#'   the centres;
#' * with populations: rank-size and primacy; with coordinates: the
#'   Clark-Evans ratio and the nearest higher-order centre of every settlement
#'   (by the functional level, or the integrated level without services).
#'
#' @details
#' The data frame \code{settlements} of the result has the \code{id}, the
#' coordinates and the population when given, and, as far as the inputs
#' allow, the results of the inventory (\code{n_functions}, \code{n_outlets},
#' \code{centrality} and \code{functional_level}), of the flows
#' (\code{in_strength}, \code{pagerank}, \code{dominance}, and the nodal
#' \code{parent}, \code{region}, \code{terminal} and \code{depth}), of the
#' integrated degree (\code{integrated_score} and \code{integrated_level})
#' and of the spacing (\code{nearest_higher} and \code{higher_distance}).
#'
#' @param settlements Data frame (or 'sf' object) with one row per settlement:
#'   ids, and optionally coordinates and population.
#' @param services Optional services inventory (see [scalogram()]); its rows
#'   are matched to the settlement ids and must cover them all.
#' @param flows Optional flows table (see [flow_matrix()]) between the
#'   settlements, with origin and destination columns and optionally a weight
#'   and a sector column.
#' @param sector Name of the sector column of \code{flows}.
#' @param weights Optional sector weights for the integrated degree (see
#'   [integrated_degree()]).
#' @param k Number of levels of both hierarchies (a \code{k} given in the
#'   class lists below takes precedence).
#' @param centrality Centrality index of the functional hierarchy, a method
#'   of [centrality_scores()]. The default is \code{"ubiquity"}: it rests on the
#'   presence of functions, while location coefficients follow outlet counts,
#'   so a primate centre that holds most outlets takes most of the points and
#'   the other tiers are squeezed together (on the demo region the location
#'   coefficient puts 162 of 169 settlements in the lowest of four levels).
#' @param functional_classes,integrated_classes Lists of further arguments to
#'   [classify_hierarchy()] for the functional and the integrated level, for
#'   example \code{list(method = "headtail")} or \code{list(labels = ...)}.
#' @param id,x,y,population Column names in \code{settlements}; \code{x},
#'   \code{y} and \code{population} may be absent ('sf' POINT geometries supply
#'   missing coordinates).
#' @param origin,destination,weight Column names in \code{flows}. When the
#'   default weight column \code{"weight"} is absent, every row counts as one
#'   trip and a message says so; \code{weight = NULL} asks for that directly.
#' @return An object of class \code{cp_hierarchy}, a list with
#'   \item{settlements}{data frame with one row per settlement, in input
#'     order, described in the details (also returned by
#'     \code{as.data.frame()});}
#'   \item{polycentricity}{list with \code{levels_from} (\code{"functional"}
#'     or \code{"integrated"}), \code{centres} (ids of the level 1 and 2
#'     centres), \code{in_strength} (flow each receives from other
#'     settlements), \code{functional_polycentricity} and \code{top_share}
#'     (share of the centres' inflow received by the largest);}
#'   \item{centrality_index}{the centrality method used;}
#'   \item{scalogram, thresholds, flow_centrality, nodal, flow_system, sectors,
#'     integrated, agreement, rank_size, primacy, clark_evans, spacing}{the
#'     results of the individual analyses that were run.}
#' @seealso [hierarchy-methods], [demo_region()] and the vignette,
#'   \code{vignette("centralplaces")}.
#' @examples
#' region <- demo_region()
#' h <- settlement_hierarchy(region$settlements, region$services, region$flows)
#' h
#' summary(h)
#' cols <- c("id", "centrality", "functional_level", "integrated_level", "region")
#' head(h$settlements[, cols])
#' # head/tail breaks for the functional level only
#' h2 <- settlement_hierarchy(region$settlements, region$services, region$flows,
#'                            functional_classes = list(method = "headtail"))
#' table(h2$settlements$functional_level)
#' @export
settlement_hierarchy <- function(settlements, services = NULL, flows = NULL, sector = "sector",
                                 weights = NULL, k = 4,
                                 centrality = c("ubiquity", "location_coefficient", "count"),
                                 functional_classes = list(), integrated_classes = list(),
                                 id = "id", x = "x", y = "y", population = "population",
                                 origin = "origin", destination = "destination", weight = "weight") {
  centrality <- match.arg(centrality)
  if (!is.list(functional_classes) || !is.list(integrated_classes)) {
    stop("'functional_classes' and 'integrated_classes' must be lists of arguments for classify_hierarchy().",
         call. = FALSE)
  }
  fun_args <- utils::modifyList(list(k = k), functional_classes)
  int_args <- utils::modifyList(list(k = k), integrated_classes)
  st <- read_settlements(settlements, id, x, y, population)
  ids <- id_chr(st$id)
  out <- data.frame(id = st$id, stringsAsFactors = FALSE)
  if (!is.null(st$x)) {
    out$x <- st$x
    out$y <- st$y
  }
  if (!is.null(st$population)) out$population <- st$population
  res <- list()
  if (!is.null(services)) {
    counts <- as_services(services)
    missing <- setdiff(ids, rownames(counts))
    if (length(missing)) {
      stop(sprintf("Settlements without a row in 'services': %s.", list_ids(missing)), call. = FALSE)
    }
    extra <- setdiff(rownames(counts), ids)
    if (length(extra)) {
      warning(sprintf("Rows of 'services' that are not settlements are ignored: %s.", list_ids(extra)),
              call. = FALSE)
    }
    counts <- counts[ids, , drop = FALSE]
    cen <- centrality_scores(counts, centrality)
    out$n_functions <- cen$n_functions
    out$n_outlets <- cen$n_outlets
    out$centrality <- cen$centrality
    out$functional_level <- plain_level(do.call(classify_hierarchy, c(list(cen$centrality), fun_args)))
    res$centrality_index <- centrality
    res$scalogram <- scalogram(counts)
    if (!is.null(st$population) && sum(st$population > 0, na.rm = TRUE) >= 3L) {
      res$thresholds <- function_thresholds(counts, st$population)
    }
  }
  if (!is.null(flows)) {
    flows_df <- drop_geometry(flows)
    if (!is.data.frame(flows_df)) stop("'flows' must be a data frame.", call. = FALSE)
    wcol <- weight
    if (!is.null(wcol) && !wcol %in% names(flows_df)) {
      if (!identical(wcol, "weight")) stop(sprintf("Column '%s' not found in 'flows'.", wcol), call. = FALSE)
      message("'flows' has no column 'weight'; every row counts as one trip.")
      wcol <- NULL
    }
    od <- flow_matrix(flows_df, ids = ids, origin = origin, destination = destination, weight = wcol)
    fc <- flow_centrality(od)
    nod <- dominant_flows(od)
    out$in_strength <- fc$in_strength
    out$pagerank <- fc$pagerank
    out$dominance <- fc$dominance
    out$parent <- nod$parent
    out$region <- nod$region
    out$terminal <- nod$terminal
    out$depth <- nod$depth
    res$flow_centrality <- fc
    res$nodal <- nod
    res$flow_system <- flow_system(od)
    if (!is.null(sector) && sector %in% names(flows_df)) {
      sec <- sector_scores(flows_df, ids = ids, sector = sector, weight = wcol, origin = origin,
                           destination = destination)
      ig <- integrated_degree(sec, weights = weights, classes = int_args)
      out$integrated_score <- ig$table$score
      out$integrated_level <- plain_level(ig$table$level)
      res$sectors <- sec
      res$integrated <- ig
    }
  }
  if (!is.null(out$functional_level) && !is.null(out$integrated_level)) {
    res$agreement <- hierarchy_agreement(out$functional_level, out$integrated_level)
  }
  from <- if (!is.null(out$functional_level)) "functional" else if (!is.null(out$integrated_level)) "integrated"
  lev <- if (!is.null(from)) out[[paste0(from, "_level")]]
  if (!is.null(res$flow_centrality) && !is.null(lev)) {
    top <- which(as.integer(lev) <= 2L)
    s_top <- stats::setNames(res$flow_centrality$in_strength[top], ids[top])
    res$polycentricity <- c(list(levels_from = from, centres = ids[top], in_strength = s_top),
                            polycentricity_of(s_top))
  }
  if (!is.null(st$population)) {
    pop <- stats::setNames(st$population, ids)
    if (sum(pop > 0, na.rm = TRUE) >= 3L && length(unique(pop[!is.na(pop) & pop > 0])) > 1L) {
      res$rank_size <- rank_size(pop)
    }
    res$primacy <- primacy(st$population)
  }
  if (!is.null(st$x) && nrow(out) >= 2L) {
    if (hull_area(st$x, st$y) > 0) res$clark_evans <- clark_evans(st$x, st$y)
    if (!is.null(lev)) {
      nh <- nearest_higher(st$x, st$y, lev, ids = st$id)
      out$nearest_higher <- nh$nearest_higher
      out$higher_distance <- nh$distance
      res$spacing <- attr(nh, "spacing")
    }
  }
  structure(c(list(settlements = out), res), class = "cp_hierarchy")
}

# Levels without the classification attributes (factors stay factors).
plain_level <- function(level) {
  if (is.factor(level)) factor(as.character(level), levels = levels(level)) else as.vector(level)
}

read_settlements <- function(settlements, id, x, y, population) {
  if (is.matrix(settlements)) settlements <- as.data.frame(settlements, stringsAsFactors = FALSE)
  if (!is.data.frame(settlements)) stop("'settlements' must be a data frame or an 'sf' object.", call. = FALSE)
  xy <- sf_xy(settlements)
  settlements <- drop_geometry(settlements)
  if (!nrow(settlements)) stop("'settlements' has no rows.", call. = FALSE)
  if (!id %in% names(settlements)) stop(sprintf("Column '%s' not found in 'settlements'.", id), call. = FALSE)
  ids <- settlements[[id]]
  if (anyNA(ids) || anyDuplicated(ids)) stop("Settlement ids must be unique and not missing.", call. = FALSE)
  get_col <- function(col, alt) {
    if (!is.null(col) && col %in% names(settlements)) settlements[[col]] else alt
  }
  xs <- get_col(x, if (!is.null(xy)) xy[, 1L] else NULL)
  ys <- get_col(y, if (!is.null(xy)) xy[, 2L] else NULL)
  if (is.null(xs) != is.null(ys)) stop("Give both coordinates or neither.", call. = FALSE)
  if (!is.null(xs)) check_xy(xs, ys)
  pop <- get_col(population, NULL)
  if (!is.null(pop) && (!is.numeric(pop) || any(pop < 0, na.rm = TRUE) || any(is.infinite(pop)))) {
    stop("Population must be numeric, finite and >= 0.", call. = FALSE)
  }
  list(id = ids, x = xs, y = ys, population = pop)
}

# "1: 1, 2: 6, 3: 8, 4: 154"
level_counts <- function(level) {
  tab <- table(level)
  paste0(names(tab), ": ", tab, collapse = ", ")
}

#' Methods for settlement hierarchy results
#'
#' Print, summarise or extract the settlement table of a
#' [settlement_hierarchy()] result.
#'
#' @param x A \code{cp_hierarchy} object, or for
#'   \code{print.summary.cp_hierarchy()} its summary.
#' @param object A \code{cp_hierarchy} object.
#' @param ... Not used.
#' @param row.names,optional Not used; present for compatibility with the
#'   generic.
#' @return \code{summary()} returns an object of class
#'   \code{summary.cp_hierarchy}, a list with the number of settlements and,
#'   as available, the tables of functional and integrated levels, the
#'   scalogram coefficients, the settlements per nodal region, the
#'   polycentricity among the level 1 and 2 centres, the indicators of the
#'   whole flow system, the agreement of the two hierarchies, the rank-size and
#'   primacy results, the Clark-Evans statistics and the spacing by level.
#'   \code{as.data.frame()} returns the settlement table. The print methods
#'   return their argument invisibly.
#' @examples
#' region <- demo_region()
#' h <- settlement_hierarchy(region$settlements, region$services, region$flows)
#' s <- summary(h)
#' s$agreement
#' head(as.data.frame(h))
#' @name hierarchy-methods
NULL

#' @rdname hierarchy-methods
#' @export
summary.cp_hierarchy <- function(object, ...) {
  s <- object$settlements
  out <- list(n = nrow(s), centrality_index = object$centrality_index)
  if (!is.null(s$functional_level)) out$functional_levels <- table(level = s$functional_level)
  if (!is.null(s$integrated_level)) out$integrated_levels <- table(level = s$integrated_level)
  if (!is.null(object$scalogram)) out$scalogram <- unlist(object$scalogram[c("n_errors", "CR", "MMR", "CS")])
  if (!is.null(object$nodal)) {
    out$nodal_regions <- sort(table(region = object$nodal$region), decreasing = TRUE)
  }
  if (!is.null(object$polycentricity)) {
    p <- object$polycentricity
    out$polycentricity <- c(centres = length(p$centres), functional_polycentricity = p$functional_polycentricity,
                            top_share = p$top_share)
    out$polycentricity_from <- p$levels_from
  }
  if (!is.null(object$flow_system)) out$flow_system <- unlist(object$flow_system)
  if (!is.null(object$agreement)) out$agreement <- unlist(object$agreement[c("agreement", "kappa", "spearman")])
  if (!is.null(object$rank_size)) out$rank_size <- unlist(object$rank_size[c("alpha", "se", "r_squared", "n")])
  if (!is.null(object$primacy)) out$primacy <- object$primacy
  if (!is.null(object$clark_evans)) out$clark_evans <- unlist(object$clark_evans[c("r_obs", "r_exp", "R", "z", "p")])
  if (!is.null(object$spacing)) out$spacing <- object$spacing
  class(out) <- "summary.cp_hierarchy"
  out
}

#' @rdname hierarchy-methods
#' @export
print.summary.cp_hierarchy <- function(x, ...) {
  cat(sprintf("Settlement hierarchy of %d settlements\n", x$n))
  show <- function(title, v) {
    cat("\n", title, "\n", sep = "")
    print(v)
  }
  if (!is.null(x$functional_levels)) {
    show(sprintf("Functional levels (services, %s centrality):", gsub("_", " ", x$centrality_index)),
         x$functional_levels)
  }
  if (!is.null(x$scalogram)) show("Scalogram:", values(x$scalogram))
  if (!is.null(x$integrated_levels)) show("Integrated levels (sector flows):", x$integrated_levels)
  if (!is.null(x$agreement)) show("Agreement of functional and integrated levels:", values(x$agreement))
  if (!is.null(x$nodal_regions)) show("Nodal regions (settlements per terminal centre):", x$nodal_regions)
  if (!is.null(x$polycentricity)) {
    show(sprintf("Polycentricity among the level 1 and 2 centres (%s levels):", x$polycentricity_from),
         values(x$polycentricity))
  }
  if (!is.null(x$flow_system)) show("Flow system (all settlements):", values(x$flow_system))
  if (!is.null(x$rank_size)) show("Rank-size:", values(x$rank_size))
  if (!is.null(x$primacy)) show("Primacy:", values(x$primacy))
  if (!is.null(x$clark_evans)) show("Clark-Evans:", values(x$clark_evans))
  if (!is.null(x$spacing)) show("Spacing of centres by level:", x$spacing)
  invisible(x)
}

#' @rdname hierarchy-methods
#' @export
print.cp_hierarchy <- function(x, ...) {
  s <- x$settlements
  cat(sprintf("Settlement hierarchy of %d settlements\n", nrow(s)))
  if (!is.null(s$functional_level)) {
    cat(sprintf("  functional levels (%s centrality): %s; scalogram CR = %s\n",
                gsub("_", " ", x$centrality_index), level_counts(s$functional_level), num(x$scalogram$CR)))
  }
  if (!is.null(s$integrated_level)) {
    cat(sprintf("  integrated levels (%d sectors): %s\n", length(x$integrated$weights),
                level_counts(s$integrated_level)))
  }
  if (!is.null(x$agreement)) {
    cat(sprintf("  agreement of the two hierarchies: %s exact, weighted kappa = %s\n",
                num(x$agreement$agreement), num(x$agreement$kappa)))
  }
  if (!is.null(x$nodal)) {
    cat(sprintf("  nodal regions: %s\n", count_of(sum(x$nodal$terminal), "terminal centre")))
  }
  if (!is.null(x$polycentricity)) {
    p <- x$polycentricity
    cat(sprintf("  among the %d level 1-2 centres: functional polycentricity = %s, largest receives %s %% of their inflow\n",
                length(p$centres), num(p$functional_polycentricity), num(100 * p$top_share, 1)))
  }
  if (!is.null(x$rank_size)) cat(sprintf("  rank-size alpha = %s\n", num(x$rank_size$alpha)))
  cat("Use summary() for details and $settlements for the table.\n")
  invisible(x)
}

#' @rdname hierarchy-methods
#' @export
as.data.frame.cp_hierarchy <- function(x, row.names = NULL, optional = FALSE, ...) {
  x$settlements
}
