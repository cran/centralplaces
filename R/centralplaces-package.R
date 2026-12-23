#' centralplaces: Settlement Hierarchies from Service Inventories and Flows
#'
#' Central-place and settlement-system analysis in base R. Two kinds of
#' evidence rank settlements into service tiers:
#'
#' * the inventory of central functions each settlement offers: the Guttman
#'   scalogram ([scalogram()]), centrality indices ([centrality_scores()]),
#'   population thresholds of functions ([function_thresholds()]) and the
#'   classification of scores into levels ([classify_hierarchy()], [gvf()]);
#' * the flows of people who travel for services: flow matrices
#'   ([flow_matrix()]), dominant flows and nodal regions ([dominant_flows()]),
#'   flow centrality ([flow_centrality()]), indicators of the whole flow system
#'   ([flow_system()]), sector providers ([sector_scores()]) and the integrated
#'   degree ([integrated_degree()]).
#'
#' Rank-size, the Hill tail estimator, the power-law tail and primacy
#' ([rank_size()], [hill_alpha()], [power_law_tail()], [primacy()]),
#' settlement spacing ([clark_evans()],
#' [nearest_higher()]), market areas ([huff()], [breaking_point()]) and the
#' agreement of two hierarchies ([hierarchy_agreement()]) complete the set,
#' together with Intramax functional regions ([intramax()]), production-,
#' attraction- and doubly constrained and unconstrained gravity models
#' fitted by Poisson regression ([fit_interaction()]), two-step floating
#' catchment area accessibility ([accessibility_2sfca()]) and the Monte Carlo
#' stability of the integrated degree ([hierarchy_uncertainty()]).
#' [settlement_hierarchy()] runs the core analyses the inputs allow, and
#' [demo_region()] builds a synthetic region with planted tiers for examples
#' and tests.
#'
#' Inputs are plain data frames, vectors and matrices. 'sf' objects are
#' accepted as well: their geometry column is dropped without loading 'sf'
#' (point coordinates are used when the `x` and `y` columns are missing).
#' Per-settlement results keep the row order of the input, so they can be
#' bound back to the 'sf' object; the exceptions are [scalogram()], which
#' orders settlements by the number of functions, and the `data` of
#' [rank_size()], which is sorted by size.
#'
#' @keywords internal
"_PACKAGE"
