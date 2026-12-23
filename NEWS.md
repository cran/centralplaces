# centralplaces 0.1.0

* First version: central-place and settlement-system analysis in base R.
* Functional hierarchy: the Guttman scalogram with the coefficients of reproducibility,
  minimum marginal reproducibility and scalability (`scalogram()`); ties in ubiquity are
  resolved in each settlement's favour, so the error count does not depend on column
  order. Ubiquity, location-coefficient and count centrality (`centrality_scores()`), and
  population thresholds of functions estimated by logistic regression, with a rule for
  perfectly separated functions and a note for functions found in one settlement only
  (`function_thresholds()`).
* Levels: Fisher's exact optimal classification, head/tail breaks, quantile, equal and
  fixed classes with the goodness of variance fit (`classify_hierarchy()`, `gvf()`), and
  the weighted kappa agreement of two hierarchies (`hierarchy_agreement()`).
* Flows: origin-destination matrices (`flow_matrix()`), Nystuen-Dacey dominant flows and
  nodal regions (`dominant_flows()`), degree, strength, Opsahl degree, PageRank, hub and
  authority scores and dominance (`flow_centrality()`), and the density, reciprocity,
  entropy and functional polycentricity of a flow system (`flow_system()`). The matrix
  argument is called `od`. A missing weight column is announced with a message.
* Sectors: providers of each service sector (`sector_scores()`) and an integrated degree
  with percentile, min-max or rank normalisation, user weights and classes, the
  overlapping degree and the participation coefficient (`integrated_degree()`).
* Size, spacing and market areas: rank-size regression with the rank minus one half
  correction (`rank_size()`), primacy indices (`primacy()`), the Clark-Evans ratio
  (`clark_evans()`), nearest higher-order centres and spacing by level
  (`nearest_higher()`), Huff market areas (`huff()`) and Converse breaking points
  (`breaking_point()`).
* `settlement_hierarchy()` runs the core analyses the inputs allow: the functional level
  rests on the ubiquity score by default, the two levels take their own classification
  arguments (`functional_classes`, `integrated_classes`), the flow columns can be named,
  and the functional polycentricity is reported among the centres of levels 1 and 2.
* Named vectors (populations, sizes, sector weights) and named provider and degree
  matrices are matched by their names, which must cover the settlements or sectors;
  numeric settlement ids are written out in full so that they match across inputs.
* Intramax functional regions by hierarchical aggregation of the flow matrix, with an
  `as.hclust()` method (`intramax()`).
* Gravity models of the flows, production-, attraction- or doubly constrained or
  unconstrained, fitted by Poisson regression, with standard errors, quasi-Poisson
  standard errors, pseudo-R^2 and the implied Huff probabilities (`fit_interaction()`).
  The production- and attraction-constrained models are fitted on origin x destination
  matrices with the origin (or destination) effects solved for; the doubly constrained
  model finds its balancing factors by iterative proportional fitting, with Newton steps
  when that converges slowly (tight clusters, steep decay), and its decay exponent by
  Newton-Raphson, with the standard error of the regression with origin and destination
  dummies. Distance matrices with the names 1, ..., n of `dist()` are taken in the order
  of `od`, matrices named by settlement id are reordered, and names that could mean
  either stop the fit. The fit
  also stops when the maximum-likelihood estimate does not exist: attractiveness (or
  mass) and distance predict the destination (or origin) of every trip exactly, or, in
  the doubly constrained model, the trips are (all but) as short as the outflows and
  inflows allow.
* Two-step floating catchment area accessibility with optional distance decay
  (`accessibility_2sfca()`); `d0 = Inf` puts every supply point within reach.
* Monte Carlo stability of the integrated degree under resampled flows and Dirichlet
  sector weights: level probabilities, modal level, confidence, entropy and the
  probability of keeping the baseline level (`hierarchy_uncertainty()`). The
  multinomial resampling keeps the exact total of every group of flows, also for
  weights that are not whole numbers, and class limits equal to a baseline score are
  moved half-way to the next score.
* Hill estimator of the tail exponent with its Hill plot (`hill_alpha()`).
* Power-law fit of the upper tail with its start chosen by the Kolmogorov-Smirnov distance
  and a semi-parametric bootstrap goodness-of-fit test (`power_law_tail()`); its density
  exponent minus 1 is the tail index that `rank_size()` and `hill_alpha()` estimate.
* `demo_region()` builds a synthetic region of 169 settlements with planted tiers,
  services and sector flows.
* The tests reproduce hand-worked values and compare the network measures with 'igraph'.
