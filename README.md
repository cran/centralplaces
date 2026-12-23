# centralplaces

Settlement hierarchies from service inventories and flows, in base R. Regional and rural
planners rank settlements into service tiers from two kinds of evidence: which central
functions each settlement offers (a services inventory) and where people travel for
services (survey or mobile-phone flows). `centralplaces` turns both into scores, levels,
nodal regions and market areas, with every formula written out and tested against
hand-worked examples.

What it computes:

- **functional hierarchy**: the Guttman scalogram with the coefficients of
  reproducibility and scalability, centrality scores from ubiquity weights or location
  coefficients, and population thresholds of functions estimated by logistic regression;
- **levels**: Fisher's exact optimal classification, head/tail breaks, quantiles, equal
  intervals or fixed breaks, with the goodness of variance fit;
- **flows**: origin-destination matrices, Nystuen-Dacey dominant flows and nodal regions,
  degree, strength, Opsahl degree, PageRank, hub and authority scores and the dominance
  index of each settlement, and the density, reciprocity, entropy and functional
  polycentricity of the flow system;
- **sectors**: providers of each service sector (education, health, trade, ...) and an
  integrated degree across sectors with user-chosen weights and classes, plus the
  multiplex participation coefficient;
- **size and spacing**: rank-size regression with the rank minus one half correction,
  the Hill tail estimator with its Hill plot, the power-law fit of the upper tail with
  its start chosen by the Kolmogorov-Smirnov distance and a bootstrap goodness-of-fit
  test, primacy indices, the Clark-Evans
  nearest-neighbour ratio, the nearest higher-order centre and the spacing of centres by
  level;
- **market areas and accessibility**: Huff probabilities and patronage, Converse
  breaking points, and two-step floating catchment area (2SFCA) accessibility with
  optional distance decay;
- **regions and interaction**: Intramax functional regions, and gravity models of the
  flows (production-, attraction- or doubly constrained, or unconstrained) fitted by
  Poisson regression;
- **comparison and uncertainty**: Cohen's weighted kappa, exact agreement and Spearman
  correlation of two hierarchies, and the Monte Carlo stability of the integrated degree
  under resampled flows and uncertain sector weights.

`settlement_hierarchy()` runs the core analyses the inputs allow, and `demo_region()` builds
a synthetic region of 169 settlements with planted tiers for examples and tests. The
vignette draws the maps with base graphics.

## Installation

```r
# from GitLab
install.packages("remotes")
remotes::install_gitlab("geophilo1/centralplaces", build_vignettes = TRUE)
```

The package needs only base R (`stats`, `utils`, `graphics`, `grDevices`). Plain data
frames and matrices are the inputs; `sf` objects are accepted too (their geometry is
dropped without loading `sf`, and point coordinates are used when `x` and `y` columns are
missing). Per-settlement results keep the row order of the input, so they can be bound
back to an `sf` object; `scalogram()` (ordered by the number of functions) and the data
of `rank_size()` (ordered by size) are the exceptions.

## Usage

```r
library(centralplaces)
region <- demo_region()            # 169 settlements in four planted tiers
s <- region$settlements

# functional hierarchy from the services inventory
scalogram(region$services)
#> Scalogram: 169 settlements x 30 functions, 400 Guttman errors
#>   reproducibility CR = 0.921, minimum marginal MMR = 0.859, scalability CS = 0.440
#>   most ubiquitous: grocery, primary_school, place_of_worship; rarest: vocational_college, shopping_mall, theatre
ub <- centrality_scores(region$services, "ubiquity")
level <- classify_hierarchy(ub$centrality, k = 4)   # Fisher's exact optimal classes
table(level)
#> level
#>   1   2   3   4
#>   1   6   8 154
hierarchy_agreement(level, s$true_level)$kappa      # against the planted tiers
#> [1] 0.9131105

# flows: nodal regions, flow centrality and the integrated degree over four sectors
od <- flow_matrix(region$flows, ids = s$id)          # origin-destination matrix
nod <- dominant_flows(od)
fc <- flow_centrality(od)
head(fc[order(-fc$pagerank), c("id", "in_strength", "pagerank", "dominance")], 3)
#>   id in_strength   pagerank dominance
#> 1 R1      108092 0.36786329 113.91515
#> 3 T2       15626 0.05081080  16.46781
#> 4 T3       11309 0.04005203  11.91824
ig <- integrated_degree(sector_scores(region$flows, ids = s$id))

# everything in one call
h <- settlement_hierarchy(s, region$services, region$flows)
h
#> Settlement hierarchy of 169 settlements
#>   functional levels (ubiquity centrality): 1: 1, 2: 6, 3: 8, 4: 154; scalogram CR = 0.921
#>   integrated levels (4 sectors): 1: 2, 2: 4, 3: 11, 4: 152
#>   agreement of the two hierarchies: 0.953 exact, weighted kappa = 0.820
#>   nodal regions: 1 terminal centre
#>   among the 7 level 1-2 centres: functional polycentricity = 0.495, largest receives 72.4 % of their inflow
#>   rank-size alpha = 0.841
#> Use summary() for details and $settlements for the table.
```

With your own data, `settlements` is a data frame with `id`, `x`, `y` (projected
metres) and `population`; `services` has one row per settlement and one column per
function (outlet counts or presence); `flows` has origin and destination columns and
optionally sector and weight columns (their names are arguments). The vignette,
`vignette("centralplaces")`, runs every step on the demo region with maps.

## Method

**Scalogram.** Presence $b_{ij} = 1[t_{ij} > 0]$ is ordered by the number of functions
of each settlement and the ubiquity of each function. A settlement with $r_i$ functions
should hold the $r_i$ most ubiquitous ones; ties in ubiquity are resolved in the
settlement's favour, so with $H$ the functions above the boundary, $B$ those tied at it and
$k_i = r_i - |H|$, its errors are $E_i = 2(|H \setminus R_i| + \max(0, k_i - |B \cap R_i|))$,
independent of column order. With $E = \sum_i E_i$ in $N$ settlements and $M$ functions,

$$
\mathrm{CR} = 1 - \frac{E}{NM}, \qquad
\mathrm{MMR} = \frac{1}{M}\sum_j \max(p_j, 1 - p_j), \qquad
\mathrm{CS} = \frac{\mathrm{CR} - \mathrm{MMR}}{1 - \mathrm{MMR}}
$$

(Guttman 1944; Menzel 1953). CS of at least 0.6 is a common rule of thumb for a scale.

**Centrality and thresholds.** The ubiquity score gives every function 100 points shared
among the settlements having it, $c_i = \sum_j 1[t_{ij} > 0]\, 100 / n_j$; the location
coefficient shares them among its outlets, $c_i = \sum_j t_{ij}\, 100 / T_j$ (Davies 1967),
which gives a primate centre most of the points. The threshold of a function is the
population a settlement needs to offer it (Berry and Garrison 1958), estimated here as
the population with a fitted probability of one half in
$\mathrm{logit}\, P(\text{present}) = b_0 + b_1 \log_{10} P$, that is $10^{-b_0/b_1}$;
under perfect separation it is the geometric mean of the largest population without and
the smallest with the function.

**Levels.** Fisher's (1958) method minimises the within-class sum of squares exactly by
dynamic programming; head/tail breaks (Jiang 2013) split at the mean while the head
holds fewer than 40 % of the values. The fit is $\mathrm{GVF} = 1 - \mathrm{SDCM}/\mathrm{SDAM}$.

**Flows.** Settlement $i$ is subordinate to the destination $j^{*}$ of its largest
outflow when $\mathrm{size}(j^{*}) > \mathrm{size}(i)$ (Nystuen and Dacey 1961). PageRank
(Brin and Page 1998) solves
$x_j = (1 - d)/n + d \left(\sum_i x_i F_{ij}/s^{out}_i + \sum_{i: s^{out}_i = 0} x_i/n\right)$;
hub and authority scores are the principal eigenvectors of $FF^{\top}$ and $F^{\top}F$
(Kleinberg 1999); the Opsahl degree is $(k^{in})^{1-\alpha}(s^{in})^{\alpha}$ (Opsahl et
al. 2010) and the dominance $s^{in}_i / \bar s^{in}$ (Limtanakool et al. 2007). The
entropy of the system is $-\sum_k z_k \ln z_k / \ln(n(n-1))$ over directed links
(Limtanakool et al. 2007). The functional polycentricity
$1 - \sigma(s^{in}) / \sigma(\max s^{in}, 0)$ (Green 2007; Burger and Meijers 2012) is
not monotone in concentration when taken over many settlements (one receiver of
everything still scores $1 - \sqrt{2/n}$), so `settlement_hierarchy()` reports it among
the centres of levels 1 and 2.

**Integrated degree.** Within each sector the providers' scores become percentiles
(share of providers with a score at most $x_{is}$; non-providers 0), the integrated score
is $S_i = \sum_s w_s p_{is}$ with $\sum_s w_s = 1$, and $S$ is classified. The
participation coefficient is $P_i = \frac{M}{M-1}\left[1 - \sum_s (k_{is}/o_i)^2\right]$
(Battiston et al. 2014).

**Size, spacing and market areas.** Rank-size: OLS of $\ln(r - 1/2)$ on $\ln P$, with
$\mathrm{SE}(\hat\alpha) = \hat\alpha\sqrt{2/n}$ (Gabaix and Ibragimov 2011). Clark-Evans:
$R = \bar r_{\mathrm{obs}} / (1/(2\sqrt{\rho}))$ (Clark and Evans 1954). Huff:
$P_{ij} = A_j^{\alpha} d_{ij}^{-\beta} / \sum_k A_k^{\alpha} d_{ik}^{-\beta}$ (Huff 1964,
with $\alpha = 1$; the exponent is a later generalisation). Breaking point:
$d_B = d_{AB} / (1 + \sqrt{P_A/P_B})$ (Converse 1949). Weighted kappa:
$\kappa_w = 1 - \sum v_{ab}\, o_{ab} / \sum v_{ab}\, e_{ab}$ (Cohen 1968). Hill
estimator: $\hat\alpha_k = [\frac{1}{k}\sum_{i \le k} \ln P_{(i)} - \ln P_{(k+1)}]^{-1}$
with standard error $\hat\alpha_k / \sqrt{k}$ (Hill 1975). Power-law tail: above
$x_{\min}$, $\hat\alpha = 1 + n [\sum \ln(x_i / x_{\min})]^{-1}$ with standard error
$(\hat\alpha - 1)/\sqrt{n}$, $x_{\min}$ chosen by the Kolmogorov-Smirnov distance and a
semi-parametric bootstrap p-value (Clauset et al. 2009). The distance is the two-sided
supremum of their formula and of `ks.test()`; `poweRlaw` and the authors' own code compare
the fitted distribution only with the empirical one just below each size, which gives
distances up to $1/n$ smaller and can move $x_{\min}$ by a few sizes. This $\alpha$ is
the exponent of the density; the rank-size and Hill exponents are the tail index,
$\alpha - 1$, so Zipf's law is a tail index of 1 and a density exponent of 2.

**Regions, interaction and accessibility.** Intramax (Masser and Brown 1975) merges, step
by step, the two regions that maximise $T_{ab}/(O_a D_b) + T_{ba}/(O_b D_a)$. The
production-constrained gravity model
$\log E[T_{ij}] = a_i + \alpha \log A_j - \beta \log d_{ij}$, the attraction-constrained
$\log E[T_{ij}] = b_j + \gamma \log M_i - \beta \log d_{ij}$ and the doubly constrained
$\log E[T_{ij}] = a_i + b_j - \beta \log d_{ij}$ (Wilson 1971) are fitted by Poisson
regression (Flowerdew and Aitkin 1982); the doubly constrained model finds its balancing
factors by iterative proportional fitting and $\beta$ from
$\sum \hat T_{ij} \log d_{ij} = \sum T_{ij} \log d_{ij}$. Two-step floating catchment area
accessibility (Luo and Wang 2003; Luo and Qi 2009):
$R_j = S_j / \sum_{k: d_{kj} \le d_0} w(d_{kj}) P_k$ and
$A_i = \sum_{j: d_{ij} \le d_0} w(d_{ij}) R_j$. The stability of the integrated degree is
the share of Monte Carlo draws, with resampled flows and Dirichlet sector weights, that
keep a settlement at its level (Saisana et al. 2005 for the logic of uncertainty analysis
of composite indicators).

## Related packages

Several CRAN packages cover single steps of this workflow: `flows` selects major flows,
including Nystuen-Dacey dominant flows; `MCI` fits Huff and multiplicative competitive
interaction models to observed market shares; `SpatialPosition` computes potentials and
Reilly and Huff catchment areas; `simodels`, `gravity` and `REAT` fit spatial
interaction and gravity models; `accessibility`, `fca` and `SpatialAcc` compute floating
catchment area and other accessibility measures; `spatstat.explore` has the Clark-Evans
test with edge corrections; `classInt` offers Fisher, head/tail and many other class
intervals; `heavytails` has the Hill estimator among other tail estimators; `poweRlaw`
fits power laws and other heavy-tailed distributions by the method of Clauset et al.
(2009), with the bootstrap test; `uci` computes one urban centrality index; and
`LabourMarketAreas` delineates labour market areas, a kind of functional region, from
commuting flows with a rule-based algorithm. On the demo region `dominant_flows()` gives
the same parents as `flows::nodal_flows()` (flows 2.0.0) for the 23 settlements that
receive flow; `flows` leaves out the settlements that receive no flow at all, because
its dominance test divides by their own inflow, while `dominant_flows()` follows Nystuen
and Dacey (1961) and makes them subordinate to the destination of their largest flow.
`centralplaces` adds what a settlement hierarchy study needs on top of these: the
scalogram and its coefficients, centrality scores from services inventories, population
thresholds of functions, sector providers and the integrated degree with its Monte Carlo
stability, flow centrality and polycentricity among centres, Intramax functional regions
(we found no CRAN implementation of Intramax), the agreement of hierarchies, and the
combined workflow of `settlement_hierarchy()`, in base R, on the same inputs and with
the formulas documented.

## Citation

```r
citation("centralplaces")
```

## References

- Battiston, F., Nicosia, V. and Latora, V. (2014). Structural measures for multiplex
  networks. *Physical Review E*, 89(3), 032804.
  <https://doi.org/10.1103/PhysRevE.89.032804>
- Berry, B. J. L. and Garrison, W. L. (1958). The functional bases of the central place
  hierarchy. *Economic Geography*, 34(2), 145-154. <https://doi.org/10.2307/142299>
- Brin, S. and Page, L. (1998). The anatomy of a large-scale hypertextual Web search
  engine. *Computer Networks and ISDN Systems*, 30(1-7), 107-117.
  <https://doi.org/10.1016/S0169-7552(98)00110-X>
- Burger, M. and Meijers, E. (2012). Form follows function? Linking morphological and
  functional polycentricity. *Urban Studies*, 49(5), 1127-1149.
  <https://doi.org/10.1177/0042098011407095>
- Clark, P. J. and Evans, F. C. (1954). Distance to nearest neighbor as a measure of
  spatial relationships in populations. *Ecology*, 35(4), 445-453.
  <https://doi.org/10.2307/1931034>
- Clauset, A., Shalizi, C. R. and Newman, M. E. J. (2009). Power-law distributions in
  empirical data. *SIAM Review*, 51(4), 661-703. <https://doi.org/10.1137/070710111>
- Cohen, J. (1968). Weighted kappa: nominal scale agreement provision for scaled
  disagreement or partial credit. *Psychological Bulletin*, 70(4), 213-220.
  <https://doi.org/10.1037/h0026256>
- Converse, P. D. (1949). New laws of retail gravitation. *Journal of Marketing*, 14(3),
  379-384. <https://doi.org/10.2307/1248191>
- Davies, W. K. D. (1967). Centrality and the central place hierarchy. *Urban Studies*,
  4(1), 61-79. <https://doi.org/10.1080/00420986720080041>
- Fisher, W. D. (1958). On grouping for maximum homogeneity. *Journal of the American
  Statistical Association*, 53(284), 789-798.
  <https://doi.org/10.1080/01621459.1958.10501479>
- Flowerdew, R. and Aitkin, M. (1982). A method of fitting the gravity model based on the
  Poisson distribution. *Journal of Regional Science*, 22(2), 191-202.
  <https://doi.org/10.1111/j.1467-9787.1982.tb00744.x>
- Gabaix, X. and Ibragimov, R. (2011). Rank - 1/2: a simple way to improve the OLS
  estimation of tail exponents. *Journal of Business and Economic Statistics*, 29(1),
  24-39. <https://doi.org/10.1198/jbes.2009.06157>
- Green, N. (2007). Functional polycentricity: a formal definition in terms of social
  network analysis. *Urban Studies*, 44(11), 2077-2103.
  <https://doi.org/10.1080/00420980701518941>
- Guttman, L. (1944). A basis for scaling qualitative data. *American Sociological
  Review*, 9(2), 139-150. <https://doi.org/10.2307/2086306>
- Hill, B. M. (1975). A simple general approach to inference about the tail of a
  distribution. *The Annals of Statistics*, 3(5), 1163-1174.
  <https://doi.org/10.1214/aos/1176343247>
- Huff, D. L. (1964). Defining and estimating a trading area. *Journal of Marketing*,
  28(3), 34-38. <https://doi.org/10.2307/1249154>
- Jiang, B. (2013). Head/tail breaks: a new classification scheme for data with a
  heavy-tailed distribution. *The Professional Geographer*, 65(3), 482-494.
  <https://doi.org/10.1080/00330124.2012.700499>
- Kleinberg, J. M. (1999). Authoritative sources in a hyperlinked environment. *Journal
  of the ACM*, 46(5), 604-632. <https://doi.org/10.1145/324133.324140>
- Limtanakool, N., Dijst, M. and Schwanen, T. (2007). A theoretical framework and
  methodology for characterising national urban systems on the basis of flows of people:
  empirical evidence for France and Germany. *Urban Studies*, 44(11), 2123-2145.
  <https://doi.org/10.1080/00420980701518990>
- Luo, W. and Qi, Y. (2009). An enhanced two-step floating catchment area (E2SFCA)
  method for measuring spatial accessibility to primary care physicians. *Health and
  Place*, 15(4), 1100-1107. <https://doi.org/10.1016/j.healthplace.2009.06.002>
- Luo, W. and Wang, F. (2003). Measures of spatial accessibility to health care in a GIS
  environment: synthesis and a case study in the Chicago region. *Environment and
  Planning B*, 30(6), 865-884. <https://doi.org/10.1068/b29120>
- Masser, I. and Brown, P. J. B. (1975). Hierarchical aggregation procedures for
  interaction data. *Environment and Planning A*, 7(5), 509-523.
  <https://doi.org/10.1068/a070509>
- Menzel, H. (1953). A new coefficient for scalogram analysis. *Public Opinion
  Quarterly*, 17(2), 268-280. <https://doi.org/10.1086/266460>
- Nystuen, J. D. and Dacey, M. F. (1961). A graph theory interpretation of nodal regions.
  *Papers of the Regional Science Association*, 7(1), 29-42.
  <https://doi.org/10.1007/BF01969070>
- Opsahl, T., Agneessens, F. and Skvoretz, J. (2010). Node centrality in weighted
  networks: generalizing degree and shortest paths. *Social Networks*, 32(3), 245-251.
  <https://doi.org/10.1016/j.socnet.2010.03.006>
- Saisana, M., Saltelli, A. and Tarantola, S. (2005). Uncertainty and sensitivity analysis
  techniques as tools for the quality assessment of composite indicators. *Journal of the
  Royal Statistical Society A*, 168(2), 307-323.
  <https://doi.org/10.1111/j.1467-985X.2005.00350.x>
- Wilson, A. G. (1971). A family of spatial interaction models, and associated
  developments. *Environment and Planning A*, 3(1), 1-32.
  <https://doi.org/10.1068/a030001>

## Contributing and support

Questions, bug reports and feature requests go to the issue tracker,
<https://gitlab.com/geophilo1/centralplaces/-/work_items>. Merge requests are welcome; see
[CONTRIBUTING.md](https://gitlab.com/geophilo1/centralplaces/-/blob/main/CONTRIBUTING.md)
for the development workflow and the tests a change needs, and
[CODE_OF_CONDUCT.md](https://gitlab.com/geophilo1/centralplaces/-/blob/main/CODE_OF_CONDUCT.md)
for the code of conduct.

## Licence

GPL (>= 2), see
[LICENSE.md](https://gitlab.com/geophilo1/centralplaces/-/blob/main/LICENSE.md). Author:
Yusuf Eminoğlu ([ORCID 0009-0005-6000-2934](https://orcid.org/0009-0005-6000-2934)).
