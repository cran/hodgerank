# hodgerank <img src="man/figures/logo.png" align="right" height="139" alt="hodgerank logo" />

Consistency of pairwise comparisons by combinatorial Hodge theory.

`hodgerank` ranks items from pairwise evidence (A/B test tournaments, paired
choices, votes) by HodgeRank and asks whether the evidence supports one
ranking at all. The weighted residual of the fit is split into a local part
on the triangles of the design and a global part on its longer loops.

## Installation

```r
# development version
# install.packages("remotes")
remotes::install_github("nkorf/hodgerank")
```

## Example

```r
library(hodgerank)
library(ggplot2)

fit <- taste_test |> hr_edges(winner, loser) |> hodgerank()
fit                                    # scores, Q and its curl/harmonic split
tidy(fit, conf.int = TRUE)             # one row per item (tibble)
augment(fit)                           # one row per pair: flow, fitted, curl and harmonic residuals

cs <- cyclic_share(fit, B = 999)       # share no ranking can represent, bootstrap p, interval
hr_triangles(fit, cs)                  # where the inconsistency sits

taste_test |> hr_standardize(winner, loser, segment)   # audience composition
hr_budget(n = 12, N = 40000, gamma2 = 0.004)           # how many tests to run
```

The constructors take a data frame followed by bare column names, as above,
or plain vectors (`hr_edges(taste_test$winner, taste_test$loser)`).

## Plots

`autoplot()` methods draw every result with ggplot2:

```r
autoplot(fit)                          # scores with intervals
autoplot(fit, type = "graph")          # comparison graph, pairs coloured by the residual against the ranking
autoplot(fit, type = "decomposition")  # energy explained by a ranking, local and global cycles
autoplot(cs)                           # bootstrap null of Q
autoplot(hr_triangles(fit, cs))        # the most inconsistent triangles
autoplot(taste_test |> hr_standardize(winner, loser, segment))
autoplot(hr_budget(n = 12, N = 40000, gamma2 = 0.004))
```

<img src="man/figures/README-graph.png" width="48%" alt="Comparison graph of eight snacks, pairs coloured by the residual against the ranking" /> <img src="man/figures/README-triangles.png" width="48%" alt="Triangle z statistics of the snack data" />

## Main functions

| Function | Purpose |
|---|---|
| `hr_edges()`, `hr_counts()`, `hr_ab()` | Comparison graph from choices, counts or A/B test summaries (vectors or data frame) |
| `hodgerank()`, `hodgerank_flows()` | Scores, `Q`, curl and harmonic parts |
| `cyclic_share()` | Cyclic share with bootstrap reference and interval |
| `hr_triangles()` | Triad tests with BH and family-wise p-values |
| `hr_standardize()` | Composition-standardized flows |
| `hr_budget()`, `cycle_rank()` | Design of a tournament under a traffic budget |
| `bradley_terry()` | Bradley-Terry scores by MM |
| `tidy()`, `glance()`, `augment()` | Tibbles of scores, fit statistics and pair residuals |
| `autoplot()`, `plot()` | ggplot2 and base-graphics plots |

## Related software

**R packages for paired comparisons and rankings.** These fit models that
assume one underlying order, without measuring or locating inconsistency:
[BradleyTerry2](https://CRAN.R-project.org/package=BradleyTerry2) (Turner and
Firth 2012), [PlackettLuce](https://CRAN.R-project.org/package=PlackettLuce)
(Turner et al. 2020), [prefmod](https://CRAN.R-project.org/package=prefmod)
(Hatzinger and Dittrich 2012) and
[psychotools](https://CRAN.R-project.org/package=psychotools).
[eba](https://CRAN.R-project.org/package=eba) fits elimination-by-aspects
models, which allow some intransitive choices (Wickelmaier and Schmid 2004).

**Inconsistency in other settings.** In network meta-analysis,
`decomp.design()` in [netmeta](https://CRAN.R-project.org/package=netmeta)
splits the Q statistic into heterogeneity within designs and inconsistency
between designs (Krahn, Binder and König 2013).
[AHPtools](https://CRAN.R-project.org/package=AHPtools) checks the
consistency of a single analytic-hierarchy-process matrix.

**HodgeRank outside CRAN.**

- MATLAB code accompanying Xu et al. (2018):
  [yuany-pku/activesample](https://github.com/yuany-pku/activesample).
- Mathematica code accompanying Oliveira et al. (2024):
  [LunaRNOliveira/hodge-rank-covid](https://github.com/LunaRNOliveira/hodge-rank-covid).
- The Item Response Warehouse vignette
  [Are competitions transitive?](https://itemresponsewarehouse.org/vignettes/intransitivity.html)
  (2026) computes the HodgeRank cyclic share against a Bradley-Terry bootstrap
  across many competition data sets. It shows that the bootstrap needs
  shrunken strengths when pairs meet rarely, which is the `shrink` option of
  `cyclic_share()`. In simulations its default kept the nominal size with five
  or more comparisons per pair; with one comparison per pair no option was
  calibrated, and `cyclic_share()` warns in such designs.
- Spectral inconsistency entropy (Nauheimer 2026, Python):
  [nauheimervater/spectral-inconsistency-entropy](https://github.com/nauheimervater/spectral-inconsistency-entropy)
  separates local from systemic contradictions through the eigenspaces of the
  Hodge Laplacian.
- Smaller implementations: a C# library
  ([andrii2g/hodgerank-cycle-consistency](https://github.com/andrii2g/hodgerank-cycle-consistency)),
  Python notebooks
  ([ctralie/WiMIR2019_HodgeRanking](https://github.com/ctralie/WiMIR2019_HodgeRanking))
  and an R script
  ([maneetmahal/HodgeRanking](https://github.com/maneetmahal/HodgeRanking)).

## References

Hatzinger, R. and Dittrich, R. (2012). prefmod: An R package for modeling
preferences based on paired comparisons, rankings, or ratings. *Journal of
Statistical Software*, 48(10). https://doi.org/10.18637/jss.v048.i10

Jiang, X., Lim, L.-H., Yao, Y. and Ye, Y. (2011). Statistical ranking and
combinatorial Hodge theory. *Mathematical Programming*, 127, 203-244.
https://doi.org/10.1007/s10107-010-0419-x

Krahn, U., Binder, H. and König, J. (2013). A graphical tool for locating
inconsistency in network meta-analyses. *BMC Medical Research Methodology*,
13, 35. https://doi.org/10.1186/1471-2288-13-35

Oliveira, L., Lunardi, J., Calçada, M., Pereira, A., de Jesuz, D. and Costa,
C. (2024). HodgeRank as a new tool to explore the structure of a social
representation. *Frontiers in Physics*, 12.
https://doi.org/10.3389/fphy.2024.1333727

Turner, H. and Firth, D. (2012). Bradley-Terry models in R: the BradleyTerry2
package. *Journal of Statistical Software*, 48(9).
https://doi.org/10.18637/jss.v048.i09

Turner, H., van Etten, J., Firth, D. and Kosmidis, I. (2020). Modelling
rankings in R: the PlackettLuce package. *Computational Statistics*, 35,
1027-1057. https://doi.org/10.1007/s00180-020-00959-3

Wickelmaier, F. and Schmid, C. (2004). A Matlab function to estimate choice
model parameters from paired-comparison data. *Behavior Research Methods,
Instruments, and Computers*, 36, 29-40. https://doi.org/10.3758/BF03195547

Xu, Q., Xiong, J., Chen, X., Huang, Q. and Yao, Y. (2018). HodgeRank with
information maximization for crowdsourced pairwise ranking aggregation.
*Proceedings of the AAAI Conference on Artificial Intelligence*, 32(1).
https://doi.org/10.1609/aaai.v32i1.11619

## License

MIT
