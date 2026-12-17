#' hodgerank: consistency of pairwise comparisons by combinatorial Hodge theory
#'
#' HodgeRank fits one score per item to pairwise evidence by weighted least
#' squares on the comparison graph and splits what the scores cannot explain
#' into a local part, on the triangles of the design, and a global part, on
#' its longer loops.
#'
#' The main functions are:
#' * [hr_edges()], [hr_counts()] and [hr_ab()] to build the comparison graph
#'   from choices, aggregated counts or A/B test summaries;
#' * [hodgerank()] and [hodgerank_flows()] to fit the scores and decompose the
#'   residual;
#' * [cyclic_share()] for the share of the evidence that no ranking can
#'   represent, with a bootstrap reference and an interval;
#' * [hr_triangles()] to locate inconsistent triads;
#' * [hr_standardize()] for flows standardized for audience composition;
#' * [hr_budget()] and [cycle_rank()] for the design of a tournament;
#' * `tidy()`, `glance()` and `augment()` methods that return tibbles
#'   ([hodgerank-tidiers]) and `autoplot()` methods for \pkg{ggplot2}
#'   ([hodgerank-autoplot]).
#'
#' The constructors take vectors or a data frame followed by bare column
#' names, so an analysis can be written as a pipe:
#' `taste_test |> hr_edges(winner, loser) |> hodgerank() |> tidy()`.
#'
#' @section Related software:
#' Paired-comparison and ranking models that assume one underlying order are
#' available in \pkg{BradleyTerry2} (Turner and Firth 2012), \pkg{PlackettLuce}
#' (Turner et al. 2020), \pkg{prefmod} (Hatzinger and Dittrich 2012) and
#' \pkg{psychotools}; \pkg{eba} fits elimination-by-aspects models, which allow
#' some intransitive choices (Wickelmaier and Schmid 2004). None of them
#' measures or locates the inconsistency of the evidence. In network
#' meta-analysis, `decomp.design()` in \pkg{netmeta} splits the Q statistic into
#' heterogeneity within designs and inconsistency between designs (Krahn,
#' Binder and Koenig 2013), the closest analogue for loops of treatment
#' comparisons. \pkg{AHPtools} checks the consistency of a single
#' analytic-hierarchy-process matrix.
#'
#' HodgeRank itself has been implemented outside CRAN: MATLAB code with Xu et
#' al. (2018), Mathematica code with Oliveira et al. (2024), the Item Response
#' Warehouse vignette on intransitivity in competitions (2026), which computes
#' the HodgeRank cyclic share against a Bradley-Terry bootstrap and showed that
#' the bootstrap needs shrunken strengths when pairs meet rarely (the `shrink`
#' option of [cyclic_share()]), and the spectral inconsistency entropy of
#' Nauheimer (2026, Python), which separates local from systemic
#' contradictions through the eigenspaces of the Hodge Laplacian.
#'
#' @references
#' Hatzinger, R. and Dittrich, R. (2012). prefmod: An R package for modeling
#' preferences based on paired comparisons, rankings, or ratings. *Journal of
#' Statistical Software*, 48(10). \doi{10.18637/jss.v048.i10}
#'
#' Higgins, J. P. T. and Thompson, S. G. (2002). Quantifying heterogeneity in a
#' meta-analysis. *Statistics in Medicine*, 21, 1539-1558.
#' \doi{10.1002/sim.1186}
#'
#' Item Response Warehouse (2026). Are competitions transitive? Cycles and luck
#' in pairwise data. \url{https://itemresponsewarehouse.org/vignettes/intransitivity.html}
#'
#' Jiang, X., Lim, L.-H., Yao, Y. and Ye, Y. (2011). Statistical ranking and
#' combinatorial Hodge theory. *Mathematical Programming*, 127, 203-244.
#' \doi{10.1007/s10107-010-0419-x}
#'
#' Krahn, U., Binder, H. and Koenig, J. (2013). A graphical tool for locating
#' inconsistency in network meta-analyses. *BMC Medical Research Methodology*,
#' 13, 35. \doi{10.1186/1471-2288-13-35}
#'
#' Nauheimer, T. (2026). Spectral inconsistency entropy: distinguishing local
#' from systemic contradictions in pairwise comparison graphs.
#' \url{https://github.com/nauheimervater/spectral-inconsistency-entropy}
#'
#' Oliveira, L., Lunardi, J., Calcada, M., Pereira, A., de Jesuz, D. and
#' Costa, C. (2024). HodgeRank as a new tool to explore the structure of a
#' social representation. *Frontiers in Physics*, 12.
#' \doi{10.3389/fphy.2024.1333727}
#'
#' Turner, H. and Firth, D. (2012). Bradley-Terry models in R: the
#' BradleyTerry2 package. *Journal of Statistical Software*, 48(9).
#' \doi{10.18637/jss.v048.i09}
#'
#' Turner, H., van Etten, J., Firth, D. and Kosmidis, I. (2020). Modelling
#' rankings in R: the PlackettLuce package. *Computational Statistics*, 35,
#' 1027-1057. \doi{10.1007/s00180-020-00959-3}
#'
#' Wickelmaier, F. and Schmid, C. (2004). A Matlab function to estimate choice
#' model parameters from paired-comparison data. *Behavior Research Methods,
#' Instruments, and Computers*, 36, 29-40. \doi{10.3758/BF03195547}
#'
#' Xu, Q., Xiong, J., Chen, X., Huang, Q. and Yao, Y. (2018). HodgeRank with
#' information maximization for crowdsourced pairwise ranking aggregation.
#' *Proceedings of the AAAI Conference on Artificial Intelligence*, 32(1).
#' \doi{10.1609/aaai.v32i1.11619}
#'
#' @keywords internal
#' @importFrom Matrix sparseMatrix crossprod Diagonal forceSymmetric
#' @importFrom stats pchisq qchisq plogis qlogis qnorm dnorm pnorm rbinom runif uniroot p.adjust var sd quantile glm binomial coef predict
#' @importFrom graphics dotchart segments points abline
"_PACKAGE"

#' @importFrom generics tidy
#' @export
generics::tidy

#' @importFrom generics glance
#' @export
generics::glance

#' @importFrom generics augment
#' @export
generics::augment

#' @importFrom rlang .data
NULL
