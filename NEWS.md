# hodgerank 0.1.0

* Data-first, pipe-friendly constructors: `hr_edges()`, `hr_counts()`,
  `hr_ab()` and `hr_standardize()` take a data frame followed by bare column
  names, or plain vectors.
* `tidy()`, `glance()` and `augment()` methods return tibbles for fits, cyclic
  shares, standardized fits and traffic budgets; `hr_triangles()` returns a
  tibble.
* `autoplot()` methods (ggplot2) for scores, the comparison graph with
  residuals, the decomposition, the bootstrap null, triangles, standardized
  scores and the traffic budget; base-graphics `plot()` methods for fits,
  cyclic shares and budgets.
* First release: HodgeRank fits from choices, counts, A/B test summaries or
  arbitrary pairwise estimates; curl and harmonic decomposition; cyclic share
  with a parametric bootstrap reference and an interval by test inversion;
  triangle tests with family-wise p-values; composition-standardized flows;
  traffic-budget power for tournament design.
* `cyclic_share()` shrinks the Bradley-Terry strengths of the bootstrap null
  (`shrink = "eb"`, the default, `"match"`, `"ml"` or `"none"`). In
  simulations the default kept its nominal size with five or more comparisons
  per pair and with Poisson(3) meetings; with a single comparison per pair no
  option gave a calibrated test, and `cyclic_share()` now warns in such
  designs.
