## ----include = FALSE----------------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>", fig.width = 6.5, fig.height = 4, dpi = 96,
                      out.width = "100%")
set.seed(1)
has_gg <- requireNamespace("ggplot2", quietly = TRUE)

## ----message = FALSE----------------------------------------------------------
library(hodgerank)

## ----eval = has_gg, message = FALSE-------------------------------------------
library(ggplot2)

## -----------------------------------------------------------------------------
fit <- taste_test |> hr_edges(winner, loser) |> hodgerank()
fit
tidy(fit, conf.int = TRUE)

## ----eval = has_gg, fig.height = 3.5, fig.alt = "Dot plot of the eight snack scores with confidence intervals."----
autoplot(fit)

## ----eval = has_gg, fig.height = 5, fig.alt = "Comparison graph of the eight snacks on a circle, pairs coloured by the residual against the ranking."----
autoplot(fit, type = "graph")

## ----eval = has_gg, fig.height = 2.6, fig.alt = "Bar chart of the share of flow energy explained by a ranking and by local and global cycles."----
autoplot(fit, type = "decomposition")

## -----------------------------------------------------------------------------
cs <- cyclic_share(fit, B = 199)
cs
tidy(cs)

## ----eval = has_gg, fig.height = 3.2, fig.alt = "Histogram of Q under the bootstrap null with the observed Q marked."----
autoplot(cs)

## -----------------------------------------------------------------------------
tri <- hr_triangles(fit, cs)
tri

## ----eval = has_gg, fig.height = 4, fig.alt = "Lollipop chart of the triangle z statistics, coloured by the Benjamini-Hochberg decision."----
autoplot(tri, n = 12)

## -----------------------------------------------------------------------------
augment(fit)

## -----------------------------------------------------------------------------
s <- taste_test |> hr_standardize(winner, loser, segment)
s
cyclic_share(s$standardized, method = "chisq")

## ----eval = has_gg, fig.height = 3.5, fig.alt = "Dumbbell chart of the pooled and standardized score of each snack."----
autoplot(s)

## -----------------------------------------------------------------------------
fit_ab <- ab_tests |>
  hr_ab(variant_a, variant_b, conv_a, n_a, conv_b, n_b, test = test) |>
  hodgerank()
fit_ab
cyclic_share(fit_ab, B = 199)

## -----------------------------------------------------------------------------
ab_tests |>
  hr_ab(variant_a, variant_b, conv_a, n_a, conv_b, n_b, stratum = device, test = test) |>
  hodgerank() |>
  cyclic_share(B = 199)

## -----------------------------------------------------------------------------
b <- hr_budget(n = 12, N = 40000, gamma2 = 0.004)
attr(b, "best")

## ----eval = has_gg, fig.height = 3.2, fig.alt = "Line chart of the power of the consistency test against the number of tests."----
autoplot(b)

## -----------------------------------------------------------------------------
cyclic_share(fit, B = 199, shrink = "eb")$shrink

