#' Tidy, glance and augment HodgeRank results
#'
#' Methods for the \pkg{generics} verbs used across the tidyverse and by
#' \pkg{broom}. All return tibbles.
#'
#' * `tidy()` of a fit: one row per item with `item`, `score`, `std.error`,
#'   `rank` and, with `conf.int = TRUE`, `conf.low` and `conf.high`.
#' * `glance()` of a fit: one row with the size of the design and the
#'   decomposition of the inconsistency statistic `Q`.
#' * `augment()` of a fit: one row per compared pair with the flow, its
#'   weight, the part explained by the scores (`.fitted`), the residual
#'   (`.resid`), its local and global parts (`.resid_curl` on the triangles,
#'   `.resid_harm` on the longer loops) and the standardized residual
#'   (`.std.resid`).
#' * `tidy()` of [cyclic_share()]: one row with the cyclic share, its
#'   interval and the test of a single ranking.
#' * `tidy()` of [hr_standardize()]: one row per item with the pooled and the
#'   standardized scores and ranks.
#' * `tidy()` of [hr_budget()]: the power of the consistency test for each
#'   number of tests.
#'
#' @param x A `hodgerank` fit or another result of the package.
#' @param conf.int Add a confidence interval for each score.
#' @param conf.level Confidence level of the interval.
#' @param ... Not used.
#' @return A tibble.
#' @name hodgerank-tidiers
#' @examples
#' fit <- taste_test |> hr_edges(winner, loser) |> hodgerank()
#' tidy(fit, conf.int = TRUE)
#' glance(fit)
#' augment(fit)
#' tidy(cyclic_share(fit, B = 99))
NULL

#' @rdname hodgerank-tidiers
#' @exportS3Method generics::tidy
tidy.hodgerank <- function(x, conf.int = FALSE, conf.level = 0.95, ...) {
  out <- tibble::tibble(item = x$items, score = unname(x$scores), std.error = unname(x$se),
                        rank = as.integer(rank(-x$scores, ties.method = "min")))
  if (conf.int) {
    z <- stats::qnorm(1 - (1 - conf.level) / 2)
    out$conf.low <- out$score - z * out$std.error
    out$conf.high <- out$score + z * out$std.error
  }
  out[order(out$rank, out$item), ]
}

#' @rdname hodgerank-tidiers
#' @exportS3Method generics::glance
glance.hodgerank <- function(x, ...) {
  dec <- isTRUE(x$decomposed)
  tibble::tibble(items = x$n, pairs = x$m, components = x$ncomp, Q = x$Q, df = x$df, p.value = x$p_chisq,
                 Q_curl = if (dec) x$Q_curl else NA_real_, df_curl = if (dec) as.integer(x$df_curl) else NA_integer_,
                 Q_harm = if (dec) x$Q_harm else NA_real_, df_harm = if (dec) as.integer(x$df_harm) else NA_integer_,
                 raw_share = x$Q / x$energy, triangles = if (dec) nrow(x$triangles) else NA_integer_)
}

#' @rdname hodgerank-tidiers
#' @exportS3Method generics::augment
augment.hodgerank <- function(x, ...) {
  e <- x$edges
  out <- list(item_i = e$item_i, item_j = e$item_j)
  if (!is.null(e$a)) { out$wins_i <- e$a; out$wins_j <- e$b }
  out <- c(out, list(flow = e$y, weight = e$w, .fitted = e$fitted, .resid = e$resid))
  if (!is.null(e$resid_curl)) { out$.resid_curl <- e$resid_curl; out$.resid_harm <- e$resid_harm }
  out$.std.resid <- sqrt(e$w) * e$resid
  tibble::as_tibble(out)
}

#' @rdname hodgerank-tidiers
#' @exportS3Method generics::tidy
tidy.hr_cyclic <- function(x, ...) {
  tibble::tibble(kappa = x$kappa, conf.low = x$lo, conf.high = x$hi, conf.level = x$level, p.value = x$p,
                 Q = x$Q, df = x$df, Q0 = x$Q0, method = x$method, B = x$B,
                 shrink = if (is.null(x$shrink)) NA_character_ else x$shrink$method,
                 shrink_factor = if (is.null(x$shrink)) NA_real_ else x$shrink$factor)
}

#' @rdname hodgerank-tidiers
#' @exportS3Method generics::tidy
tidy.hr_standardized <- function(x, ...) {
  it <- x$pooled$items; sp <- unname(x$pooled$scores[it]); ss <- unname(x$standardized$scores[it])
  out <- tibble::tibble(item = it, pooled = sp, standardized = ss,
                        rank_pooled = as.integer(rank(-sp, ties.method = "min")),
                        rank_standardized = as.integer(rank(-ss, ties.method = "min")))
  out[order(out$rank_standardized, out$item), ]
}

#' @rdname hodgerank-tidiers
#' @exportS3Method generics::tidy
tidy.hr_budget <- function(x, ...) {
  tibble::tibble(m = x$m, df = x$df, ncp = x$ncp, power = x$power, best = x$m == attr(x, "best"))
}
