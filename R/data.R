#' Paired choices among eight snacks (simulated)
#'
#' Paired taste tests among eight snacks by two age segments. Each segment
#' ranks the snacks consistently, but the segments disagree, and the share of
#' each segment differs across pairs. The pooled choices therefore contain
#' cycles that standardization by segment removes.
#'
#' @format A data frame with one row per choice:
#' \describe{
#'   \item{winner}{The snack chosen.}
#'   \item{loser}{The other snack.}
#'   \item{segment}{Age segment of the taster, `"Under 35"` or `"35 and over"`.}
#' }
#' @source Simulated; the code is in `data-raw/datasets.R` of the GitHub
#'   repository <https://github.com/nkorf/hodgerank>.
#' @examples
#' head(taste_test)
#' table(taste_test$segment)
"taste_test"

#' A tournament of A/B tests among ten landing pages (simulated)
#'
#' Twenty A/B tests among ten landing pages: a champion-challenger chain plus
#' eleven further tests, each split by device. Mobile and desktop visitors
#' rank the pages differently and the share of mobile visitors differs
#' across tests.
#'
#' @format A data frame with one row per test and device:
#' \describe{
#'   \item{test}{Test identifier.}
#'   \item{month}{Month of the test.}
#'   \item{device}{`"Mobile"` or `"Desktop"`.}
#'   \item{variant_a, variant_b}{The two pages of the test.}
#'   \item{n_a, conv_a}{Visitors and conversions of page `a`.}
#'   \item{n_b, conv_b}{Visitors and conversions of page `b`.}
#' }
#' @source Simulated; the code is in `data-raw/datasets.R` of the GitHub
#'   repository <https://github.com/nkorf/hodgerank>.
#' @examples
#' head(ab_tests)
#' cycle_rank(hr_edges(ab_tests$variant_a, ab_tests$variant_b))
"ab_tests"
