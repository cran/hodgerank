#' Traffic budget: how many tests to run
#'
#' With a fixed budget of `N` comparisons split equally over `m` tests among
#' `n` items, more tests give the consistency test more degrees of freedom
#' but less traffic per test. For a departure that is uncorrelated across
#' pairs with mean square `gamma2` on the log-odds scale, the expected
#' noncentrality of `Q` is `N * cbar * gamma2 * (m - n + 1) / m`, where
#' `cbar` is the information per comparison (0.25 for even matches). The
#' power of the level-`alpha` chi-square test follows from the noncentral
#' chi-square distribution with `m - n + 1` degrees of freedom. Under the
#' normal approximation the optimum is `m = 2(n - 1)`.
#'
#' @param n Number of items.
#' @param N Total number of comparisons.
#' @param gamma2 Mean square departure from a single ranking (log-odds).
#' @param cbar Information per comparison.
#' @param m Numbers of tests to evaluate; by default every value from `n` to
#'   `n(n - 1)/2`.
#' @param alpha Level of the test.
#' @return A data frame of class `hr_budget` with `m`, `df`, `ncp`, `power`,
#'   and the best `m` in `attr(, "best")`.
#' @examples
#' b <- hr_budget(n = 12, N = 50000, gamma2 = 0.01)
#' attr(b, "best")
#' @export
hr_budget <- function(n, N, gamma2, cbar = 0.25, m = NULL, alpha = 0.05) {
  if (n < 3) stop("at least three items are needed for a loop")
  if (is.null(m)) m <- seq.int(n, n * (n - 1) / 2)
  if (any(m < n | m > n * (n - 1) / 2)) stop("`m` must lie between n and n(n - 1)/2")
  df <- m - n + 1; ncp <- N * cbar * gamma2 * df / m
  power <- pchisq(qchisq(1 - alpha, df), df, ncp = ncp, lower.tail = FALSE)
  out <- data.frame(m = m, df = df, ncp = ncp, power = power)
  attr(out, "best") <- m[which.max(power)]
  attr(out, "normal_optimum") <- 2 * (n - 1)
  class(out) <- c("hr_budget", "data.frame")
  out
}

#' @export
print.hr_budget <- function(x, ...) {
  b <- attr(x, "best")
  cat("Traffic budget: power of the consistency test by number of tests\n")
  cat("  best m =", b, "with power", format(x$power[x$m == b], digits = 3),
      "; normal-approximation optimum 2(n - 1) =", attr(x, "normal_optimum"), "\n")
  print(utils::head(as.data.frame(x), 10), row.names = FALSE, digits = 3)
  if (nrow(x) > 10) cat("...\n")
  invisible(x)
}
