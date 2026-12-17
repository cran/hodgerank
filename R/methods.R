#' @export
print.hodgerank <- function(x, ...) {
  cat("HodgeRank fit:", x$n, "items,", x$m, "compared pairs,", x$ncomp, if (x$ncomp == 1) "component\n" else "components\n")
  if (x$df > 0) {
    cat("  Inconsistency Q = ", format(x$Q, digits = 5), " on ", x$df, " df (chi-square p = ",
        format.pval(x$p_chisq, digits = 3), ")\n", sep = "")
    if (isTRUE(x$decomposed)) {
      cat("    curl (triangles): ", format(x$Q_curl, digits = 5), " on ", x$df_curl, " df; harmonic (longer loops): ",
          format(x$Q_harm, digits = 5), " on ", x$df_harm, " df\n", sep = "")
    }
    cat("  Raw cyclic share Q / energy = ", format(x$Q / x$energy, digits = 3),
        " (see cyclic_share() for the noise-corrected share)\n", sep = "")
  } else cat("  The design has no loops: every set of flows is consistent with one ranking\n")
  o <- order(-x$scores)[seq_len(min(5, x$n))]
  cat("  Top items:", paste0(x$items[o], " (", formatC(x$scores[o], format = "f", digits = 2), ")", collapse = ", "), "\n")
  invisible(x)
}

#' Summary of a HodgeRank fit
#'
#' @param object A `hodgerank` object.
#' @param ... Not used.
#' @return An object of class `summary.hodgerank` with the score table and
#'   the decomposition of `Q`.
#' @examples
#' fit <- hodgerank(hr_edges(taste_test$winner, taste_test$loser))
#' summary(fit)
#' @export
summary.hodgerank <- function(object, ...) {
  tab <- as.data.frame(tidy.hodgerank(object))
  dec <- data.frame(part = c("Total", "Curl (triangles)", "Harmonic (longer loops)"),
                    Q = c(object$Q, if (isTRUE(object$decomposed)) c(object$Q_curl, object$Q_harm) else c(NA, NA)),
                    df = c(object$df, if (isTRUE(object$decomposed)) c(object$df_curl, object$df_harm) else c(NA, NA)),
                    p_chisq = c(object$p_chisq, if (isTRUE(object$decomposed)) c(object$p_curl, object$p_harm) else c(NA, NA)))
  structure(list(scores = tab, decomposition = dec, n = object$n, m = object$m, ncomp = object$ncomp),
            class = "summary.hodgerank")
}

#' @export
print.summary.hodgerank <- function(x, ...) {
  cat("HodgeRank:", x$n, "items,", x$m, "compared pairs,", x$ncomp, "component(s)\n\nScores\n")
  print(x$scores, row.names = FALSE, digits = 3)
  cat("\nDecomposition of the inconsistency\n")
  print(x$decomposition, row.names = FALSE, digits = 4)
  invisible(x)
}

#' @export
coef.hodgerank <- function(object, ...) object$scores

#' @export
vcov.hodgerank <- function(object, ...) {
  if (is.null(object$vcov)) stop("refit with se = TRUE")
  object$vcov
}

#' Plot HodgeRank scores
#'
#' Dot chart of the scores with intervals of plus or minus `z` standard
#' errors, items ordered by score.
#'
#' @param x A `hodgerank` object.
#' @param z Multiplier of the standard error.
#' @param ... Passed to [graphics::dotchart()].
#' @return `x`, invisibly.
#' @examples
#' fit <- hodgerank(hr_edges(taste_test$winner, taste_test$loser))
#' plot(fit)
#' @export
plot.hodgerank <- function(x, z = 1.96, ...) {
  o <- order(x$scores); s <- x$scores[o]; se <- x$se[o]
  lim <- range(c(s - z * se, s + z * se), na.rm = TRUE)
  dotchart(s, labels = x$items[o], xlim = lim, xlab = "HodgeRank score", pch = 19, ...)
  if (all(is.finite(se))) segments(s - z * se, seq_along(s), s + z * se, seq_along(s))
  abline(v = 0, lty = 3)
  invisible(x)
}
