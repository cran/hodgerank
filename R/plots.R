# Colours of the package plots: two categorical hues that stay apart under the common forms of colour
# vision deficiency, a diverging blue to red scale with a neutral grey midpoint, and grey inks.
hr_pal <- c(blue = "#2a78d6", orange = "#eb6834", red = "#e34948", mid = "#e1e0d9", ink = "#52514e",
            muted = "#898781", rule = "#c3c2b7")

hr_theme <- function(base_size = 11) {
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   panel.grid.major = ggplot2::element_line(colour = "#e1e0d9", linewidth = 0.3),
                   axis.text = ggplot2::element_text(colour = hr_pal[["ink"]]),
                   plot.subtitle = ggplot2::element_text(colour = hr_pal[["ink"]]),
                   plot.title.position = "plot", legend.position = "bottom", legend.box = "vertical",
                   legend.margin = ggplot2::margin(0, 0, 0, 0))
}

check_ggplot2 <- function() rlang::check_installed("ggplot2", reason = "to draw hodgerank plots with autoplot()")

#' Plots of HodgeRank results with ggplot2
#'
#' `autoplot()` methods for the results of the package. They need
#' \pkg{ggplot2} and return a `ggplot` object, which can be modified as
#' usual.
#'
#' * A fit, `type = "scores"`: the scores with confidence intervals, items
#'   ordered by score.
#' * A fit, `type = "graph"`: the comparison graph, items on a circle in the
#'   order of their scores (the top item at twelve o'clock, then clockwise).
#'   Each compared pair is a line whose width grows with its weight and whose
#'   colour is the standardized residual measured in the direction of the
#'   ranking: red where the lower-ranked item does better than the scores
#'   imply (evidence against the ranking, the cyclic part), blue where the
#'   higher-ranked item does better than implied. `residual = "curl"` or
#'   `"harmonic"` colours by the local part (triangles) or the global part
#'   (longer loops) of the residual only.
#' * A fit, `type = "decomposition"`: the weighted energy of the flows split
#'   into the part a ranking explains and the local and global cyclic parts.
#' * [cyclic_share()]: the bootstrap null distribution of `Q` with the
#'   observed value.
#' * [hr_triangles()]: the `n` triangles with the largest |z|, coloured by
#'   the Benjamini-Hochberg decision, with a different symbol for majority
#'   cycles.
#' * [hr_standardize()]: pooled and standardized scores of each item.
#' * [hr_budget()]: power of the consistency test against the number of
#'   tests, with the best number marked.
#'
#' @param object A result of the package.
#' @param type For a fit: `"scores"`, `"graph"` or `"decomposition"`.
#' @param conf.level Confidence level of the score intervals.
#' @param residual For `type = "graph"`: `"total"`, `"curl"` or `"harmonic"`.
#' @param n Number of triangles shown.
#' @param alpha Level of the Benjamini-Hochberg decision.
#' @param ... Not used.
#' @return A `ggplot` object.
#' @name hodgerank-autoplot
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   library(ggplot2)
#'   fit <- taste_test |> hr_edges(winner, loser) |> hodgerank()
#'   autoplot(fit)
#'   autoplot(fit, type = "graph")
#'   autoplot(fit, type = "decomposition")
#'   autoplot(cyclic_share(fit, B = 99))
#'   autoplot(hr_triangles(fit))
#'   autoplot(taste_test |> hr_standardize(winner, loser, segment))
#'   autoplot(hr_budget(n = 12, N = 40000, gamma2 = 0.004))
#' }
NULL

#' @rdname hodgerank-autoplot
#' @exportS3Method ggplot2::autoplot
autoplot.hodgerank <- function(object, type = c("scores", "graph", "decomposition"), conf.level = 0.95,
                               residual = c("total", "curl", "harmonic"), ...) {
  check_ggplot2()
  type <- match.arg(type); residual <- match.arg(residual)
  switch(type,
         scores = plot_scores(object, conf.level),
         graph = plot_graph(object, residual),
         decomposition = plot_decomposition(object))
}

plot_scores <- function(fit, conf.level) {
  d <- tidy.hodgerank(fit, conf.int = TRUE, conf.level = conf.level)
  d$item <- factor(d$item, levels = rev(d$item))
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$score, y = .data$item)) +
    ggplot2::geom_vline(xintercept = 0, colour = hr_pal[["rule"]], linewidth = 0.4)
  if (all(is.finite(d$std.error)))
    p <- p + ggplot2::geom_linerange(ggplot2::aes(xmin = .data$conf.low, xmax = .data$conf.high),
                                     colour = hr_pal[["blue"]], linewidth = 0.6)
  p + ggplot2::geom_point(colour = hr_pal[["blue"]], size = 2.4) +
    ggplot2::labs(x = "HodgeRank score (log-odds scale)", y = NULL,
                  subtitle = if (all(is.finite(d$std.error))) paste0("Scores with ", 100 * conf.level, "% intervals") else "Scores") +
    hr_theme() + ggplot2::theme(panel.grid.major.y = ggplot2::element_blank())
}

plot_graph <- function(fit, residual) {
  n <- fit$n; o <- order(-fit$scores)
  ang <- pi / 2 - 2 * pi * (seq_len(n) - 1) / n
  pos <- data.frame(item = fit$items[o], x = cos(ang), y = sin(ang), ang = ang,
                    lab = paste0(seq_len(n), ". ", fit$items[o]), stringsAsFactors = FALSE)
  e <- fit$edges
  r <- switch(residual, total = e$resid,
              curl = if (is.null(e$resid_curl)) stop("refit with decompose = TRUE") else e$resid_curl,
              harmonic = if (is.null(e$resid_harm)) stop("refit with decompose = TRUE") else e$resid_harm)
  hi_first <- fit$scores[e$i] >= fit$scores[e$j]
  z <- sqrt(e$w) * ifelse(hi_first, r, -r)
  pi_ <- match(e$item_i, pos$item); pj <- match(e$item_j, pos$item)
  d <- data.frame(x = pos$x[pi_], y = pos$y[pi_], xend = pos$x[pj], yend = pos$y[pj], z = z, w = sqrt(e$w))
  d <- d[order(abs(d$z)), , drop = FALSE]
  lim <- max(2, max(abs(d$z), na.rm = TRUE))
  pos$hjust <- ifelse(abs(cos(pos$ang)) < 0.2, 0.5, ifelse(cos(pos$ang) > 0, 0, 1))
  lab_r <- 1.09
  ggplot2::ggplot() +
    ggplot2::geom_segment(data = d, ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend,
                                                 colour = .data$z, linewidth = .data$w), lineend = "round") +
    ggplot2::geom_point(data = pos, ggplot2::aes(x = .data$x, y = .data$y), size = 3, colour = hr_pal[["ink"]]) +
    ggplot2::geom_text(data = pos, ggplot2::aes(x = lab_r * .data$x, y = lab_r * .data$y, label = .data$lab, hjust = .data$hjust),
                       size = 3.2, colour = hr_pal[["ink"]]) +
    ggplot2::scale_colour_gradient2(low = hr_pal[["red"]], mid = hr_pal[["mid"]], high = hr_pal[["blue"]], midpoint = 0,
                                    limits = c(-lim, lim), oob = function(v, ...) pmax(-lim, pmin(lim, v)),
                                    name = "Standardized residual\n(red: against the ranking)") +
    ggplot2::scale_linewidth(range = c(0.3, 1.8), guide = "none") +
    ggplot2::coord_equal(xlim = c(-1.6, 1.6), ylim = c(-1.25, 1.25), clip = "off") +
    ggplot2::labs(subtitle = paste0("Comparison graph, items in score order; ",
                                    c(total = "total", curl = "local (curl)", harmonic = "global (harmonic)")[residual],
                                    " residual")) +
    ggplot2::theme_void(base_size = 11) +
    ggplot2::theme(legend.position = "bottom", plot.subtitle = ggplot2::element_text(colour = hr_pal[["ink"]]),
                   plot.margin = ggplot2::margin(8, 8, 8, 8))
}

plot_decomposition <- function(fit) {
  dec <- isTRUE(fit$decomposed)
  part <- if (dec) c("Ranking (gradient)", "Local cycles (curl)", "Global cycles (harmonic)") else c("Ranking (gradient)", "Cycles (residual)")
  en <- if (dec) c(fit$energy - fit$Q, fit$Q_curl, fit$Q_harm) else c(fit$energy - fit$Q, fit$Q)
  d <- data.frame(part = factor(part, levels = rev(part)), energy = en, share = en / fit$energy,
                  kind = factor(c("Explained by a ranking", rep("Cyclic", length(part) - 1)),
                                levels = c("Explained by a ranking", "Cyclic")))
  ggplot2::ggplot(d, ggplot2::aes(x = .data$share, y = .data$part, fill = .data$kind)) +
    ggplot2::geom_col(width = 0.6) +
    ggplot2::geom_text(ggplot2::aes(label = paste0(formatC(100 * .data$share, format = "f", digits = 1), "%")),
                       hjust = -0.15, size = 3.3, colour = hr_pal[["ink"]]) +
    ggplot2::scale_fill_manual(values = c("Explained by a ranking" = hr_pal[["blue"]], "Cyclic" = hr_pal[["orange"]]), name = NULL) +
    ggplot2::scale_x_continuous(labels = function(v) paste0(100 * v, "%"), limits = c(0, 1.12), breaks = seq(0, 1, 0.25)) +
    ggplot2::labs(x = "Share of the weighted flow energy", y = NULL,
                  subtitle = paste0("Q = ", format(fit$Q, digits = 4), " on ", fit$df, " df; cyclic parts include noise")) +
    hr_theme() + ggplot2::theme(panel.grid.major.y = ggplot2::element_blank())
}

#' @rdname hodgerank-autoplot
#' @exportS3Method ggplot2::autoplot
autoplot.hr_cyclic <- function(object, ...) {
  check_ggplot2()
  pct <- function(v) formatC(100 * v, format = "f", digits = 1)
  sub <- paste0("Cyclic share ", pct(object$kappa), "% [", pct(object$lo), ", ", pct(object$hi), "]; p = ",
                format.pval(object$p, digits = 3))
  if (is.null(object$draws)) {
    xs <- seq(0, max(object$Q, stats::qchisq(0.999, object$df)) * 1.05, length.out = 400)
    d <- data.frame(Q = xs, density = stats::dchisq(xs, object$df))
    p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$Q, y = .data$density)) +
      ggplot2::geom_line(colour = hr_pal[["blue"]], linewidth = 0.7) +
      ggplot2::labs(y = "Chi-square density")
  } else {
    d <- data.frame(Q = object$draws$Q)
    p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$Q)) +
      ggplot2::geom_histogram(bins = 30, fill = hr_pal[["blue"]], colour = "white", linewidth = 0.3) +
      ggplot2::labs(y = "Bootstrap draws")
  }
  p + ggplot2::geom_vline(xintercept = object$Q, colour = hr_pal[["orange"]], linewidth = 0.9) +
    ggplot2::annotate("text", x = object$Q, y = Inf, label = "observed Q ", hjust = 1, vjust = 1.5, size = 3.3,
                      colour = hr_pal[["ink"]]) +
    ggplot2::expand_limits(x = object$Q * 1.04) +
    ggplot2::labs(x = "Q under a single ranking", subtitle = sub) + hr_theme()
}

#' @rdname hodgerank-autoplot
#' @exportS3Method ggplot2::autoplot
autoplot.hr_triangles <- function(object, n = 20, alpha = 0.05, ...) {
  check_ggplot2()
  if (nrow(object) == 0) stop("no triangles to plot")
  d <- as.data.frame(object)[seq_len(min(n, nrow(object))), , drop = FALSE]
  d$label <- paste(d$item_i, d$item_j, d$item_k, sep = ", ")
  d$label <- factor(d$label, levels = rev(unique(d$label)))
  d$decision <- factor(ifelse(d$q_bh < alpha, paste0("BH q < ", alpha), "Not significant"),
                       levels = c(paste0("BH q < ", alpha), "Not significant"))
  d$cycle <- factor(ifelse(d$majority_cycle %in% TRUE, "Majority cycle", "No majority cycle"),
                    levels = c("Majority cycle", "No majority cycle"))
  zc <- stats::qnorm(0.975); lim <- max(abs(d$z), zc) * 1.08
  ggplot2::ggplot(d, ggplot2::aes(x = .data$z, y = .data$label)) +
    ggplot2::geom_vline(xintercept = 0, colour = hr_pal[["rule"]], linewidth = 0.4) +
    ggplot2::geom_vline(xintercept = c(-zc, zc), colour = hr_pal[["muted"]], linewidth = 0.3, linetype = "dashed") +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = .data$z, yend = .data$label, colour = .data$decision), linewidth = 0.5) +
    ggplot2::geom_point(ggplot2::aes(colour = .data$decision, shape = .data$cycle), size = 2.6) +
    ggplot2::scale_colour_manual(values = stats::setNames(c(hr_pal[["orange"]], hr_pal[["blue"]]), levels(d$decision)),
                                 name = NULL) +
    ggplot2::scale_shape_manual(values = c("Majority cycle" = 17, "No majority cycle" = 16), name = NULL) +
    ggplot2::scale_x_continuous(limits = c(-lim, lim)) +
    ggplot2::labs(x = "Curl z statistic of the triangle", y = NULL,
                  subtitle = paste0(nrow(d), " of ", nrow(object), " triangles, largest |z| first; dashed at |z| = 1.96")) +
    hr_theme() + ggplot2::theme(panel.grid.major.y = ggplot2::element_blank())
}

#' @rdname hodgerank-autoplot
#' @exportS3Method ggplot2::autoplot
autoplot.hr_standardized <- function(object, ...) {
  check_ggplot2()
  tb <- tidy.hr_standardized(object)
  tb$item <- factor(tb$item, levels = rev(tb$item))
  d <- rbind(data.frame(item = tb$item, score = tb$pooled, flows = "Pooled"),
             data.frame(item = tb$item, score = tb$standardized, flows = "Standardized"))
  d$flows <- factor(d$flows, levels = c("Pooled", "Standardized"))
  ggplot2::ggplot(d, ggplot2::aes(x = .data$score, y = .data$item)) +
    ggplot2::geom_vline(xintercept = 0, colour = hr_pal[["rule"]], linewidth = 0.4) +
    ggplot2::geom_line(ggplot2::aes(group = .data$item), colour = hr_pal[["rule"]], linewidth = 0.8) +
    ggplot2::geom_point(ggplot2::aes(colour = .data$flows), size = 2.6) +
    ggplot2::scale_colour_manual(values = c(Pooled = hr_pal[["orange"]], Standardized = hr_pal[["blue"]]), name = NULL) +
    ggplot2::labs(x = "HodgeRank score (log-odds scale)", y = NULL,
                  subtitle = paste0("Pooled and composition-standardized scores (", length(object$weights), " strata, ",
                                    object$pairs, " pairs)")) +
    hr_theme() + ggplot2::theme(panel.grid.major.y = ggplot2::element_blank())
}

#' @rdname hodgerank-autoplot
#' @exportS3Method ggplot2::autoplot
autoplot.hr_budget <- function(object, ...) {
  check_ggplot2()
  d <- data.frame(m = object$m, power = object$power)
  b <- attr(object, "best"); no <- attr(object, "normal_optimum")
  ggplot2::ggplot(d, ggplot2::aes(x = .data$m, y = .data$power)) +
    ggplot2::geom_vline(xintercept = no, colour = hr_pal[["muted"]], linewidth = 0.4, linetype = "dotted") +
    ggplot2::geom_line(colour = hr_pal[["blue"]], linewidth = 0.8) +
    ggplot2::geom_point(data = d[d$m == b, , drop = FALSE], colour = hr_pal[["orange"]], size = 2.8) +
    ggplot2::annotate("text", x = b, y = d$power[d$m == b], label = paste0("  best: ", b, " tests"), hjust = 0, vjust = -0.6,
                      size = 3.3, colour = hr_pal[["ink"]]) +
    ggplot2::scale_y_continuous(limits = c(0, 1), labels = function(v) paste0(100 * v, "%")) +
    ggplot2::labs(x = "Number of tests (compared pairs)", y = "Power of the consistency test",
                  subtitle = paste0("Fixed traffic budget; dotted line at 2(n - 1) = ", no)) +
    hr_theme()
}

#' Base-graphics plots of a cyclic share and a traffic budget
#'
#' Without \pkg{ggplot2}: the bootstrap null distribution of `Q` with the
#' observed value, and the power of the consistency test against the number
#' of tests. See [hodgerank-autoplot] for the ggplot2 versions.
#'
#' @param x An `hr_cyclic` or `hr_budget` object.
#' @param ... Passed to [graphics::hist()] or [graphics::plot()].
#' @return `x`, invisibly.
#' @examples
#' fit <- hodgerank(hr_edges(taste_test$winner, taste_test$loser))
#' plot(cyclic_share(fit, B = 99))
#' plot(hr_budget(n = 12, N = 40000, gamma2 = 0.004))
#' @name hodgerank-baseplots
NULL

#' @rdname hodgerank-baseplots
#' @export
plot.hr_cyclic <- function(x, ...) {
  if (is.null(x$draws)) {
    xs <- seq(0, max(x$Q, stats::qchisq(0.999, x$df)) * 1.05, length.out = 400)
    graphics::plot(xs, stats::dchisq(xs, x$df), type = "l", xlab = "Q under a single ranking", ylab = "Chi-square density",
                   col = hr_pal[["blue"]], ...)
  } else {
    graphics::hist(x$draws$Q, breaks = 30, col = hr_pal[["blue"]], border = "white", main = "",
                   xlab = "Q under a single ranking", xlim = range(c(x$draws$Q, x$Q)), ...)
  }
  graphics::abline(v = x$Q, col = hr_pal[["orange"]], lwd = 2)
  invisible(x)
}

#' @rdname hodgerank-baseplots
#' @export
plot.hr_budget <- function(x, ...) {
  graphics::plot(x$m, x$power, type = "l", col = hr_pal[["blue"]], lwd = 2, ylim = c(0, 1),
                 xlab = "Number of tests (compared pairs)", ylab = "Power of the consistency test", ...)
  graphics::abline(v = attr(x, "normal_optimum"), lty = 3, col = hr_pal[["muted"]])
  b <- attr(x, "best"); graphics::points(b, x$power[x$m == b], pch = 19, col = hr_pal[["orange"]])
  invisible(x)
}
