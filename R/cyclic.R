#' Cyclic share of the evidence
#'
#' The share of the systematic pairwise evidence that no single ranking can
#' represent: the excess of the inconsistency statistic `Q` over its value
#' under a single ranking, relative to the systematic energy of the flows,
#' \deqn{\hat\kappa = (Q - \bar Q_0) / (\sum_e w_e y_e^2 - \bar\nu_0),}
#' where \eqn{\bar Q_0} is the mean of `Q` under the null and
#' \eqn{\bar\nu_0} the noise energy of the flows. The interval is obtained by
#' test inversion, as for the heterogeneity share \eqn{I^2} of a
#' meta-analysis: `Q` is scaled to match the mean and variance of the null
#' draws and approximated by a noncentral chi-square variable under a
#' departure.
#'
#' The default reference is a parametric bootstrap on the observed design:
#' for counts, binomial redraws under the Bradley-Terry model fitted to the
#' data; for A/B test summaries from [hr_ab()], binomial redraws of the
#' conversions under one conversion logit per variant plus one baseline per
#' test. `method = "chisq"` uses the chi-square reference with `m - n + c`
#' degrees of freedom instead, which can be badly calibrated when pairs have
#' few comparisons. A custom null can be supplied as a function that returns
#' new flows for the same edges, for example one that redraws whole choice
#' sets to keep the dependence among comparisons from the same respondent.
#'
#' @param fit A `hodgerank` object.
#' @param B Number of bootstrap draws.
#' @param method `"bootstrap"` or `"chisq"`.
#' @param level Confidence level of the interval.
#' @param simulate Optional function of no arguments returning a list with
#'   `y` and `w` for the edges of `fit` (in the order of `fit$edges`) drawn
#'   under the null, and optionally `mu0`, the noise-free null flows.
#' @param shrink Strengths of the default Bradley-Terry null for counts:
#'   `"eb"` (default) rescales the fitted strengths by the square root of the
#'   empirical-Bayes factor (estimated true variance over observed variance),
#'   falling back to `"ml"` when that factor cannot be estimated; `"ml"`
#'   uses random-effects Bradley-Terry with the variance of the strengths
#'   estimated by maximum marginal likelihood (Laplace approximation);
#'   `"match"` takes the factor at which strengths re-estimated from outcomes
#'   simulated at the rescaled strengths have the spread of the fitted ones
#'   (slower, and more conservative in sparse designs);
#'   `"none"` simulates from the fitted strengths as they are. Fitted
#'   strengths include estimation noise, so with few comparisons per pair a
#'   null simulated from them makes outcomes too predictable (a point made by
#'   the Item Response Warehouse vignette on intransitivity; see
#'   [hodgerank-package]). With many comparisons per pair the three agree.
#' @param cores Number of cores for the draws (forked; 1 on Windows).
#' @section Sparse designs:
#' In simulations of transitive Bradley-Terry data (300 replications per
#' design, `B = 199`), the default bootstrap kept its nominal size with five
#' or more comparisons per pair, with 100 comparisons per pair and with
#' Poisson(3) meetings among well separated items. With a single comparison
#' per pair no choice of `shrink` gave a calibrated test: the shrunken nulls
#' never rejected, and the unshrunken null rejected far too often at the 10
#' percent level, because each flow can take only two values. The function
#' warns when the median number of comparisons per pair is below two. The
#' simulation script is `tools/calibration_shrink.R` in the GitHub
#' repository.
#' @return An object of class `hr_cyclic` with the estimate `kappa`, the
#'   interval `lo`, `hi`, the bootstrap p-value `p`, the null mean of `Q`, the
#'   noise energy, the root mean square cyclic log-odds `rms` and, for the
#'   bootstrap, the draws.
#' @examples
#' fit <- hodgerank(hr_edges(taste_test$winner, taste_test$loser))
#' cs <- cyclic_share(fit, B = 199)
#' cs
#' @export
cyclic_share <- function(fit, B = 999, method = c("bootstrap", "chisq"), level = 0.95, simulate = NULL,
                         shrink = c("eb", "match", "ml", "none"), cores = 1L) {
  stopifnot(inherits(fit, "hodgerank"))
  method <- match.arg(method); shrink <- match.arg(shrink); shrink_info <- NULL
  if (fit$df <= 0) stop("the design has no loops (cycle rank 0): no inconsistency can be measured")
  e <- fit$edges
  if (isTRUE(fit$counts) && stats::median(e$a + e$b) < 2)
    warning("most pairs are compared fewer than twice; the reference distribution of Q is unreliable ",
            "in such designs (see 'Sparse designs' in ?cyclic_share)", call. = FALSE)
  if (method == "chisq") {
    nul <- list(Q0 = fit$df, v0 = 2 * fit$df, noise = fit$m, p = fit$p_chisq, draws = NULL)
  } else {
    if (is.null(simulate)) { simulate <- null_simulator(fit, shrink); shrink_info <- attr(simulate, "shrink") }
    has_tri <- isTRUE(fit$decomposed) && length(fit$tri_z) > 0
    if (has_tri) { C <- curl_op(fit$triangles, e$i, e$j, fit$n); Ca <- abs(C) }
    comp <- fit$component; Bop <- grad_op(e$i, e$j, fit$n)
    one <- function(b) {
      d <- simulate()
      s <- solve_scores(Bop, d$w, d$y, comp); r <- d$y - as.vector(Bop %*% s)
      out <- c(Q = sum(d$w * r^2), E = sum(d$w * d$y^2), E0 = if (is.null(d$mu0)) NA_real_ else sum(d$w * d$mu0^2))
      if (has_tri) {
        z <- as.vector(C %*% d$y) / sqrt(as.vector(Ca %*% (1 / d$w)))
        out <- c(out, maxz = max(abs(z)), n329 = sum(abs(z) > 3.29), mz2 = mean(z^2),
                 maj = sum(majority_cycle_flags(d$y, e$i, e$j, fit$n, fit$triangles), na.rm = TRUE))
      }
      out
    }
    draws <- if (cores > 1L && .Platform$OS.type == "unix") {
      do.call(rbind, parallel::mclapply(seq_len(B), one, mc.cores = cores, mc.set.seed = TRUE))
    } else do.call(rbind, lapply(seq_len(B), one))
    Q0 <- mean(draws[, "Q"]); v0 <- stats::var(draws[, "Q"])
    noise <- if (all(is.finite(draws[, "E0"]))) mean(draws[, "E"] - draws[, "E0"]) else fit$m * Q0 / fit$df
    nul <- list(Q0 = Q0, v0 = v0, noise = noise, p = (1 + sum(draws[, "Q"] >= fit$Q)) / (B + 1),
                draws = as.data.frame(draws))
  }
  den <- max(1e-12, fit$energy - nul$noise)
  a <- nul$v0 / (2 * nul$Q0); fdf <- 2 * nul$Q0^2 / nul$v0
  x <- fit$Q / a; al <- (1 - level) / 2; up <- x + 60 * sqrt(x) + 200
  g_lo <- function(l) suppressWarnings(pchisq(x, fdf, ncp = l, lower.tail = FALSE)) - al
  g_hi <- function(l) suppressWarnings(pchisq(x, fdf, ncp = l)) - al
  lam_lo <- if (g_lo(0) >= 0) 0 else uniroot(g_lo, c(0, up), tol = 1e-8)$root
  lam_hi <- if (g_hi(0) <= 0) 0 else uniroot(g_hi, c(0, up), tol = 1e-8)$root
  excess <- fit$Q - nul$Q0
  out <- list(kappa = excess / den, lo = a * lam_lo / den, hi = a * lam_hi / den, level = level, p = nul$p,
              Q = fit$Q, df = fit$df, Q0 = nul$Q0, Q0_sd = sqrt(nul$v0), noise = nul$noise, energy = fit$energy,
              rms = sqrt(max(0, excess) / sum(e$w)), method = method, B = if (method == "bootstrap") B else NA_integer_,
              draws = nul$draws, shrink = shrink_info)
  class(out) <- "hr_cyclic"
  out
}

# default parametric null for a fit: Bradley-Terry for counts, logit model with test baselines for A/B summaries
null_simulator <- function(fit, shrink = "eb") {
  e <- fit$edges
  if (isTRUE(fit$counts)) {
    if (fit$link != "logit") stop("the default bootstrap null needs link = 'logit'; supply `simulate`")
    edges <- structure(data.frame(i = e$i, j = e$j, a = e$a, b = e$b, n = e$n), items = fit$items)
    ns <- null_strengths(edges, fit$component, shrink)
    s <- ns$s; mu0 <- s[e$i] - s[e$j]; p <- plogis(mu0); nn <- round(e$a + e$b)
    cc <- fit$cc
    f <- function() { a <- rbinom(length(nn), nn, p); b <- nn - a
      list(y = log((a + cc) / (b + cc)), w = 1 / (1 / (a + cc) + 1 / (b + cc)), mu0 = unname(mu0)) }
    attr(f, "shrink") <- ns[c("method", "factor")]
    return(f)
  }
  if (!is.null(fit$ab)) return(ab_simulator(fit))
  stop("no default null for flows from hodgerank_flows(); supply `simulate` or use method = 'chisq'")
}

ab_simulator <- function(fit) {
  raw <- fit$ab$raw; e <- fit$edges; n <- fit$n
  # conversion logit = baseline of the test (and stratum) + score of the variant
  grp <- interaction(raw$test, raw$stratum, drop = TRUE)
  long <- data.frame(g = rep(grp, 2), v = c(raw$i, raw$j), conv = c(raw$ci, raw$cj), tot = c(raw$ni, raw$nj))
  X <- cbind(stats::model.matrix(~ g - 1, long), stats::model.matrix(~ factor(v, levels = seq_len(n)) - 1, long)[, -1, drop = FALSE])
  X <- X[, colSums(abs(X)) > 0, drop = FALSE]
  gm <- suppressWarnings(glm(cbind(long$conv, long$tot - long$conv) ~ X - 1, family = binomial()))
  pr <- stats::fitted(gm); k <- nrow(raw)
  pi_ <- pr[seq_len(k)]; pj <- pr[k + seq_len(k)]
  key <- (as.numeric(raw$i) - 1) * n + raw$j; ekey <- (as.numeric(e$i) - 1) * n + e$j
  st <- raw$stratum; levs <- sort(unique(st)); wts <- fit$ab$weights
  flows_of <- function(ci, cj) {
    lor <- log((ci + 0.5) / (raw$ni - ci + 0.5)) - log((cj + 0.5) / (raw$nj - cj + 0.5))
    vv <- 1 / (ci + 0.5) + 1 / (raw$ni - ci + 0.5) + 1 / (cj + 0.5) + 1 / (raw$nj - cj + 0.5)
    pool <- function(sel) { g <- match(ekey, key[sel]); W <- rowsum(1 / vv[sel], key[sel])
      Y <- rowsum(lor[sel] / vv[sel], key[sel]); kk <- as.numeric(rownames(W)); m <- match(ekey, kk)
      list(y = Y[m, 1] / W[m, 1], v = 1 / W[m, 1]) }
    if (!isTRUE(fit$ab$standardized)) { p <- pool(rep(TRUE, k)); return(list(y = p$y, w = 1 / p$v)) }
    ps <- lapply(levs, function(l) pool(st == l))
    y <- Reduce(`+`, lapply(seq_along(levs), function(s) wts[s] * ps[[s]]$y))
    v <- Reduce(`+`, lapply(seq_along(levs), function(s) wts[s]^2 * ps[[s]]$v))
    list(y = y, w = 1 / v)
  }
  mu <- flows_of(pi_ * raw$ni, pj * raw$nj)$y
  function() { d <- flows_of(rbinom(k, raw$ni, pi_), rbinom(k, raw$nj, pj)); d$mu0 <- mu; d }
}

#' @export
print.hr_cyclic <- function(x, digits = 3, ...) {
  pct <- function(v) formatC(100 * v, format = "f", digits = digits - 1)
  cat("Cyclic share of the evidence (", if (x$method == "bootstrap") paste0("parametric bootstrap, B = ", x$B) else "chi-square reference", ")\n", sep = "")
  cat("  kappa = ", pct(x$kappa), "%  [", pct(x$lo), ", ", pct(x$hi), "] at ", 100 * x$level, "%\n", sep = "")
  cat("  Q = ", format(x$Q, digits = 5), " on ", x$df, " df; null mean ", format(x$Q0, digits = 5),
      " (sd ", format(x$Q0_sd, digits = 3), "); p = ", format.pval(x$p, digits = 3), "\n", sep = "")
  if (!is.null(x$shrink) && x$shrink$method != "none")
    cat("  Null strengths scaled by ", format(x$shrink$factor, digits = 3), " (",
        c(eb = "empirical Bayes", match = "spread matching", ml = "random-effects Bradley-Terry")[x$shrink$method], ")\n", sep = "")
  cat("  RMS cyclic log-odds ", format(x$rms, digits = 3), " (about ", format(100 * x$rms / 4, digits = 3),
      " probability points at an even match)\n", sep = "")
  invisible(x)
}

majority_cycle_flags <- function(y, i, j, n, tri) {
  if (nrow(tri) == 0) return(logical(0))
  key <- (as.numeric(i) - 1) * n + j
  get <- function(a, b) y[match((as.numeric(a) - 1) * n + b, key)]
  yij <- get(tri[, 1], tri[, 2]); yjk <- get(tri[, 2], tri[, 3]); yik <- get(tri[, 1], tri[, 3])
  (yij > 0 & yjk > 0 & yik < 0) | (yij < 0 & yjk < 0 & yik > 0)
}

#' Triangles of the design and their inconsistency
#'
#' One row per triangle of compared items (`i < j < k`): the curl
#' `y_ij + y_jk - y_ik`, its z statistic, the normal-theory p-value, the
#' Benjamini-Hochberg q-value, whether the three majorities form a cycle
#' and, with a bootstrap from [cyclic_share()], a family-wise p-value from the
#' null distribution of the largest |z|.
#'
#' @param fit A `hodgerank` object fitted with `decompose = TRUE`.
#' @param cyclic Optional `hr_cyclic` object from a bootstrap on the same fit.
#' @return A tibble of class `hr_triangles`, sorted by |z|; see
#'   [autoplot.hr_triangles()] for a plot.
#' @examples
#' fit <- hodgerank(hr_edges(taste_test$winner, taste_test$loser))
#' head(hr_triangles(fit))
#' @export
hr_triangles <- function(fit, cyclic = NULL) {
  stopifnot(inherits(fit, "hodgerank"))
  if (!isTRUE(fit$decomposed)) stop("refit with decompose = TRUE")
  tri <- fit$triangles; it <- fit$items
  as_tri <- function(d) structure(tibble::as_tibble(d), class = c("hr_triangles", "tbl_df", "tbl", "data.frame"))
  if (nrow(tri) == 0) return(as_tri(data.frame(item_i = character(0), item_j = character(0), item_k = character(0),
                                                curl = numeric(0), z = numeric(0), p = numeric(0), q_bh = numeric(0),
                                                majority_cycle = logical(0))))
  z <- fit$tri_z; p <- 2 * pnorm(-abs(z))
  out <- data.frame(item_i = it[tri[, 1]], item_j = it[tri[, 2]], item_k = it[tri[, 3]], curl = fit$tri_curl, z = z, p = p,
                    q_bh = p.adjust(p, "BH"),
                    majority_cycle = majority_cycle_flags(fit$edges$y, fit$edges$i, fit$edges$j, fit$n, tri),
                    stringsAsFactors = FALSE)
  if (!is.null(cyclic) && !is.null(cyclic$draws$maxz)) {
    mx <- cyclic$draws$maxz
    out$p_fw <- vapply(abs(z), function(v) (1 + sum(mx >= v)) / (length(mx) + 1), numeric(1))
  }
  as_tri(out[order(-abs(out$z)), , drop = FALSE])
}

#' Composition-standardized HodgeRank
#'
#' When the audience mix differs across compared pairs, the pooled flows can
#' show cycles even when every segment ranks the items consistently. This
#' function computes the flows within each stratum and averages them with
#' the same stratum weights on every pair observed in all strata, which
#' removes the composition effect on the log-odds scale; the pooled flows on
#' the same pairs are fitted for comparison.
#'
#' Takes vectors, or a data frame followed by the names of its columns (see
#' [hr_edges()]).
#'
#' @inheritParams hr_edges
#' @param stratum Segment label of each comparison (vector or column).
#' @param weights Optional named vector of stratum weights; by default the
#'   share of comparisons in each stratum.
#' @param ... Passed to [hodgerank_flows()].
#' @return A list of class `hr_standardized` with the `standardized` and
#'   `pooled` fits, the stratum weights and the number of pairs kept.
#' @examples
#' s <- hr_standardize(taste_test$winner, taste_test$loser, taste_test$segment)
#' s
#' taste_test |> hr_standardize(winner, loser, segment) |> tidy()
#' @export
hr_standardize <- function(x, ...) UseMethod("hr_standardize")

#' @rdname hr_standardize
#' @export
hr_standardize.data.frame <- function(x, winner, loser, stratum, tie = NULL, items = NULL, weights = NULL, ...) {
  hr_standardize.default(col_of(rlang::enquo(winner), x, "winner"), col_of(rlang::enquo(loser), x, "loser"),
                         col_of(rlang::enquo(stratum), x, "stratum"), tie = col_of(rlang::enquo(tie), x, "tie"),
                         items = items, weights = weights, ...)
}

#' @rdname hr_standardize
#' @export
hr_standardize.default <- function(x, loser, stratum, tie = NULL, items = NULL, weights = NULL, ...) {
  winner <- as.character(x); loser <- as.character(loser); stratum <- as.character(stratum)
  if (is.null(items)) items <- sort(unique(c(winner, loser)))
  levs <- sort(unique(stratum))
  if (is.null(weights)) { weights <- table(stratum)[levs] / length(stratum) }
  weights <- as.numeric(weights[levs]); names(weights) <- levs
  E <- lapply(levs, function(l) { k <- stratum == l
    hr_edges(winner[k], loser[k], if (is.null(tie)) NULL else tie[k], items = items) })
  n <- length(items); keyof <- function(e) (as.numeric(e$i) - 1) * n + e$j
  common <- Reduce(intersect, lapply(E, keyof))
  if (!length(common)) stop("no pair is compared in every stratum")
  common <- sort(common)
  fl <- lapply(E, function(e) { m <- match(common, keyof(e)); a <- e$a[m]; b <- e$b[m]
    list(y = log((a + 0.5) / (b + 0.5)), v = 1 / (a + 0.5) + 1 / (b + 0.5), a = a, b = b) })
  y <- Reduce(`+`, lapply(seq_along(levs), function(s) weights[s] * fl[[s]]$y))
  v <- Reduce(`+`, lapply(seq_along(levs), function(s) weights[s]^2 * fl[[s]]$v))
  ii <- as.integer((common - 1) %/% n + 1); jj <- as.integer(common - (ii - 1) * n)
  std <- hodgerank_flows(y, 1 / v, ii, jj, items, ...)
  pooled_edges <- hr_counts(items[ii], items[jj], Reduce(`+`, lapply(fl, `[[`, "a")), Reduce(`+`, lapply(fl, `[[`, "b")), items = items)
  pooled <- hodgerank(pooled_edges, ...)
  out <- list(standardized = std, pooled = pooled, weights = weights, pairs = length(common))
  class(out) <- "hr_standardized"
  out
}

#' @export
print.hr_standardized <- function(x, ...) {
  cat("Composition-standardized HodgeRank:", length(x$weights), "strata,", x$pairs, "pairs compared in every stratum\n")
  row <- function(f) c(Q = f$Q, df = f$df, raw_share = f$Q / f$energy)
  tab <- rbind(Pooled = row(x$pooled), Standardized = row(x$standardized))
  print(round(tab, 4))
  cat("Kendall tau between the two rankings:",
      format(stats::cor(x$pooled$scores, x$standardized$scores, method = "kendall"), digits = 3), "\n")
  invisible(x)
}
