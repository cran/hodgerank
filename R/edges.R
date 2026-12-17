#' Comparison graph from individual pairwise outcomes
#'
#' Aggregates individual outcomes (one row per comparison) into one row per
#' compared pair. Items are indexed so that `i < j` on every row; `a` counts
#' the wins of item `i` and `b` the wins of item `j`, with ties counted as half
#' a win for each.
#'
#' The function takes either vectors, `hr_edges(winner, loser)`, or a data
#' frame followed by the names of its columns, `hr_edges(data, winner,
#' loser)`, so that it fits in a pipe: `data |> hr_edges(winner, loser)`.
#' Column arguments are evaluated in the data frame, as in dplyr.
#'
#' @param x The chosen item of each comparison (a vector of labels), or a
#'   data frame that holds the comparisons.
#' @param loser The other item of each comparison: a vector for the default
#'   method, a column of `x` for the data frame method. For a tie, the order
#'   of the two items does not matter.
#' @param winner For the data frame method, the column with the chosen item.
#' @param tie Optional logical vector (or column), `TRUE` for a tie.
#' @param items Optional vector of all item labels, which fixes their order
#'   and allows items that were never compared.
#' @param ... Not used.
#' @return A data frame of class `hr_edges` with columns `item_i`, `item_j`,
#'   `i`, `j`, `a`, `b` and `n` (comparisons), and the item labels in
#'   `attr(, "items")`.
#' @examples
#' hr_edges(c("A", "B", "C", "A"), c("B", "C", "A", "C"))
#' # data frame and pipe
#' taste_test |> hr_edges(winner, loser)
#' @export
hr_edges <- function(x, ...) UseMethod("hr_edges")

#' @rdname hr_edges
#' @export
hr_edges.data.frame <- function(x, winner, loser, tie = NULL, items = NULL, ...) {
  hr_edges.default(col_of(rlang::enquo(winner), x, "winner"), col_of(rlang::enquo(loser), x, "loser"),
                   tie = col_of(rlang::enquo(tie), x, "tie"), items = items)
}

#' @rdname hr_edges
#' @export
hr_edges.default <- function(x, loser, tie = NULL, items = NULL, ...) {
  winner <- as.character(x); loser <- as.character(loser)
  if (length(winner) != length(loser)) stop("`winner` and `loser` must have the same length")
  if (is.null(items)) items <- sort(unique(c(winner, loser)))
  items <- as.character(items)
  u <- match(winner, items); v <- match(loser, items)
  if (anyNA(u) || anyNA(v)) stop("some items are not in `items`")
  if (any(u == v)) stop("an item cannot be compared with itself")
  s <- if (is.null(tie)) rep(1, length(u)) else ifelse(as.logical(tie), 0.5, 1)
  i <- pmin(u, v); j <- pmax(u, v)
  a <- ifelse(u == i, s, 1 - s)
  build_edges(i, j, a, 1 - a, rep(1, length(i)), items)
}

#' Comparison graph from aggregated counts
#'
#' Takes vectors, or a data frame followed by the names of its columns (see
#' [hr_edges()]).
#'
#' @param x The first item of each row (a vector of labels), or a data frame
#'   that holds the counts.
#' @param item_i For the data frame method, the column with the first item.
#' @param item_j The second item of each row (vector or column).
#' @param wins_i,wins_j Wins of the first item over the second and of the
#'   second over the first (vectors or columns; ties may enter as halves).
#' @param items Optional vector of all item labels.
#' @param ... Not used.
#' @return A data frame of class `hr_edges`, as from [hr_edges()]; rows for
#'   the same pair are summed.
#' @examples
#' hr_counts(c("A", "B", "A"), c("B", "C", "C"), c(30, 25, 10), c(20, 25, 30))
#' d <- data.frame(home = c("A", "B", "A"), away = c("B", "C", "C"),
#'                 home_wins = c(30, 25, 10), away_wins = c(20, 25, 30))
#' d |> hr_counts(home, away, home_wins, away_wins)
#' @export
hr_counts <- function(x, ...) UseMethod("hr_counts")

#' @rdname hr_counts
#' @export
hr_counts.data.frame <- function(x, item_i, item_j, wins_i, wins_j, items = NULL, ...) {
  hr_counts.default(col_of(rlang::enquo(item_i), x, "item_i"), col_of(rlang::enquo(item_j), x, "item_j"),
                    col_of(rlang::enquo(wins_i), x, "wins_i"), col_of(rlang::enquo(wins_j), x, "wins_j"), items = items)
}

#' @rdname hr_counts
#' @export
hr_counts.default <- function(x, item_j, wins_i, wins_j, items = NULL, ...) {
  item_i <- as.character(x); item_j <- as.character(item_j)
  if (is.null(items)) items <- sort(unique(c(item_i, item_j)))
  items <- as.character(items)
  u <- match(item_i, items); v <- match(item_j, items)
  if (anyNA(u) || anyNA(v)) stop("some items are not in `items`")
  if (any(u == v)) stop("an item cannot be compared with itself")
  if (any(wins_i < 0 | wins_j < 0)) stop("counts must be non-negative")
  i <- pmin(u, v); j <- pmax(u, v)
  a <- ifelse(u == i, wins_i, wins_j); b <- ifelse(u == i, wins_j, wins_i)
  build_edges(i, j, a, b, a + b, items)
}

build_edges <- function(i, j, a, b, nn, items) {
  n <- length(items)
  key <- (as.numeric(i) - 1) * n + j
  k <- unique(key)
  g <- match(key, k)
  A <- rowsum(a, g, reorder = FALSE)[, 1]; Bc <- rowsum(b, g, reorder = FALSE)[, 1]
  N <- rowsum(nn, g, reorder = FALSE)[, 1]
  ii <- as.integer((k - 1) %/% n + 1); jj <- as.integer(k - (ii - 1) * n)
  out <- data.frame(item_i = items[ii], item_j = items[jj], i = ii, j = jj,
                    a = unname(A), b = unname(Bc), n = unname(N), stringsAsFactors = FALSE)
  out <- out[out$a + out$b > 0, , drop = FALSE]
  out <- out[order(out$i, out$j), , drop = FALSE]
  rownames(out) <- NULL
  attr(out, "items") <- items
  class(out) <- c("hr_edges", "data.frame")
  out
}

#' @export
print.hr_edges <- function(x, ...) {
  items <- attr(x, "items")
  cat("Comparison graph:", length(items), "items,", nrow(x), "compared pairs,",
      format(sum(x$a + x$b), big.mark = ","), "comparisons\n")
  print(utils::head(as.data.frame(x)[, c("item_i", "item_j", "a", "b")], 10), row.names = FALSE)
  if (nrow(x) > 10) cat("...\n")
  invisible(x)
}

#' Pairwise flows from counts
#'
#' Turns the counts of an `hr_edges` object into edge flows (estimated
#' pairwise differences on a link scale) and weights (inverse variances).
#'
#' @param edges An `hr_edges` object.
#' @param link `"logit"` (log-odds, the default), `"probit"` (Thurstone) or
#'   `"linear"` (win share).
#' @param cc Continuity correction added to each count.
#' @return A list with `y` (flow from `i` to `j`) and `w` (weight).
#' @examples
#' e <- hr_edges(taste_test$winner, taste_test$loser)
#' f <- hr_flows(e)
#' head(cbind(f$y, f$w))
#' # probit (Thurstone) flows fitted directly
#' fp <- hr_flows(e, link = "probit")
#' fit <- hodgerank_flows(fp$y, fp$w, e$i, e$j, attr(e, "items"))
#' coef(fit)
#' @export
hr_flows <- function(edges, link = c("logit", "probit", "linear"), cc = 0.5) {
  link <- match.arg(link)
  a <- edges$a; b <- edges$b
  if (link == "logit") return(list(y = log((a + cc) / (b + cc)), w = 1 / (1 / (a + cc) + 1 / (b + cc))))
  nn <- a + b; p <- (a + cc) / (nn + 2 * cc)
  if (link == "probit") { y <- qnorm(p); return(list(y = y, w = nn * dnorm(y)^2 / (p * (1 - p)))) }
  list(y = 2 * p - 1, w = nn / (4 * p * (1 - p)))
}

#' Flows from A/B test summaries
#'
#' Each row is one A/B test (or one segment of a test) between two variants,
#' with conversions and visitors per arm. The flow of a test is the log odds
#' ratio of conversion of variant `a` against variant `b`, weighted by its
#' inverse variance; tests of the same pair are pooled by inverse variance.
#' With `stratum`, the log odds ratios are first computed within each stratum
#' and then averaged with the same stratum weights on every pair (the
#' composition-standardized flows), using only pairs observed in every stratum.
#'
#' Takes vectors, or a data frame followed by the names of its columns (see
#' [hr_edges()]).
#'
#' @param x Variant label of arm `a` (a vector), or a data frame that holds
#'   the test summaries.
#' @param variant_a For the data frame method, the column with the variant of
#'   arm `a`.
#' @param variant_b Variant label of arm `b` (vector or column).
#' @param conv_a,n_a,conv_b,n_b Conversions and visitors of each arm (vectors
#'   or columns).
#' @param stratum Optional segment label of each row (vector or column).
#' @param weights Optional named vector of stratum weights; by default the
#'   share of visitors in each stratum.
#' @param test Optional test identifier (vector or column), kept for the
#'   bootstrap null (one baseline conversion rate per test).
#' @param items Optional vector of all variant labels.
#' @param ... Not used.
#' @return A data frame of class `hr_flows` with `item_i`, `item_j`, `i`, `j`,
#'   `y`, `w`, and the data needed for a parametric bootstrap.
#' @examples
#' f <- hr_ab(ab_tests$variant_a, ab_tests$variant_b, ab_tests$conv_a, ab_tests$n_a,
#'            ab_tests$conv_b, ab_tests$n_b, test = ab_tests$test)
#' hodgerank(f)
#' # the same from the data frame, standardized by device
#' ab_tests |>
#'   hr_ab(variant_a, variant_b, conv_a, n_a, conv_b, n_b, stratum = device, test = test) |>
#'   hodgerank()
#' @export
hr_ab <- function(x, ...) UseMethod("hr_ab")

#' @rdname hr_ab
#' @export
hr_ab.data.frame <- function(x, variant_a, variant_b, conv_a, n_a, conv_b, n_b, stratum = NULL, weights = NULL,
                             test = NULL, items = NULL, ...) {
  hr_ab.default(col_of(rlang::enquo(variant_a), x, "variant_a"), col_of(rlang::enquo(variant_b), x, "variant_b"),
                col_of(rlang::enquo(conv_a), x, "conv_a"), col_of(rlang::enquo(n_a), x, "n_a"),
                col_of(rlang::enquo(conv_b), x, "conv_b"), col_of(rlang::enquo(n_b), x, "n_b"),
                stratum = col_of(rlang::enquo(stratum), x, "stratum"), weights = weights,
                test = col_of(rlang::enquo(test), x, "test"), items = items)
}

#' @rdname hr_ab
#' @export
hr_ab.default <- function(x, variant_b, conv_a, n_a, conv_b, n_b, stratum = NULL, weights = NULL,
                          test = NULL, items = NULL, ...) {
  variant_a <- as.character(x); variant_b <- as.character(variant_b)
  if (is.null(items)) items <- sort(unique(c(variant_a, variant_b)))
  items <- as.character(items)
  u <- match(variant_a, items); v <- match(variant_b, items)
  if (anyNA(u) || anyNA(v)) stop("some variants are not in `items`")
  if (any(u == v)) stop("a variant cannot be tested against itself")
  if (any(conv_a > n_a | conv_b > n_b)) stop("conversions cannot exceed visitors")
  if (is.null(test)) test <- seq_along(u)
  i <- pmin(u, v); j <- pmax(u, v); flip <- u != i
  ci <- ifelse(flip, conv_b, conv_a); ni <- ifelse(flip, n_b, n_a)
  cj <- ifelse(flip, conv_a, conv_b); nj <- ifelse(flip, n_a, n_b)
  lor <- log((ci + 0.5) / (ni - ci + 0.5)) - log((cj + 0.5) / (nj - cj + 0.5))
  vv <- 1 / (ci + 0.5) + 1 / (ni - ci + 0.5) + 1 / (cj + 0.5) + 1 / (nj - cj + 0.5)
  n <- length(items); key <- (as.numeric(i) - 1) * n + j
  pool <- function(k, y, v) {
    g <- match(k, unique(k)); W <- rowsum(1 / v, g, reorder = FALSE)[, 1]
    list(key = unique(k), y = rowsum(y / v, g, reorder = FALSE)[, 1] / W, v = 1 / W)
  }
  raw <- data.frame(test = test, i = i, j = j, ci = ci, ni = ni, cj = cj, nj = nj,
                    stratum = if (is.null(stratum)) "all" else as.character(stratum), stringsAsFactors = FALSE)
  if (is.null(stratum)) {
    p <- pool(key, lor, vv); y <- unname(p$y); v <- unname(p$v); k <- p$key
  } else {
    st <- as.character(stratum); levs <- sort(unique(st))
    if (is.null(weights)) { weights <- tapply(ni + nj, st, sum); weights <- weights / sum(weights) }
    weights <- weights[levs]
    if (anyNA(weights)) stop("`weights` must name every stratum")
    ps <- lapply(levs, function(l) pool(key[st == l], lor[st == l], vv[st == l]))
    k <- Reduce(intersect, lapply(ps, `[[`, "key"))
    if (!length(k)) stop("no pair is observed in every stratum")
    y <- Reduce(`+`, lapply(seq_along(levs), function(s) weights[s] * ps[[s]]$y[match(k, ps[[s]]$key)]))
    v <- Reduce(`+`, lapply(seq_along(levs), function(s) weights[s]^2 * ps[[s]]$v[match(k, ps[[s]]$key)]))
    raw <- raw[key %in% k, , drop = FALSE]
  }
  ii <- as.integer((k - 1) %/% n + 1); jj <- as.integer(k - (ii - 1) * n)
  o <- order(ii, jj)
  out <- data.frame(item_i = items[ii[o]], item_j = items[jj[o]], i = ii[o], j = jj[o], y = unname(y[o]), w = unname(1 / v[o]),
                    stringsAsFactors = FALSE)
  attr(out, "items") <- items
  attr(out, "ab") <- list(raw = raw, weights = if (is.null(stratum)) NULL else weights, standardized = !is.null(stratum))
  class(out) <- c("hr_flows", "data.frame")
  out
}

# evaluate a column argument of a data frame method (data masking, as in dplyr)
col_of <- function(q, data, arg) {
  if (rlang::quo_is_missing(q)) stop("argument `", arg, "` is missing, with no default", call. = FALSE)
  if (rlang::quo_is_null(q)) return(NULL)
  rlang::eval_tidy(q, data)
}
