# ---- graph operators (internal) ------------------------------------------------------------------

grad_op <- function(i, j, n) {
  m <- length(i)
  Matrix::sparseMatrix(i = c(seq_len(m), seq_len(m)), j = c(i, j), x = c(rep(1, m), rep(-1, m)), dims = c(m, n))
}

components_of <- function(i, j, n) {
  parent <- seq_len(n)
  find <- function(x) { while (parent[x] != x) x <- parent[x]; x }
  for (e in seq_along(i)) {
    a <- find(i[e]); b <- find(j[e])
    if (a != b) parent[max(a, b)] <- min(a, b)
  }
  root <- vapply(seq_len(n), find, integer(1))
  match(root, unique(root))
}

# all 3-cliques of the graph, as rows (i < j < k)
triangles_of <- function(i, j, n) {
  nb <- split(c(j, i), factor(c(i, j), levels = seq_len(n)))
  out <- vector("list", n)
  for (u in seq_len(n)) {
    nu <- sort(nb[[u]][nb[[u]] > u])
    if (length(nu) < 2) next
    res <- lapply(nu, function(v) { cm <- intersect(nu[nu > v], nb[[v]]); if (length(cm)) cbind(u, v, cm) })
    out[[u]] <- do.call(rbind, res)
  }
  tri <- do.call(rbind, out)
  if (is.null(tri)) tri <- matrix(integer(0), ncol = 3)
  storage.mode(tri) <- "integer"
  colnames(tri) <- c("i", "j", "k")
  tri
}

# curl operator: (C y)_t = y_ij + y_jk - y_ik for triangle t = (i < j < k)
curl_op <- function(tri, i, j, n) {
  t <- nrow(tri)
  if (t == 0) return(Matrix::sparseMatrix(i = integer(0), j = integer(0), x = numeric(0), dims = c(0, length(i))))
  key <- (as.numeric(i) - 1) * n + j
  idx <- function(a, b) match((as.numeric(a) - 1) * n + b, key)
  Matrix::sparseMatrix(i = rep(seq_len(t), 3), j = c(idx(tri[, 1], tri[, 2]), idx(tri[, 2], tri[, 3]), idx(tri[, 1], tri[, 3])),
                       x = c(rep(1, 2 * t), rep(-1, t)), dims = c(t, length(i)))
}

# weighted least squares scores, centred within each connected component
solve_scores <- function(B, w, y, comp) {
  n <- ncol(B)
  L <- Matrix::forceSymmetric(Matrix::crossprod(B, Matrix::Diagonal(x = w) %*% B))
  rhs <- as.vector(Matrix::crossprod(B, w * y))
  free <- which(duplicated(comp))
  s <- numeric(n)
  if (length(free)) s[free] <- as.vector(Matrix::solve(L[free, free], rhs[free]))
  s - stats::ave(s, comp)
}

# ---- fitting ---------------------------------------------------------------------------------------

#' HodgeRank fit
#'
#' Fits one score per item by weighted least squares on the comparison graph
#' and splits the weighted residual sum of squares `Q` into a curl part (on the
#' triangles of the design) and a harmonic part (on longer loops).
#'
#' Under a single ranking and independent comparisons, `Q` is approximately
#' chi-square with `m - n + c` degrees of freedom (`m` compared pairs, `n`
#' items, `c` connected components), and the two parts are independent
#' chi-square variables. With few comparisons per pair or dependent
#' comparisons the chi-square reference is unreliable; use [cyclic_share()]
#' with a bootstrap reference instead.
#'
#' @param x An `hr_edges` object (from [hr_edges()] or [hr_counts()]) or an
#'   `hr_flows` object (from [hr_ab()]).
#' @param link Link for counts: `"logit"`, `"probit"` or `"linear"`.
#' @param cc Continuity correction for counts.
#' @param decompose Split the residual into curl and harmonic parts.
#' @param se Compute standard errors of the scores (dense; by default only
#'   for at most 2,000 items).
#' @param max_cells Largest number of triangle-by-pair cells for the dense
#'   decomposition; above it the decomposition is skipped with a message.
#' @param ... Not used.
#' @return An object of class `hodgerank`.
#' @examples
#' fit <- hodgerank(hr_edges(taste_test$winner, taste_test$loser))
#' fit
#' summary(fit)
#' @export
hodgerank <- function(x, ...) UseMethod("hodgerank")

#' @rdname hodgerank
#' @export
hodgerank.hr_edges <- function(x, link = c("logit", "probit", "linear"), cc = 0.5, decompose = TRUE, se = NULL,
                               max_cells = 5e7, ...) {
  link <- match.arg(link)
  fl <- hr_flows(x, link = link, cc = cc)
  fit <- hodgerank_flows(fl$y, fl$w, x$i, x$j, attr(x, "items"), decompose = decompose, se = se, max_cells = max_cells)
  fit$edges$a <- x$a; fit$edges$b <- x$b; fit$edges$n <- x$n
  fit$counts <- TRUE; fit$link <- link; fit$cc <- cc
  fit
}

#' @rdname hodgerank
#' @export
hodgerank.hr_flows <- function(x, decompose = TRUE, se = NULL, max_cells = 5e7, ...) {
  fit <- hodgerank_flows(x$y, x$w, x$i, x$j, attr(x, "items"), decompose = decompose, se = se, max_cells = max_cells)
  fit$ab <- attr(x, "ab")
  fit
}

#' @rdname hodgerank
#' @export
hodgerank.default <- function(x, ...) {
  stop("`x` must be an `hr_edges` object (hr_edges(), hr_counts()) or an `hr_flows` object (hr_ab()); ",
       "for other estimates use hodgerank_flows()", call. = FALSE)
}

#' HodgeRank from arbitrary pairwise estimates
#'
#' For pairwise differences estimated elsewhere (for example, treatment
#' effects from separate experiments) with their variances.
#'
#' @param y Estimated difference of item `i` over item `j` on each row.
#' @param w Weight of each row (inverse variance).
#' @param i,j Items of each row, as labels (matched to `items`) or integer
#'   positions in `items`.
#' @param items Vector of all item labels. If missing, the sorted labels in
#'   `i` and `j`.
#' @inheritParams hodgerank
#' @return An object of class `hodgerank`.
#' @examples
#' fit <- hodgerank_flows(y = c(0.5, 0.3, -0.6), w = c(10, 10, 10),
#'                        i = c("A", "B", "A"), j = c("B", "C", "C"))
#' fit$Q
#' @export
hodgerank_flows <- function(y, w, i, j, items = NULL, decompose = TRUE, se = NULL, max_cells = 5e7) {
  if (is.null(items)) items <- sort(unique(c(as.character(i), as.character(j))))
  items <- as.character(items); n <- length(items)
  if (is.character(i) || is.factor(i)) i <- match(as.character(i), items)
  if (is.character(j) || is.factor(j)) j <- match(as.character(j), items)
  if (anyNA(i) || anyNA(j)) stop("some items are not in `items`")
  if (any(i == j)) stop("an item cannot be compared with itself")
  if (length(y) != length(i) || length(w) != length(i)) stop("`y`, `w`, `i` and `j` must have the same length")
  if (any(!is.finite(y)) || any(!is.finite(w)) || any(w <= 0)) stop("flows must be finite and weights positive")
  flip <- i > j
  y <- ifelse(flip, -y, y); ii <- ifelse(flip, j, i); jj <- ifelse(flip, i, j)
  key <- (as.numeric(ii) - 1) * n + jj
  if (anyDuplicated(key)) {               # pool repeated pairs by inverse variance
    g <- match(key, unique(key)); W <- rowsum(w, g, reorder = FALSE)[, 1]
    y <- rowsum(w * y, g, reorder = FALSE)[, 1] / W; w <- W
    k <- unique(key); ii <- as.integer((k - 1) %/% n + 1); jj <- as.integer(k - (ii - 1) * n)
  }
  o <- order(ii, jj); y <- unname(y[o]); w <- unname(w[o]); i <- as.integer(ii[o]); j <- as.integer(jj[o])
  m <- length(y)
  B <- grad_op(i, j, n)
  comp <- components_of(i, j, n); ncomp <- max(comp)
  s <- solve_scores(B, w, y, comp)
  fitted <- as.vector(B %*% s); r <- y - fitted
  Q <- sum(w * r^2); df <- m - (n - ncomp)
  if (is.null(se)) se <- n <= 2000
  V <- NULL; sev <- rep(NA_real_, n)
  if (se) {
    L <- as.matrix(Matrix::crossprod(B, Matrix::Diagonal(x = w) %*% B))
    J <- matrix(0, n, n); for (cc in seq_len(ncomp)) { v <- which(comp == cc); J[v, v] <- 1 / length(v) }
    V <- solve(L + J) - J
    sev <- sqrt(pmax(diag(V), 0))
    dimnames(V) <- list(items, items)
  }
  fit <- list(scores = stats::setNames(s, items), se = stats::setNames(sev, items), vcov = V, items = items,
              edges = data.frame(item_i = items[i], item_j = items[j], i = i, j = j, y = y, w = w, fitted = fitted,
                                 resid = r, stringsAsFactors = FALSE),
              n = n, m = m, ncomp = ncomp, component = comp, Q = Q, df = df,
              p_chisq = if (df > 0) pchisq(Q, df, lower.tail = FALSE) else NA_real_,
              energy = sum(w * y^2), counts = FALSE, decomposed = FALSE)
  if (decompose) {
    tri <- triangles_of(i, j, n)
    fit$triangles <- tri
    if (nrow(tri) == 0) {
      fit$Q_curl <- 0; fit$df_curl <- 0L; fit$tri_curl <- numeric(0); fit$tri_z <- numeric(0); fit$decomposed <- TRUE
      fit$edges$resid_curl <- 0; fit$edges$resid_harm <- r
    } else if (as.numeric(nrow(tri)) * m <= max_cells) {
      C <- curl_op(tri, i, j, n)
      M <- as.matrix(C %*% Matrix::Diagonal(x = 1 / sqrt(w)))
      ev <- eigen(crossprod(M), symmetric = TRUE)
      keep <- ev$values > 1e-8 * max(ev$values, 1)
      U <- ev$vectors[, keep, drop = FALSE]
      zc <- U %*% crossprod(U, sqrt(w) * r)
      fit$Q_curl <- sum(zc^2); fit$df_curl <- sum(keep)
      fit$edges$resid_curl <- as.vector(zc) / sqrt(w); fit$edges$resid_harm <- r - fit$edges$resid_curl
      fit$tri_curl <- as.vector(C %*% y)
      fit$tri_z <- fit$tri_curl / sqrt(as.vector(abs(C) %*% (1 / w)))
      fit$decomposed <- TRUE
    } else {
      message("decomposition skipped: ", nrow(tri), " triangles x ", m, " pairs exceeds `max_cells`")
    }
    if (fit$decomposed) {
      fit$df_harm <- df - fit$df_curl
      fit$Q_harm <- if (fit$df_harm > 0) max(0, Q - fit$Q_curl) else 0
      fit$p_curl <- if (fit$df_curl > 0) pchisq(fit$Q_curl, fit$df_curl, lower.tail = FALSE) else NA_real_
      fit$p_harm <- if (fit$df_harm > 0) pchisq(fit$Q_harm, fit$df_harm, lower.tail = FALSE) else NA_real_
    }
  }
  class(fit) <- "hodgerank"
  fit
}

#' Cycle rank of a comparison design
#'
#' The number of independent loops `m - n + c` of the comparison graph: the
#' degrees of freedom of the consistency statistic. A forest (for example, a
#' champion-challenger chain) has cycle rank zero and cannot reveal any
#' inconsistency.
#'
#' @param x An `hr_edges`, `hr_flows` or `hodgerank` object.
#' @return An integer.
#' @examples
#' cycle_rank(hr_edges(c("A", "B", "C"), c("B", "C", "A")))
#' @export
cycle_rank <- function(x) {
  if (inherits(x, "hodgerank")) return(as.integer(x$df))
  n <- length(attr(x, "items"))
  as.integer(nrow(x) - n + max(components_of(x$i, x$j, n)))
}

#' Bradley-Terry scores
#'
#' Maximum likelihood scores (log-worths) of the Bradley-Terry model by the
#' MM algorithm (Hunter 2004), centred within each connected component. Ties
#' counted as halves are allowed.
#'
#' @param edges An `hr_edges` object.
#' @param iters Maximum number of iterations.
#' @param tol Convergence tolerance on the log-worths.
#' @param prior Pseudo-wins added to every item, which keeps items without a
#'   win finite.
#' @return A named numeric vector of scores.
#' @examples
#' bradley_terry(hr_edges(taste_test$winner, taste_test$loser))
#' @export
bradley_terry <- function(edges, iters = 10000, tol = 1e-9, prior = 1e-3) {
  items <- attr(edges, "items"); n <- length(items)
  i <- edges$i; j <- edges$j; nn <- edges$a + edges$b
  wins <- rowsum(c(edges$a, edges$b), c(i, j))
  W <- numeric(n); W[as.integer(rownames(wins))] <- wins[, 1]; W <- W + prior
  comp <- components_of(i, j, n)
  lw <- numeric(n)
  for (it in seq_len(iters)) {
    p <- exp(lw); q <- nn / (p[i] + p[j])
    den <- rowsum(c(q, q), c(i, j)); D <- numeric(n); D[as.integer(rownames(den))] <- den[, 1]
    new <- ifelse(D > 0, log(W) - log(pmax(D, 1e-300)), 0)
    new <- new - stats::ave(new, comp)
    if (max(abs(new - lw)) < tol) { lw <- new; break }
    lw <- new
  }
  stats::setNames(lw, items)
}
