# Strengths for the Bradley-Terry bootstrap null (internal).
#
# Fitted strengths contain estimation noise, so their spread exceeds the spread of the true
# strengths. With few comparisons per pair a null simulated from them makes the outcomes too
# predictable. Two corrections:
#   "eb": rescale the fitted strengths by the square root of the empirical-Bayes factor
#         (estimated true variance over observed variance), the noise variance taken from the
#         Bradley-Terry information; falls back to "ml" when the factor cannot be estimated
#         (an item wins or loses every comparison, or the estimated true variance is not positive);
#   "ml": random-effects Bradley-Terry, strengths normal with variance tau^2 estimated by maximum
#         marginal likelihood (Laplace approximation); the posterior modes are rescaled to that spread.

bt_loglik <- function(s, i, j, a, b) {
  d <- s[i] - s[j]
  sum(a * stats::plogis(d, log.p = TRUE) + b * stats::plogis(-d, log.p = TRUE))
}

bt_information <- function(s, i, j, nn, n) {
  p <- plogis(s[i] - s[j]); v <- nn * p * (1 - p)
  B <- grad_op(i, j, n)
  as.matrix(Matrix::crossprod(B, Matrix::Diagonal(x = v) %*% B))
}

# posterior mode of the strengths under s ~ N(0, tau2 I), by Newton steps
bt_map <- function(i, j, a, b, n, tau2, s0 = numeric(n), iters = 100, tol = 1e-10) {
  s <- s0; nn <- a + b
  for (it in seq_len(iters)) {
    p <- plogis(s[i] - s[j])
    g <- numeric(n); r <- a - nn * p
    g <- g + tabulate_sum(i, r, n) - tabulate_sum(j, r, n) - s / tau2
    H <- bt_information(s, i, j, nn, n) + diag(1 / tau2, n)
    step <- solve(H, g)
    s <- s + step
    if (max(abs(step)) < tol) break
  }
  s
}

tabulate_sum <- function(idx, x, n) { out <- numeric(n); r <- rowsum(x, idx); out[as.integer(rownames(r))] <- r[, 1]; out }

bt_random_effects <- function(i, j, a, b, n) {
  nn <- a + b; st <- new.env(); st$s <- numeric(n)   # warm start carried between evaluations
  lm <- function(lt) {
    tau2 <- exp(lt); s <- bt_map(i, j, a, b, n, tau2, st$s); st$s <- s
    H <- bt_information(s, i, j, nn, n) + diag(1 / tau2, n)
    bt_loglik(s, i, j, a, b) - sum(s^2) / (2 * tau2) - n / 2 * log(tau2) -
      0.5 * as.numeric(determinant(H, logarithm = TRUE)$modulus)
  }
  o <- stats::optimize(lm, c(log(1e-4), log(25)), maximum = TRUE)
  tau2 <- exp(o$maximum)
  list(s = bt_map(i, j, a, b, n, tau2, st$s), tau2 = tau2)
}

# "match": the factor c at which strengths re-estimated from outcomes simulated at c * s have the
# same spread as the fitted strengths s (the same estimator on both sides, so the nonlinear
# inflation of sparse Bradley-Terry estimates is matched rather than approximated)
spread_match <- function(edges, s, reps = 40, grid = seq(0.3, 1.2, by = 0.1)) {
  i <- edges$i; j <- edges$j; nn <- round(edges$a + edges$b); m <- length(i)
  target <- sqrt(mean(s^2))
  if (target == 0) return(1)
  e2 <- edges
  g <- vapply(grid, function(cf) {
    p <- plogis(cf * (s[i] - s[j]))
    mean(replicate(reps, { a <- rbinom(m, nn, p); e2$a <- a; e2$b <- nn - a
      sqrt(mean(bradley_terry(e2, iters = 2000, tol = 1e-7)^2)) }))
  }, numeric(1))
  fitm <- stats::lm(g ~ grid + I(grid^2))
  f <- function(cf) stats::predict(fitm, data.frame(grid = cf)) - target
  if (f(min(grid)) >= 0) return(min(grid))
  if (f(max(grid)) <= 0) return(1)
  min(1, stats::uniroot(f, range(grid))$root)
}

null_strengths <- function(edges, comp, shrink = c("eb", "match", "ml", "none")) {
  shrink <- match.arg(shrink)
  n <- length(attr(edges, "items")); i <- edges$i; j <- edges$j; a <- edges$a; b <- edges$b; nn <- a + b
  s <- bradley_terry(edges)
  centre <- function(x) x - stats::ave(x, comp)
  if (shrink == "none") return(list(s = s, method = "none", factor = 1))
  if (shrink == "match") { cf <- spread_match(edges, s); return(list(s = s * cf, method = "match", factor = cf)) }
  if (shrink == "eb") {
    ok <- n <= 2000 && max(abs(s)) < 12
    if (ok) {
      J <- matrix(0, n, n); for (cc in unique(comp)) { v <- which(comp == cc); J[v, v] <- 1 / length(v) }
      V <- tryCatch(solve(bt_information(s, i, j, nn, n) + J) - J, error = function(e) NULL)
      if (!is.null(V)) {
        vo <- mean(s^2) * n / max(1, n - length(unique(comp)))     # observed variance (centred)
        k <- (vo - mean(diag(V))) / vo
        if (is.finite(k) && k > 0) return(list(s = stats::setNames(s * sqrt(min(1, k)), names(s)), method = "eb", factor = sqrt(min(1, k))))
      }
    }
    if (n > 2000) {
      message("shrinkage skipped: more than 2,000 items")
      return(list(s = s, method = "none", factor = 1))
    }
  }
  re <- bt_random_effects(i, j, a, b, n)
  sm <- centre(re$s); sdm <- sqrt(mean(sm^2))
  f <- if (sdm > 0) sqrt(re$tau2) / sdm else 0
  so <- sqrt(mean(s^2))
  list(s = stats::setNames(sm * f, names(s)), method = "ml", factor = if (so > 0) sqrt(re$tau2) / so else NA_real_,
       tau2 = re$tau2)
}
