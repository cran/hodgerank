test_that("consistent flows give Q = 0 and recover the scores", {
  s <- c(A = 1, B = 0.4, C = -0.2, D = -1.2)
  pr <- t(combn(4, 2))
  y <- s[pr[, 1]] - s[pr[, 2]]
  fit <- hodgerank_flows(y, rep(5, nrow(pr)), names(s)[pr[, 1]], names(s)[pr[, 2]])
  expect_equal(unname(fit$Q), 0, tolerance = 1e-10)
  expect_equal(unname(fit$scores), unname(s - mean(s)), tolerance = 1e-10)
  expect_equal(fit$df, 6 - 4 + 1)
})

test_that("a pure cycle is all curl and the decomposition adds up", {
  fit <- hodgerank_flows(c(1, 1, -1), c(1, 1, 1), c("A", "B", "A"), c("B", "C", "C"))
  expect_equal(unname(fit$scores), c(0, 0, 0), tolerance = 1e-12)
  expect_equal(fit$Q, 3)
  expect_equal(fit$Q_curl, 3, tolerance = 1e-10)
  expect_equal(fit$Q_harm, 0, tolerance = 1e-10)
  expect_equal(fit$tri_curl, 3)
})

test_that("a square loop without diagonals is harmonic", {
  fit <- hodgerank_flows(c(1, 1, 1, -1), rep(1, 4), c("A", "B", "C", "A"), c("B", "C", "D", "D"))
  expect_equal(nrow(fit$triangles), 0)
  expect_equal(fit$df_harm, 1)
  expect_gt(fit$Q_harm, 0)
})

test_that("Q splits into curl and harmonic parts on random data", {
  set.seed(1)
  e <- hr_edges(taste_test$winner, taste_test$loser)
  fit <- hodgerank(e)
  expect_equal(fit$Q, fit$Q_curl + fit$Q_harm, tolerance = 1e-8)
  expect_equal(fit$df, fit$df_curl + fit$df_harm)
  expect_equal(cycle_rank(e), fit$df)
})

test_that("orientation and duplicates are handled", {
  f1 <- hodgerank_flows(c(0.5, -0.5), c(2, 2), c("A", "B"), c("B", "A"))
  expect_equal(f1$m, 1)
  expect_equal(unname(f1$edges$y), 0.5)
  e <- hr_counts(c("B", "A"), c("A", "B"), c(3, 4), c(1, 2))
  expect_equal(nrow(e), 1)
  expect_equal(e$a, 4 + 1)
  expect_equal(e$b, 2 + 3)
})

test_that("disconnected designs centre each component", {
  fit <- hodgerank_flows(c(1, 2), c(1, 1), c("A", "C"), c("B", "D"))
  expect_equal(fit$ncomp, 2)
  expect_equal(unname(fit$scores["A"] + fit$scores["B"]), 0)
  expect_equal(fit$df, 0)
})

test_that("Bradley-Terry recovers the generating order", {
  set.seed(2)
  s <- c(1.0, 0.5, 0, -0.5, -1.0)
  pr <- t(combn(5, 2)); n <- 400
  a <- rbinom(nrow(pr), n, plogis(s[pr[, 1]] - s[pr[, 2]]))
  e <- hr_counts(LETTERS[pr[, 1]], LETTERS[pr[, 2]], a, n - a)
  bt <- bradley_terry(e)
  expect_equal(unname(order(-bt)), 1:5)
  expect_lt(max(abs(bt - (s - mean(s)))), 0.15)
})

test_that("inputs are validated", {
  expect_error(hr_edges("A", "A"))
  expect_error(hr_counts("A", "B", -1, 2))
  expect_error(hodgerank(data.frame()))
  expect_error(hodgerank_flows(1, -1, "A", "B"))
})
