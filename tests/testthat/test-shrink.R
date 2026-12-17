test_that("shrinkage is close to one with many comparisons per pair", {
  set.seed(6)
  s <- c(0.8, 0.3, 0, -0.4, -0.7); pr <- t(combn(5, 2)); n <- 300
  a <- rbinom(nrow(pr), n, plogis(s[pr[, 1]] - s[pr[, 2]]))
  fit <- hodgerank(hr_counts(LETTERS[pr[, 1]], LETTERS[pr[, 2]], a, n - a), decompose = FALSE)
  cs <- cyclic_share(fit, B = 29, shrink = "eb")
  expect_equal(cs$shrink$method, "eb")
  expect_gt(cs$shrink$factor, 0.9)
  expect_lte(cs$shrink$factor, 1)
})

test_that("sparse designs shrink the null strengths, and ml and none run", {
  set.seed(7)
  s <- rnorm(14); pr <- t(combn(14, 2))
  w <- runif(nrow(pr)) < plogis(s[pr[, 1]] - s[pr[, 2]])
  it <- sprintf("T%02d", 1:14)
  fit <- hodgerank(hr_edges(it[ifelse(w, pr[, 1], pr[, 2])], it[ifelse(w, pr[, 2], pr[, 1])], items = it), decompose = FALSE)
  expect_warning(eb <- cyclic_share(fit, B = 29, shrink = "eb"), "fewer than twice")
  ml <- suppressWarnings(cyclic_share(fit, B = 29, shrink = "ml"))
  no <- suppressWarnings(cyclic_share(fit, B = 29, shrink = "none"))
  expect_lt(eb$shrink$factor, 1)
  expect_equal(ml$shrink$method, "ml")
  expect_true(is.finite(ml$shrink$factor))
  expect_equal(no$shrink$factor, 1)
})

test_that("an item that wins every comparison falls back to the random-effects null", {
  e <- hr_counts(c("A", "A", "B", "B", "C"), c("B", "C", "C", "D", "D"), c(5, 5, 3, 2, 4), c(0, 0, 2, 3, 1))
  fit <- hodgerank(e, decompose = FALSE)
  cs <- suppressMessages(cyclic_share(fit, B = 19, shrink = "eb"))
  expect_equal(cs$shrink$method, "ml")
})

test_that("spread matching returns a factor in (0, 1]", {
  set.seed(8)
  s <- rnorm(10); pr <- t(combn(10, 2)); g <- rep(2L, nrow(pr))
  a <- rbinom(nrow(pr), g, plogis(s[pr[, 1]] - s[pr[, 2]]))
  fit <- hodgerank(hr_counts(sprintf("I%02d", pr[, 1]), sprintf("I%02d", pr[, 2]), a, g - a), decompose = FALSE)
  cs <- cyclic_share(fit, B = 19, shrink = "match")
  expect_equal(cs$shrink$method, "match")
  expect_gt(cs$shrink$factor, 0)
  expect_lte(cs$shrink$factor, 1)
})
