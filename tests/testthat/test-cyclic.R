test_that("the bootstrap null is calibrated under a single ranking", {
  set.seed(3)
  s <- seq(1, -1, length.out = 6); pr <- t(combn(6, 2)); n <- 200
  pv <- replicate(40, {
    a <- rbinom(nrow(pr), n, plogis(s[pr[, 1]] - s[pr[, 2]]))
    fit <- hodgerank(hr_counts(LETTERS[pr[, 1]], LETTERS[pr[, 2]], a, n - a), decompose = FALSE)
    cyclic_share(fit, B = 99)$p
  })
  expect_lt(mean(pv < 0.05), 0.2)
})

test_that("a planted cycle is detected and kappa is positive", {
  set.seed(4)
  s <- c(0.5, 0, -0.5, 0.2, -0.3); pr <- t(combn(5, 2)); n <- 2000
  mu <- s[pr[, 1]] - s[pr[, 2]]
  mu[1] <- mu[1] + 0.4; mu[5] <- mu[5] + 0.4; mu[2] <- mu[2] - 0.4      # cycle on A, B, C
  a <- rbinom(nrow(pr), n, plogis(mu))
  fit <- hodgerank(hr_counts(LETTERS[pr[, 1]], LETTERS[pr[, 2]], a, n - a))
  cs <- cyclic_share(fit, B = 199)
  expect_lt(cs$p, 0.05)
  expect_gt(cs$kappa, 0)
  expect_true(cs$lo <= cs$kappa && cs$kappa <= cs$hi)
  tri <- hr_triangles(fit, cs)
  expect_true(all(c("z", "q_bh", "p_fw", "majority_cycle") %in% names(tri)))
  expect_equal(sort(unlist(tri[1, c("item_i", "item_j", "item_k")])), c("A", "B", "C"), ignore_attr = TRUE)
})

test_that("the chi-square method and a custom simulator work", {
  fit <- hodgerank(hr_edges(taste_test$winner, taste_test$loser))
  cs <- cyclic_share(fit, method = "chisq")
  expect_s3_class(cs, "hr_cyclic")
  expect_equal(cs$Q0, fit$df)
  e <- fit$edges
  sim <- function() list(y = e$fitted + rnorm(nrow(e)) / sqrt(e$w), w = e$w, mu0 = e$fitted)
  cs2 <- cyclic_share(fit, B = 49, simulate = sim)
  expect_equal(cs2$B, 49)
  expect_output(print(cs2), "kappa")
})

test_that("A/B summaries give flows, a bootstrap null and standardized flows", {
  f <- hr_ab(ab_tests$variant_a, ab_tests$variant_b, ab_tests$conv_a, ab_tests$n_a, ab_tests$conv_b, ab_tests$n_b,
             test = ab_tests$test)
  fit <- hodgerank(f)
  expect_equal(fit$m, 20)
  expect_equal(fit$df, 20 - 10 + 1)
  set.seed(5)
  cs <- cyclic_share(fit, B = 99)
  expect_true(is.finite(cs$kappa))
  fs <- hr_ab(ab_tests$variant_a, ab_tests$variant_b, ab_tests$conv_a, ab_tests$n_a, ab_tests$conv_b, ab_tests$n_b,
              stratum = ab_tests$device, test = ab_tests$test)
  fit_s <- hodgerank(fs)
  expect_lt(fit_s$Q, fit$Q)
  cs_s <- cyclic_share(fit_s, B = 49)
  expect_true(is.finite(cs_s$p))
})

test_that("standardization by segment removes composition cycles in the example", {
  s <- hr_standardize(taste_test$winner, taste_test$loser, taste_test$segment)
  expect_s3_class(s, "hr_standardized")
  expect_lt(s$standardized$Q, s$pooled$Q)
  expect_output(print(s), "Standardized")
})

test_that("the traffic budget has its optimum near 2(n - 1)", {
  b <- hr_budget(n = 12, N = 40000, gamma2 = 0.004)
  expect_true(attr(b, "best") >= 15 && attr(b, "best") <= 40)
  expect_equal(attr(b, "normal_optimum"), 22)
  expect_true(all(diff(b$ncp) > 0))
})

test_that("methods return the expected shapes", {
  fit <- hodgerank(hr_edges(taste_test$winner, taste_test$loser))
  expect_equal(nrow(tidy(fit)), 8)
  expect_equal(nrow(glance(fit)), 1)
  expect_length(coef(fit), 8)
  expect_equal(dim(vcov(fit)), c(8, 8))
  expect_output(print(fit), "HodgeRank fit")
  expect_output(print(summary(fit)), "Decomposition")
  pdf(NULL); on.exit(dev.off())
  expect_silent(plot(fit))
})
