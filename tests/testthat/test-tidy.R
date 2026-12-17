test_that("data frame methods give the same graph as the vector methods", {
  e1 <- hr_edges(taste_test$winner, taste_test$loser)
  e2 <- taste_test |> hr_edges(winner, loser)
  expect_equal(e1, e2)
  d <- data.frame(h = c("A", "B", "A"), g = c("B", "C", "C"), wh = c(30, 25, 10), wg = c(20, 25, 30))
  expect_equal(hr_counts(d$h, d$g, d$wh, d$wg), d |> hr_counts(h, g, wh, wg))
  f1 <- hr_ab(ab_tests$variant_a, ab_tests$variant_b, ab_tests$conv_a, ab_tests$n_a, ab_tests$conv_b, ab_tests$n_b,
              stratum = ab_tests$device, test = ab_tests$test)
  f2 <- ab_tests |> hr_ab(variant_a, variant_b, conv_a, n_a, conv_b, n_b, stratum = device, test = test)
  expect_equal(f1, f2)
  s1 <- hr_standardize(taste_test$winner, taste_test$loser, taste_test$segment)
  s2 <- taste_test |> hr_standardize(winner, loser, segment)
  expect_equal(s1$standardized$scores, s2$standardized$scores)
  expect_error(taste_test |> hr_edges(winner), "loser")
})

test_that("tidiers return tibbles with the expected columns", {
  fit <- taste_test |> hr_edges(winner, loser) |> hodgerank()
  td <- tidy(fit, conf.int = TRUE)
  expect_s3_class(td, "tbl_df")
  expect_named(td, c("item", "score", "std.error", "rank", "conf.low", "conf.high"))
  expect_equal(nrow(td), fit$n)
  gl <- glance(fit)
  expect_s3_class(gl, "tbl_df"); expect_equal(nrow(gl), 1); expect_equal(gl$Q, fit$Q)
  au <- augment(fit)
  expect_s3_class(au, "tbl_df"); expect_equal(nrow(au), fit$m)
  expect_equal(sum(au$weight * au$.resid^2), fit$Q)
  expect_equal(au$.resid_curl + au$.resid_harm, au$.resid)
  expect_equal(sum(au$weight * au$.resid_curl^2), fit$Q_curl, tolerance = 1e-8)
  cs <- cyclic_share(fit, B = 29)
  tc <- tidy(cs)
  expect_equal(tc$kappa, cs$kappa); expect_equal(tc$p.value, cs$p)
  ts <- tidy(taste_test |> hr_standardize(winner, loser, segment))
  expect_named(ts, c("item", "pooled", "standardized", "rank_pooled", "rank_standardized"))
  tb <- tidy(hr_budget(n = 6, N = 1e4, gamma2 = 0.01))
  expect_equal(sum(tb$best), 1)
  tr <- hr_triangles(fit, cs)
  expect_s3_class(tr, "hr_triangles"); expect_s3_class(tr, "tbl_df")
})

test_that("autoplot methods build", {
  skip_if_not_installed("ggplot2")
  fit <- taste_test |> hr_edges(winner, loser) |> hodgerank()
  cs <- cyclic_share(fit, B = 29)
  plots <- list(ggplot2::autoplot(fit), ggplot2::autoplot(fit, type = "graph"),
                ggplot2::autoplot(fit, type = "graph", residual = "curl"), ggplot2::autoplot(fit, type = "decomposition"),
                ggplot2::autoplot(cs), ggplot2::autoplot(cyclic_share(fit, method = "chisq")),
                ggplot2::autoplot(hr_triangles(fit, cs)),
                ggplot2::autoplot(taste_test |> hr_standardize(winner, loser, segment)),
                ggplot2::autoplot(hr_budget(n = 8, N = 2e4, gamma2 = 0.01)))
  for (p in plots) {
    expect_s3_class(p, "ggplot")
    expect_no_error(ggplot2::ggplot_build(p))
  }
})

test_that("base plots run", {
  fit <- hodgerank(hr_edges(taste_test$winner, taste_test$loser))
  pdf(NULL); on.exit(grDevices::dev.off())
  expect_invisible(plot(fit))
  expect_invisible(plot(cyclic_share(fit, B = 19)))
  expect_invisible(plot(hr_budget(n = 8, N = 2e4, gamma2 = 0.01)))
})
