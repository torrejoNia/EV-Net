test_that("bootstrap results do not depend on the number of cores", {
  skip_on_os("windows")
  d <- toy_data()
  one <- bootstrap_EV_cargo_activity_analysis(d$background, d$geneset, d$background, d$matrix, d$cargo,
                                              n_iter = 6, seed = 3)
  two <- bootstrap_EV_cargo_activity_analysis(d$background, d$geneset, d$background, d$matrix, d$cargo,
                                              n_iter = 6, seed = 3, n_cores = 2)
  expect_length(one, 6)
  expect_identical(one, two)
})

test_that("calculate_p_value_bootstrap uses (k + 1) / (n + 1)", {
  boot <- lapply(1:9, function(i) tibble::tibble(test_EV_cargo = c("a", "b"), aupr_corrected = c(i / 10, 0)))
  obs <- tibble::tibble(test_EV_cargo = c("a", "b"), aupr_corrected = c(0.55, 1))
  p <- calculate_p_value_bootstrap(boot, obs)
  expect_equal(p$pval[p$test_EV_cargo == "a"], (4 + 1) / (9 + 1))  # 0.6, 0.7, 0.8, 0.9 >= 0.55
  expect_equal(p$pval[p$test_EV_cargo == "b"], 1 / 10)
  expect_true(all(p$p_adj >= p$pval))
})

test_that("the random number state of the session is restored", {
  d <- toy_data()
  set.seed(99); x1 <- runif(1)
  set.seed(99)
  invisible(bootstrap_EV_cargo_activity_analysis(d$background, d$geneset, d$background, d$matrix, d$cargo,
                                                 n_iter = 2, seed = 1))
  expect_equal(runif(1), x1)
})
