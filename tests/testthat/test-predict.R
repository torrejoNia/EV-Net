test_that("predict_EV_cargo_activities ranks the informative EV cargo first", {
  d <- toy_data()
  res <- suppressWarnings(suppressMessages(
    predict_EV_cargo_activities(d$geneset, d$background, d$matrix, d$cargo)))
  expect_named(res, c("test_EV_cargo", "auroc", "aupr", "aupr_corrected", "pearson"))
  expect_equal(nrow(res), length(d$cargo))
  expect_equal(res$test_EV_cargo[which.max(res$aupr_corrected)], "c1")
})

test_that("EV cargo without predicted targets get NA scores and are reported", {
  d <- toy_data()
  expect_message(res <- suppressWarnings(
    predict_EV_cargo_activities(d$geneset, d$background, d$matrix, d$cargo)), "c3")
  expect_true(all(is.na(unlist(res[res$test_EV_cargo == "c3", -1]))))
  # constant predictions no longer get an AUPR of about 0.5
  expect_true(all(res$aupr_corrected < 0.5, na.rm = TRUE))
})

test_that("single = FALSE is refused with a clear message", {
  d <- toy_data()
  expect_error(predict_EV_cargo_activities(d$geneset, d$background, d$matrix, d$cargo, single = FALSE),
               "not available in EV-Net")
})

test_that("a low highest AUROC gives a warning", {
  d <- toy_data()
  cargo <- setdiff(d$cargo, c("c1", "c3"))
  expect_warning(suppressMessages(
    predict_EV_cargo_activities(d$geneset, d$background, d$matrix, cargo)), "highest AUROC")
})

test_that("p-values are added, valid and reproducible with a seed", {
  d <- toy_data()
  run <- function() suppressWarnings(suppressMessages(
    predict_EV_cargo_activities(d$geneset, d$background, d$matrix, d$cargo, n_iter = 20, seed = 1)))
  a <- run(); b <- run()
  expect_true(all(c("pval", "p_adj") %in% names(a)))
  expect_identical(a, b)
  expect_true(all(a$pval >= 1 / 21, na.rm = TRUE))
  expect_true(all(a$pval <= 1, na.rm = TRUE))
  expect_equal(a$pval[a$test_EV_cargo == "c1"], 1 / 21)
  expect_true(is.na(a$pval[a$test_EV_cargo == "c3"]))
})

test_that("annotate adds the network annotation columns", {
  d <- toy_data()
  m <- d$matrix; colnames(m)[1:2] <- c("Scly", "Tnf")
  res <- suppressWarnings(suppressMessages(
    predict_EV_cargo_activities(d$geneset, d$background, m, colnames(m), annotate = "mouse")))
  expect_true(all(c("is_transcriptional_regulator", "gr_out_degree", "main_regulatory_source") %in% names(res)))
  expect_true(res$is_transcriptional_regulator[res$test_EV_cargo == "Scly"])
})
