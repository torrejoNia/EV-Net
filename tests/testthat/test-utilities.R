test_that("gene symbols are converted between mouse and human", {
  expect_equal(unname(convert_mouse_to_human_symbols(c("Tnf", "Scly"))), c("TNF", "SCLY"))
  expect_equal(unname(convert_human_to_mouse_symbols(c("TNF", "SCLY"))), c("Tnf", "Scly"))
  expect_true(is.na(convert_mouse_to_human_symbols("NOTAGENE")))
  expect_error(convert_mouse_to_human_symbols("Tnf", version = 3))
})

test_that("aliases are converted to official symbols", {
  out <- convert_alias_to_symbols(c("IL-15", "TNF", "NOTAGENE1"), organism = "human", verbose = FALSE)
  expect_equal(unname(out), c("IL15", "TNF", "NOTAGENE1"))
})

test_that("get_expressed_genes uses the fraction of cells, several cell types and NA annotations", {
  m <- Matrix::Matrix(rbind(g1 = c(1, 1, 0, 0, 0, 0),
                            g2 = c(1, 0, 0, 1, 1, 0),
                            g3 = c(0, 0, 0, 0, 0, 1)), sparse = TRUE)
  annot <- c("a", "a", "a", "b", "b", NA)
  expect_equal(get_expressed_genes("a", m, celltype_annot = annot, pct = 0.5), "g1")
  expect_equal(get_expressed_genes(c("a", "b"), m, celltype_annot = annot, pct = 0.6), "g2")
  expect_error(get_expressed_genes("c", m, celltype_annot = annot), "not in celltype_annot")
})

test_that("annotate_EV_cargo returns one row per input, in order", {
  a <- annotate_EV_cargo(c("Ifi35", "Scly", "NOTAGENE"), organism = "mouse")
  expect_equal(a$EV_cargo, c("Ifi35", "Scly", "NOTAGENE"))
  expect_false(a$is_transcriptional_regulator[1])
  expect_equal(a$main_regulatory_source[2], "harmonizome_CHEA")
  expect_true(is.na(a$is_ligand[3]))
  expect_equal(nrow(EV_cargo_annotation_mouse), 19790)
  expect_equal(nrow(EV_cargo_annotation_human), 24845)
})

test_that("load_EV_cargo_target_matrix only accepts mouse or human", {
  expect_error(load_EV_cargo_target_matrix("rat", cache_dir = tempdir()))
})
