# Comparison of EV-Net with NicheNet on the same inputs (reviewer 3, point II)
#
# For each use case, compares nichenetr with NicheNet's own ligand-target matrix and
# EV-Net with the EV cargo-target matrix:
#   1. coverage: how much of the EV cargo list each tool can score
#   2. agreement: activity rankings for the ligands both tools score
#   3. matrix similarity: per-ligand correlation between the two matrices
#   4. same code: nichenetr run on the EV-Net matrix gives EV-Net's scores
#
# Run from the root of the EV-Net repository:
#   Rscript additional_experiments/nichenet_comparison/compare_nichenet.R
# Needs about 6 GB of free RAM (the mouse EV cargo-target matrix is 3.6 GB in memory).
# nichenetr: uses the installed package, or the source folder given in the
# environment variable NICHENETR_PATH (loaded with pkgload::load_all).

suppressMessages({
  library(dplyr); library(tidyr); library(tibble); library(ggplot2)
  pkgload::load_all(".", quiet = TRUE)                       # EVNet from this repository
  if (!requireNamespace("nichenetr", quietly = TRUE))
    pkgload::load_all(Sys.getenv("NICHENETR_PATH"), quiet = TRUE, export_all = FALSE)
})
cat("nichenetr version:", as.character(utils::packageVersion("nichenetr")), "\n")

exp_dir   <- "additional_experiments/nichenet_comparison"
res_dir   <- file.path(exp_dir, "results"); dir.create(res_dir, showWarnings = FALSE)
cache_dir <- Sys.getenv("EVNET_CACHE", tools::R_user_dir("EVNet", which = "cache"))
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
options(timeout = 3600)

# Download a file once into the cache
cached <- function(url, file) {
  path <- file.path(cache_dir, file)
  if (!file.exists(path)) utils::download.file(url, path, mode = "wb", quiet = TRUE)
  path
}

## ---- Matrices and networks (mouse) ----
nichenet_matrix <- readRDS(cached("https://zenodo.org/records/7074291/files/ligand_target_matrix_nsga2r_final_mouse.rds",
                                  "ligand_target_matrix_nsga2r_final_mouse.rds"))
lr_network <- readRDS(cached("https://zenodo.org/records/7074291/files/lr_network_mouse_21122021.rds",
                             "lr_network_mouse_21122021.rds")) %>% distinct(from, to)
weighted_networks <- readRDS(cached("https://zenodo.org/records/7074291/files/weighted_networks_nsga2r_final_mouse.rds",
                                    "weighted_networks_nsga2r_final_mouse.rds"))
lr_sig <- weighted_networks$lr_sig; gr <- weighted_networks$gr
evnet_matrix <- load_EV_cargo_target_matrix("mouse", cache_dir = cache_dir)
stopifnot(setequal(rownames(nichenet_matrix), rownames(evnet_matrix)))
evnet_matrix <- evnet_matrix[rownames(nichenet_matrix), ]

## ---- 3. Matrix similarity for all shared ligands ----
shared_ligands <- intersect(colnames(nichenet_matrix), colnames(evnet_matrix))
ligand_cor <- vapply(shared_ligands, function(l) suppressWarnings(cor(nichenet_matrix[, l], evnet_matrix[, l])), numeric(1))
matrix_similarity <- tibble(ligand = shared_ligands, pearson = ligand_cor)
write.csv(matrix_similarity, file.path(res_dir, "matrix_similarity_per_ligand.csv"), row.names = FALSE)
cat("\nNicheNet ligands:", ncol(nichenet_matrix), " also EV-Net columns:", length(shared_ligands),
    "\nPer-ligand Pearson correlation between the matrices: median", round(median(ligand_cor, na.rm = TRUE), 3),
    " IQR", paste(round(quantile(ligand_cor, c(.25, .75), na.rm = TRUE), 3), collapse = "-"),
    " (NA:", sum(is.na(ligand_cor)), ")\n")

## ---- Use case inputs ----
uc1 <- readRDS(file.path(exp_dir, "inputs/use_case_1_inputs.rds"))   # from the use case 1 tutorial (Seurat steps)
lps <- read.csv(cached("https://zenodo.org/records/17391831/files/LPS_microglia_EVs.csv?download=1", "LPS_microglia_EVs.csv"))
rx  <- readRDS(cached("https://zenodo.org/records/17581185/files/receiving_microglia_expression.rds?download=1",
                      "receiving_microglia_expression.rds"))
uc2 <- list(cargo_list = lps$X[lps$diff.LPS.Control > 0 & lps$Pr..F. < 0.1],
            expressed_genes_receiver = rx$UniProt,
            geneset_oi = rx$UniProt[!is.na(rx$padj) & rx$padj < 0.1 & abs(rx$log2FoldChange) >= 0.25])
uc2$geneset_oi <- uc2$geneset_oi[uc2$geneset_oi %in% rownames(evnet_matrix)]
uc2$background_expressed_genes <- uc2$expressed_genes_receiver[uc2$expressed_genes_receiver %in% rownames(evnet_matrix)]
use_cases <- list("Use case 1" = uc1, "Use case 2" = uc2)

## ---- 1, 2, 4 per use case ----
coverage <- list(); agreement <- list(); activities <- list(); same_code <- list()
for (uc_name in names(use_cases)) {
  uc <- use_cases[[uc_name]]
  # NicheNet rule (nichenetr tutorials): ligands whose receptor is expressed in the recipient cells
  expressed_receptors <- intersect(unique(lr_network$to), uc$expressed_genes_receiver)
  nichenet_potential <- intersect(unique(lr_network$from[lr_network$to %in% expressed_receptors]), colnames(nichenet_matrix))
  # EV-Net rule (EV-Net tutorials): cargo with a signalling or regulatory link to an expressed gene
  expressed_interactors <- intersect(rownames(evnet_matrix), uc$expressed_genes_receiver)
  evnet_potential <- unique(c(lr_sig$from[lr_sig$to %in% expressed_interactors], gr$from[gr$to %in% expressed_interactors]))

  cargo <- uc$cargo_list
  nichenet_cargo <- intersect(cargo, nichenet_potential)
  evnet_cargo <- intersect(cargo, evnet_potential)
  coverage[[uc_name]] <- tibble(use_case = uc_name, cargo_list = length(cargo),
                                nichenet_in_matrix = sum(cargo %in% colnames(nichenet_matrix)),
                                nichenet_scored = length(nichenet_cargo),
                                evnet_in_matrix = sum(cargo %in% colnames(evnet_matrix)),
                                evnet_scored = length(evnet_cargo))

  nn <- nichenetr::predict_ligand_activities(geneset = uc$geneset_oi, background_expressed_genes = uc$background_expressed_genes,
                                             ligand_target_matrix = nichenet_matrix, potential_ligands = nichenet_cargo)
  ev <- suppressWarnings(predict_EV_cargo_activities(geneset = uc$geneset_oi, background_expressed_genes = uc$background_expressed_genes,
                                                     EV_cargo_target_matrix = evnet_matrix, potential_EV_cargo = evnet_cargo))
  nn <- nn %>% arrange(-aupr_corrected) %>% mutate(rank_nichenet = row_number())
  ev <- ev %>% arrange(-aupr_corrected) %>% mutate(rank_evnet = row_number())

  both <- inner_join(nn %>% select(cargo = test_ligand, auroc_nichenet = auroc, aupr_corrected_nichenet = aupr_corrected, rank_nichenet),
                     ev %>% select(cargo = test_EV_cargo, auroc_evnet = auroc, aupr_corrected_evnet = aupr_corrected, rank_evnet), by = "cargo")
  activities[[uc_name]] <- full_join(ev %>% select(cargo = test_EV_cargo, auroc_evnet = auroc, aupr_corrected_evnet = aupr_corrected, rank_evnet),
                                     nn %>% select(cargo = test_ligand, auroc_nichenet = auroc, aupr_corrected_nichenet = aupr_corrected, rank_nichenet),
                                     by = "cargo") %>%
    mutate(use_case = uc_name, scored_by_nichenet = !is.na(rank_nichenet), .before = 1) %>% arrange(rank_evnet)

  top_n_evnet <- min(30, nrow(ev))
  top10_shared_nn <- both %>% arrange(rank_nichenet) %>% head(10) %>% pull(cargo)
  top10_shared_ev <- both %>% arrange(rank_evnet) %>% head(10) %>% pull(cargo)
  agreement[[uc_name]] <- tibble(
    use_case = uc_name, shared_scored = nrow(both),
    spearman_aupr_corrected = suppressWarnings(cor(both$aupr_corrected_nichenet, both$aupr_corrected_evnet, method = "spearman")),
    top10_overlap = length(intersect(top10_shared_nn, top10_shared_ev)),
    evnet_top30_scored_by_nichenet = sum(head(ev$test_EV_cargo, top_n_evnet) %in% nn$test_ligand),
    best_auroc_nichenet = max(nn$auroc, na.rm = TRUE), best_auroc_evnet = max(ev$auroc, na.rm = TRUE))

  # 4. nichenetr on the EV-Net matrix gives EV-Net's scores (EV cargo with non-constant scores)
  nn_on_ev <- nichenetr::predict_ligand_activities(geneset = uc$geneset_oi, background_expressed_genes = uc$background_expressed_genes,
                                                   ligand_target_matrix = evnet_matrix[, evnet_cargo], potential_ligands = evnet_cargo)
  cmp <- inner_join(nn_on_ev %>% select(cargo = test_ligand, a = aupr_corrected, b = auroc),
                    ev %>% select(cargo = test_EV_cargo, c = aupr_corrected, d = auroc), by = "cargo") %>% filter(!is.na(c))
  same_code[[uc_name]] <- tibble(use_case = uc_name, cargo_compared = nrow(cmp),
                                 identical_scores = isTRUE(all.equal(cmp$a, cmp$c)) && isTRUE(all.equal(cmp$b, cmp$d)))
}
coverage <- bind_rows(coverage); agreement <- bind_rows(agreement); same_code <- bind_rows(same_code)
activities <- bind_rows(activities)
write.csv(coverage, file.path(res_dir, "coverage.csv"), row.names = FALSE)
write.csv(agreement, file.path(res_dir, "agreement.csv"), row.names = FALSE)
write.csv(same_code, file.path(res_dir, "same_code_check.csv"), row.names = FALSE)
write.csv(activities, file.path(res_dir, "activities_nichenet_vs_evnet.csv"), row.names = FALSE)
options(width = 160)
cat("\nCoverage:\n"); print(as.data.frame(coverage))
cat("\nAgreement:\n"); print(as.data.frame(agreement))
cat("\nSame code (nichenetr on the EV-Net matrix):\n"); print(as.data.frame(same_code))

## ---- Figures ----
col_nichenet <- "#257de0"; col_evnet <- "#f47230"
theme_set(theme_minimal(base_size = 11) +
            theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
                  legend.position = "top", legend.title = element_blank()))

cov_long <- coverage %>%
  transmute(use_case, `NicheNet` = nichenet_scored, `EV-Net` = evnet_scored, cargo_list) %>%
  pivot_longer(c(`NicheNet`, `EV-Net`), names_to = "tool", values_to = "scored") %>%
  mutate(tool = factor(tool, c("NicheNet", "EV-Net")), pct = 100 * scored / cargo_list,
         label = sprintf("%d (%.0f%%)", scored, pct))
p_cov <- ggplot(cov_long, aes(x = tool, y = pct, fill = tool)) +
  geom_col(width = 0.6) +
  geom_text(aes(label = label), vjust = -0.4, size = 3.3, colour = "#191919") +
  facet_wrap(~ paste0(use_case, " (", cargo_list, " EV cargo)")) +
  scale_fill_manual(values = c(NicheNet = col_nichenet, `EV-Net` = col_evnet)) +
  scale_y_continuous(limits = c(0, 105), breaks = seq(0, 100, 25), expand = c(0, 0)) +
  labs(x = NULL, y = "EV cargo that can be scored (%)",
       title = "Coverage of the EV cargo list",
       subtitle = "NicheNet: ligands with an expressed receptor\nEV-Net: any network node linked to an expressed gene") +
  theme(legend.position = "none")
ggsave(file.path(res_dir, "coverage.png"), p_cov, width = 7.5, height = 4, dpi = 300, bg = "white")
ggsave(file.path(res_dir, "coverage.pdf"), p_cov, width = 7.5, height = 4)

shared_df <- activities %>% filter(!is.na(rank_nichenet), !is.na(rank_evnet))
if (nrow(shared_df) > 0) {
  rho <- agreement %>% transmute(use_case, lab = sprintf("n = %d, Spearman rho = %.2f", shared_scored, spearman_aupr_corrected))
  p_agr <- ggplot(shared_df, aes(aupr_corrected_nichenet, aupr_corrected_evnet)) +
    geom_abline(slope = 1, intercept = 0, colour = "#9c9c9c", linewidth = 0.4, linetype = "dashed") +
    geom_point(colour = col_nichenet, size = 2.4, alpha = 0.85) +
    ggrepel::geom_text_repel(aes(label = cargo), size = 3, colour = "#191919", min.segment.length = 0, seed = 1) +
    geom_text(data = rho, aes(x = -Inf, y = Inf, label = lab), hjust = -0.05, vjust = 1.5, size = 3.2, colour = "#666666", inherit.aes = FALSE) +
    facet_wrap(~ use_case, scales = "free") +
    labs(x = "aupr_corrected, NicheNet matrix", y = "aupr_corrected, EV-Net matrix",
         title = "Ligands scored by both tools") +
    theme(panel.grid.major.x = element_line(colour = "#efefef"))
  ggsave(file.path(res_dir, "agreement_shared_ligands.png"), p_agr, width = 7, height = 3.8, dpi = 300, bg = "white")
  ggsave(file.path(res_dir, "agreement_shared_ligands.pdf"), p_agr, width = 7, height = 3.8)
}
cat("\nResults written to", res_dir, "\n")
