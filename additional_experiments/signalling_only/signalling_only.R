# Which EV cargo remain top-ranked when they are scored through signalling only?
# (Reviewer 3, point VIII; Anais Baudot's suggestion to look for candidates without these biases)
#
# In the NicheNet model, the score of seed c for target gene t is
#   sum over regulators k of ltf[c, k] * gr[k, t]
# where ltf[c, ] is the propagation of c through the signalling network (after
# ltf_cutoff) and gr the gene regulatory network. If c is itself a transcriptional regulator,
# its own regulatory links enter through the term ltf[c, c] * gr[c, t]. Setting
# ltf[c, c] = 0 for each seed removes exactly its own regulatory links and keeps
# everything that reaches regulators through signalling. (nichenetr's
# remove_direct_links = "ligand" removes the regulatory links of all seeds at once,
# which in EV-Net, where every node is a seed, would remove all regulators.)
#
# Run from the root of the EV-Net repository:
#   NICHENETR_PATH=/path/to/nichenetr Rscript additional_experiments/signalling_only/signalling_only.R
# Needs about 9 GB of free RAM (it also loads the EV-Net matrices to check the rebuild;
# mouse use cases 1-3 first, then human use case 4).

suppressMessages({
  library(dplyr); library(tidyr); library(tibble); library(ggplot2)
  pkgload::load_all(".", quiet = TRUE)
  if (!requireNamespace("nichenetr", quietly = TRUE))
    pkgload::load_all(Sys.getenv("NICHENETR_PATH"), quiet = TRUE, export_all = TRUE)
})
exp_dir   <- "additional_experiments/signalling_only"
res_dir   <- file.path(exp_dir, "results"); dir.create(res_dir, showWarnings = FALSE)
cache_dir <- Sys.getenv("EVNET_CACHE", tools::R_user_dir("EVNet", which = "cache"))
options(timeout = 3600)
cached <- function(url, file) {
  path <- file.path(cache_dir, file)
  if (!file.exists(path)) utils::download.file(url, path, mode = "wb", quiet = TRUE)
  path
}

## ---- Use case inputs (as in the tutorials; activity scores from inputs/) ----
act <- function(n) read.csv(sprintf("additional_experiments/signalling_only/inputs/use_case_%d_activities.csv", n))
cmp <- "additional_experiments/nichenet_comparison/inputs"
uc1 <- readRDS(file.path(cmp, "use_case_1_inputs.rds"))
uc3 <- readRDS(file.path(cmp, "use_case_3_inputs.rds"))
uc4 <- readRDS(file.path(cmp, "use_case_4_inputs.rds"))
rx  <- readRDS(cached("https://zenodo.org/records/17581185/files/receiving_microglia_expression.rds?download=1",
                      "receiving_microglia_expression.rds"))
use_cases <- list(
  mouse = list(
    "Use case 1" = list(geneset = uc1$geneset_oi, background = uc1$background_expressed_genes, activities = act(1)),
    "Use case 2" = list(geneset = unique(rx$UniProt[!is.na(rx$padj) & rx$padj < 0.1 & abs(rx$log2FoldChange) >= 0.25]),
                        background = unique(rx$UniProt), activities = act(2)),
    "Use case 3" = list(geneset = uc3$geneset_oi, background = uc3$expressed_genes_receiver, activities = act(3))),
  human = list(
    "Use case 4" = list(geneset = uc4$geneset_oi, background = uc4$expressed_genes_receiver, activities = act(4))))
files <- list(mouse = c(lr = "lr_network_mouse_21122021.rds", weighted = "weighted_networks_nsga2r_final_mouse.rds"),
              human = c(lr = "lr_network_human_21122021.rds", weighted = "weighted_networks_nsga2r_final.rds"))
zenodo <- "https://zenodo.org/records/7074291/files/"

results <- list(); summary <- list(); checks <- list()
for (organism in names(use_cases)) {
  ## ---- Networks ----
  f <- files[[organism]]
  weighted_networks <- readRDS(cached(paste0(zenodo, f[["weighted"]]), f[["weighted"]]))
  lr_network <- readRDS(cached(paste0(zenodo, f[["lr"]]), f[["lr"]])) %>% distinct(from, to)
  cargo <- unique(unlist(lapply(use_cases[[organism]], function(u) u$activities$test_EV_cargo)))
  cat("\n", organism, ": EV cargo to rebuild:", length(cargo), "\n")

  ## ---- Rebuild the columns (same settings as the EV-Net matrices) ----
  t0 <- Sys.time()
  ltf <- nichenetr:::construct_ligand_tf_matrix(weighted_networks, lr_network, ligands = as.list(cargo),
                                                ltf_cutoff = 0.99, algorithm = "PPR", damping_factor = 0.5)
  grn <- nichenetr:::construct_tf_target_matrix(weighted_networks)
  cat("propagation time:", format(Sys.time() - t0), "\n")
  rm(weighted_networks); invisible(gc())
  ltf <- ltf[cargo, , drop = FALSE]
  full <- t(as.matrix(ltf %*% grn))

  ltf_signalling <- ltf
  own <- cbind(match(cargo, rownames(ltf)), match(cargo, colnames(ltf)))
  own <- own[!is.na(own[, 2]), , drop = FALSE]
  ltf_signalling[own] <- 0
  signalling_only <- t(as.matrix(ltf_signalling %*% grn))
  rm(ltf, ltf_signalling, grn); invisible(gc())

  ## ---- Check: the rebuilt columns equal the deposited EV-Net matrix ----
  evnet_matrix <- load_EV_cargo_target_matrix(organism, cache_dir = cache_dir)
  genes <- intersect(rownames(evnet_matrix), rownames(full))
  max_diff <- max(abs(evnet_matrix[genes, cargo] - full[genes, cargo]))
  cat("Rebuilt columns vs deposited matrix: max abs difference", signif(max_diff, 3),
      " (genes compared:", length(genes), ")\n")
  checks[[organism]] <- tibble(organism = organism, cargo = length(cargo), max_abs_difference = max_diff)
  rm(evnet_matrix); invisible(gc())
  full <- full[genes, ]; signalling_only <- signalling_only[genes, ]

  ## ---- Re-rank each use case with signalling-only scores ----
  annotation <- annotate_EV_cargo(cargo, organism = organism)
  for (uc_name in names(use_cases[[organism]])) {
    u <- use_cases[[organism]][[uc_name]]
    uc_cargo <- u$activities$test_EV_cargo
    geneset <- intersect(u$geneset, genes); background <- intersect(u$background, genes)
    scored <- suppressWarnings(suppressMessages(
      predict_EV_cargo_activities(geneset, background, signalling_only[, uc_cargo, drop = FALSE], uc_cargo)))
    check <- suppressWarnings(suppressMessages(
      predict_EV_cargo_activities(geneset, background, full[, uc_cargo, drop = FALSE], uc_cargo)))
    same <- isTRUE(all.equal(check %>% arrange(test_EV_cargo) %>% pull(aupr_corrected),
                             u$activities %>% arrange(test_EV_cargo) %>% pull(aupr_corrected)))
    r <- check %>% select(EV_cargo = test_EV_cargo, auroc, aupr_corrected) %>%
      arrange(-aupr_corrected) %>% mutate(rank = row_number()) %>%
      left_join(scored %>% transmute(EV_cargo = test_EV_cargo, auroc_signalling_only = auroc,
                                     aupr_corrected_signalling_only = aupr_corrected), by = "EV_cargo") %>%
      arrange(-aupr_corrected_signalling_only) %>% mutate(rank_signalling_only = row_number()) %>%
      left_join(annotation %>% select(EV_cargo, is_ligand, is_transcriptional_regulator, gr_out_degree, n_regulatory_sources,
                                      main_regulatory_source, main_source_fraction), by = "EV_cargo") %>%
      mutate(use_case = uc_name, rank_change = rank_signalling_only - rank, .before = 1) %>% arrange(rank)
    results[[uc_name]] <- r
    top10 <- r$EV_cargo[r$rank <= 10]; top10_s <- r$EV_cargo[r$rank_signalling_only <= 10]
    summary[[uc_name]] <- tibble(
      use_case = uc_name, n_cargo = nrow(r), n_transcriptional_regulators = sum(r$is_transcriptional_regulator),
      tutorial_scores_reproduced = same,
      spearman_rank_all = cor(r$rank, r$rank_signalling_only, method = "spearman"),
      top10_kept = length(intersect(top10, top10_s)),
      top10_regulators_before = sum(r$is_transcriptional_regulator[r$rank <= 10]),
      top10_regulators_after = sum(r$is_transcriptional_regulator[r$rank_signalling_only <= 10]),
      best_auroc_signalling_only = max(r$auroc_signalling_only, na.rm = TRUE))
  }
  rm(full, signalling_only); invisible(gc())
}
results <- bind_rows(results); summary <- bind_rows(summary)
write.csv(results, file.path(res_dir, "ranks_with_and_without_own_regulatory_links.csv"), row.names = FALSE)
write.csv(summary, file.path(res_dir, "summary.csv"), row.names = FALSE)
write.csv(bind_rows(checks), file.path(res_dir, "rebuild_check.csv"), row.names = FALSE)
options(width = 170)
cat("\nSummary:\n"); print(as.data.frame(summary))
cat("\nTop 10 before and after, and the highlighted EV cargo:\n")
print(as.data.frame(results %>% filter(rank <= 10 | rank_signalling_only <= 10 | EV_cargo %in% c("Scly", "Mtdh", "Sqstm1", "CD40", "CD14")) %>%
                      select(use_case, EV_cargo, rank, rank_signalling_only, is_transcriptional_regulator, gr_out_degree,
                             main_regulatory_source, auroc, auroc_signalling_only) %>% arrange(use_case, rank)))

## ---- Figure: rank with vs without own regulatory links ----
col_reg <- "#f47230"; col_other <- "#257de0"
plot_df <- results %>% mutate(group = factor(ifelse(is_transcriptional_regulator, "Transcriptional regulator", "Not a transcriptional regulator"),
                                             c("Not a transcriptional regulator", "Transcriptional regulator")))
p <- ggplot(plot_df, aes(rank, rank_signalling_only, colour = group)) +
  geom_abline(slope = 1, intercept = 0, colour = "#9c9c9c", linewidth = 0.4, linetype = "dashed") +
  geom_point(size = 1.8, alpha = 0.8) +
  ggrepel::geom_text_repel(data = plot_df %>% filter(rank <= 5 | rank_signalling_only <= 5 | EV_cargo %in% c("Scly", "Mtdh", "Sqstm1")),
                           aes(label = EV_cargo), size = 3, colour = "#191919", min.segment.length = 0, seed = 1,
                           segment.colour = "#9c9c9c", max.overlaps = Inf) +
  facet_wrap(~ use_case, scales = "free", nrow = 1) +
  scale_x_continuous(trans = scales::compose_trans("log10", "reverse"), breaks = c(1, 3, 10, 30, 100, 300)) +
  scale_y_continuous(trans = scales::compose_trans("log10", "reverse"), breaks = c(1, 3, 10, 30, 100, 300)) +
  scale_colour_manual(values = c(`Not a transcriptional regulator` = col_other, `Transcriptional regulator` = col_reg)) +
  labs(x = "Rank (EV-Net matrix, log scale)", y = "Rank, own regulatory links removed", colour = NULL,
       title = "Ranking with and without each EV cargo's own regulatory links",
       subtitle = "Points on the dashed line keep their rank; top-ranked EV cargo are at the top right") +
  coord_cartesian(clip = "off") +
  theme_minimal(base_size = 11) + theme(legend.position = "top", panel.grid.minor = element_blank())
ggsave(file.path(res_dir, "rank_signalling_only.png"), p, width = 14, height = 4.5, dpi = 300, bg = "white")
ggsave(file.path(res_dir, "rank_signalling_only.pdf"), p, width = 14, height = 4.5)
cat("\nResults written to", res_dir, "\n")
