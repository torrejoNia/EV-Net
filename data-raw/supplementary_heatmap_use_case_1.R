# Readable version of the use case 1 target-gene heatmap, for the supplementary material.
#
# The use case 1 tutorial shows all predicted targets of the 30 top-ranked EV cargo
# (several hundred columns), which is fine on the website but not readable as a figure.
# This script reproduces the tutorial's analysis (same inputs, same functions and
# settings) and draws the same heatmap restricted to the 60 target genes with the
# highest regulatory potential, plus Zeb2 and Foxo1 (the targets of the signalling-path
# figure) if they are among the predicted targets of these EV cargo. Output: vignettes/figures/use_case_1-target-heatmap-readable.pdf / .png
#
# Run from the root of the repository (needs about 6 GB of free RAM):
#   Rscript data-raw/supplementary_heatmap_use_case_1.R

suppressMessages({ library(dplyr); library(ggplot2); pkgload::load_all(".", quiet = TRUE) })
cache_dir <- Sys.getenv("EVNET_CACHE", tools::R_user_dir("EVNet", which = "cache"))
options(timeout = 3600)

# Inputs of the use case 1 tutorial: gene set (genes higher in Kupffer cells than in
# hepatocytes), background and expressed genes (from the Seurat steps), and Ferreira et
# al.'s EV cargo list (bundled with EVNet)
uc1 <- readRDS("additional_experiments/nichenet_comparison/inputs/use_case_1_inputs.rds")
cargo_list <- unique(read.csv(system.file("extdata", "prediabetic_gut_EV_cargo_Ferreira2022.csv", package = "EVNet"))$gene_symbol)

path <- file.path(cache_dir, "weighted_networks_nsga2r_final_mouse.rds")
if (!file.exists(path)) download.file("https://zenodo.org/records/7074291/files/weighted_networks_nsga2r_final_mouse.rds", path, mode = "wb")
weighted_networks <- readRDS(path)
lr_sig <- weighted_networks$lr_sig; gr <- weighted_networks$gr

EV_cargo_target_matrix <- load_EV_cargo_target_matrix("mouse", cache_dir = cache_dir)
expressed_interactors <- intersect(rownames(EV_cargo_target_matrix), uc1$expressed_genes_receiver)
potential_EV_cargo <- unique(c(lr_sig$from[lr_sig$to %in% expressed_interactors], gr$from[gr$to %in% expressed_interactors]))
EV_cargo_target_matrix <- EV_cargo_target_matrix[rownames(EV_cargo_target_matrix) %in% uc1$expressed_genes_receiver,
                                                 colnames(EV_cargo_target_matrix) %in% potential_EV_cargo]
invisible(gc())
EV_cargo <- intersect(potential_EV_cargo, cargo_list)

EV_cargo_activities <- predict_EV_cargo_activities(geneset = uc1$geneset_oi, background_expressed_genes = uc1$background_expressed_genes,
                                                   EV_cargo_target_matrix = EV_cargo_target_matrix, potential_EV_cargo = EV_cargo) %>%
  arrange(-aupr_corrected)
cat("EV cargo:", length(EV_cargo), "| top 5:", paste(head(EV_cargo_activities$test_EV_cargo, 5), collapse = ", "), "\n")

# As in the tutorial: top 30 EV cargo, their 80 highest-scoring targets in the gene set, cutoff 0.5
best_upstream_EV_cargo <- EV_cargo_activities %>% top_n(30, aupr_corrected) %>% arrange(-aupr_corrected) %>% pull(test_EV_cargo)
links_df <- best_upstream_EV_cargo %>%
  lapply(get_weighted_EV_cargo_target_links, geneset = uc1$geneset_oi, EV_cargo_target_matrix = EV_cargo_target_matrix, n = 80) %>%
  bind_rows() %>% tidyr::drop_na()
links <- prepare_EV_cargo_target_visualization(EV_cargo_target_df = links_df, EV_cargo_target_matrix = EV_cargo_target_matrix, cutoff = 0.5)

# Readable version: the 60 targets with the highest regulatory potential, plus Zeb2 and Foxo1
order_EV_cargo <- intersect(best_upstream_EV_cargo, colnames(links)) %>% rev()
order_targets <- links_df %>% arrange(-weight) %>% pull(target) %>% unique() %>% intersect(rownames(links)) %>% head(60)
added <- setdiff(intersect(c("Zeb2", "Foxo1"), rownames(links)), order_targets)
cat("Network targets not among the predicted targets shown:", setdiff(c("Zeb2", "Foxo1"), rownames(links)), "\n")
order_targets <- c(order_targets, added)
vis <- t(links[order_targets, order_EV_cargo])

x_title <- paste0("Predicted target genes (top 60", if (length(added)) paste0(", plus ", paste(added, collapse = " and ")), ")")
p <- make_heatmap_ggplot(vis, "Prioritized EV cargo", x_title,
                         color = "purple", legend_title = "Regulatory potential") +
  scale_fill_gradient2(low = "whitesmoke", high = "purple", breaks = range(vis, na.rm = TRUE),
                       labels = scales::label_number(accuracy = 0.001))
out <- "vignettes/figures/use_case_1-target-heatmap-readable"
ggsave(paste0(out, ".pdf"), p, width = 14, height = 8)
ggsave(paste0(out, ".png"), p, width = 14, height = 8, dpi = 300, bg = "white")
cat("Saved", paste0(out, c(".pdf", ".png")), "\n")
