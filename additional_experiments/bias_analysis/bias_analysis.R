# Do EV cargo activity scores reflect network position or popularity? (reviewer 3, point VIII)
#
# Relates the use case activity scores (aupr_corrected, as computed in the tutorials) to
# each EV cargo's annotation: transcriptional regulator status, number of regulatory targets,
# number of signalling links, number of regulatory data sources and PubMed citations.
#
# Run from the root of the EV-Net repository:
#   Rscript additional_experiments/bias_analysis/bias_analysis.R

suppressMessages({ library(dplyr); library(tidyr); library(ggplot2); pkgload::load_all(".", quiet = TRUE) })
exp_dir <- "additional_experiments/bias_analysis"
res_dir <- file.path(exp_dir, "results"); dir.create(res_dir, showWarnings = FALSE)

use_cases <- c("Use case 1" = "use_case_1", "Use case 2" = "use_case_2")
acts <- bind_rows(lapply(names(use_cases), function(uc)
  read.csv(file.path(exp_dir, "inputs", paste0(use_cases[[uc]], "_activities.csv"))) %>%
    mutate(use_case = uc) %>% arrange(-aupr_corrected) %>% mutate(rank = row_number(), n_cargo = n()))) %>%
  left_join(annotate_EV_cargo(unique(.$test_EV_cargo), organism = "mouse"), by = c("test_EV_cargo" = "EV_cargo"))

# 1. Spearman correlation of aupr_corrected with each annotation
vars <- c(gr_out_degree = "Regulatory targets (gr out-degree)", lr_sig_out_degree = "Signalling links out",
          lr_sig_in_degree = "Signalling links in", n_regulatory_sources = "Regulatory data sources",
          ncitations = "PubMed citations")
correlations <- acts %>% group_by(use_case) %>% group_modify(~ bind_rows(lapply(names(vars), function(v) {
  ok <- !is.na(.x[[v]]) & !is.na(.x$aupr_corrected)
  ct <- suppressWarnings(cor.test(.x$aupr_corrected[ok], .x[[v]][ok], method = "spearman"))
  tibble(annotation = vars[[v]], n = sum(ok), spearman_rho = unname(ct$estimate), p_value = ct$p.value) }))) %>% ungroup()

# 2. Transcriptional regulators vs other EV cargo
regulators <- acts %>% group_by(use_case) %>% summarise(
  n_cargo = n(), n_regulators = sum(is_transcriptional_regulator),
  median_aupr_corrected_regulators = median(aupr_corrected[is_transcriptional_regulator], na.rm = TRUE),
  median_aupr_corrected_others = median(aupr_corrected[!is_transcriptional_regulator], na.rm = TRUE),
  wilcoxon_p = suppressWarnings(wilcox.test(aupr_corrected[is_transcriptional_regulator], aupr_corrected[!is_transcriptional_regulator])$p.value),
  regulators_in_top30 = sum(is_transcriptional_regulator[rank <= 30]),
  expected_in_top30 = round(30 * mean(is_transcriptional_regulator), 1),
  single_source_regulators_in_top30 = sum(is_transcriptional_regulator[rank <= 30] & n_regulatory_sources[rank <= 30] == 1),
  .groups = "drop")

write.csv(correlations, file.path(res_dir, "correlations.csv"), row.names = FALSE)
write.csv(regulators, file.path(res_dir, "transcriptional_regulators.csv"), row.names = FALSE)
write.csv(acts %>% select(use_case, rank, test_EV_cargo, auroc, aupr_corrected, is_ligand, is_receptor, is_transcriptional_regulator,
                          lr_sig_out_degree, lr_sig_in_degree, gr_out_degree, n_regulatory_sources, regulatory_evidence,
                          main_regulatory_source, main_source_fraction, ncitations),
          file.path(res_dir, "activities_annotated.csv"), row.names = FALSE)
options(width = 160)
print(as.data.frame(correlations %>% mutate(across(c(spearman_rho), ~ round(.x, 3)), p_value = signif(p_value, 2))))
print(as.data.frame(regulators))
cat("\nTop 10 per use case:\n")
print(as.data.frame(acts %>% filter(rank <= 10) %>% select(use_case, rank, test_EV_cargo, aupr_corrected, is_ligand, is_transcriptional_regulator,
                                                         gr_out_degree, n_regulatory_sources, main_regulatory_source, ncitations)))

# Figure: aupr_corrected vs number of regulatory targets, transcriptional regulators vs others
col_reg <- "#f47230"; col_other <- "#257de0"
plot_df <- acts %>% mutate(group = ifelse(is_transcriptional_regulator, "Transcriptional regulator", "Not a transcriptional regulator"),
                           group = factor(group, c("Not a transcriptional regulator", "Transcriptional regulator")))
p <- ggplot(plot_df, aes(gr_out_degree + 1, aupr_corrected, colour = group)) +
  geom_point(size = 1.8, alpha = 0.8) +
  ggrepel::geom_text_repel(data = plot_df %>% filter(rank <= 5), aes(label = test_EV_cargo), size = 3,
                           colour = "#191919", min.segment.length = 0, seed = 1, nudge_x = 0.6,
                           direction = "y", hjust = 0, segment.colour = "#9c9c9c") +
  facet_wrap(~ use_case, scales = "free_y") +
  scale_x_log10() +
  scale_colour_manual(values = c(`Not a transcriptional regulator` = col_other, `Transcriptional regulator` = col_reg)) +
  labs(x = "Regulatory targets + 1 (log scale)", y = "aupr_corrected", colour = NULL,
       title = "EV cargo activity and gene regulatory annotation",
       subtitle = "Top 5 EV cargo per use case labelled") +
  theme_minimal(base_size = 11) + theme(legend.position = "top", panel.grid.minor = element_blank())
ggsave(file.path(res_dir, "activity_vs_regulatory_targets.png"), p, width = 7.5, height = 4, dpi = 300, bg = "white")
ggsave(file.path(res_dir, "activity_vs_regulatory_targets.pdf"), p, width = 7.5, height = 4)
cat("\nResults written to", res_dir, "\n")
