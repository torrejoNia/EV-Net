# Combines the per-use-case results of sensitivity.R into one table and figure.
# Run from the root of the EV-Net repository after sensitivity.R for each use case.
suppressMessages({ library(dplyr); library(ggplot2) })
res_dir <- "additional_experiments/parameter_sensitivity/results"
s <- bind_rows(lapply(sprintf("use_case_%d", 1:3), function(u) read.csv(file.path(res_dir, paste0(u, "_summary.csv")))))
s <- s %>% mutate(use_case = recode(use_case, use_case_1 = "Use case 1", use_case_2 = "Use case 2", use_case_3 = "Use case 3"))
write.csv(s, file.path(res_dir, "summary_all_use_cases.csv"), row.names = FALSE)

p <- ggplot(s, aes(factor(ltf_cutoff), factor(damping), fill = spearman_ranking_vs_default)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.2f", spearman_ranking_vs_default),
                colour = spearman_ranking_vs_default < 0.6), size = 3.1, show.legend = FALSE) +
  geom_tile(data = s %>% filter(damping == 0.5, ltf_cutoff == 0.99), fill = NA, colour = "#191919", linewidth = 0.9) +
  geom_tile(data = s %>% filter(damping == 0.789, ltf_cutoff == 0.926), fill = NA, colour = "#191919", linewidth = 0.9, linetype = "dashed") +
  facet_wrap(~ use_case) +
  scale_fill_gradient(low = "#cce3fd", high = "#1757ac", limits = c(0, 1), name = "Spearman correlation\nwith the default ranking") +
  scale_colour_manual(values = c(`TRUE` = "#191919", `FALSE` = "white")) +
  labs(x = "ltf_cutoff", y = "Damping factor",
       title = "Sensitivity of the EV cargo rankings to the matrix settings",
       subtitle = "Solid box: EV-Net default (0.5, 0.99). Dashed box: NicheNet's optimised values (0.789, 0.926)") +
  theme_minimal(base_size = 11) + theme(panel.grid = element_blank(), legend.position = "right")
ggsave(file.path(res_dir, "sensitivity_rankings.png"), p, width = 11, height = 4, dpi = 300, bg = "white")
ggsave(file.path(res_dir, "sensitivity_rankings.pdf"), p, width = 11, height = 4)
