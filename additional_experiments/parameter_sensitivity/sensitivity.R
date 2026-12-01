# How sensitive are the use case rankings to the two settings of the EV cargo-target
# matrix? (Reviewer 3, points II and VII; Joeri Sleegers, comment C26)
#
# For the EV cargo of one use case, the matrix columns are recomputed exactly as in
# nichenetr's construct_ligand_target_matrix() (personalised PageRank on the
# ligand-signalling network, cutoff on each seed's scores, multiplication by the gene
# regulatory network) for a grid of damping factors and ltf_cutoff values, and the EV
# cargo are ranked again with predict_EV_cargo_activities(). The default setting
# (damping 0.5, ltf_cutoff 0.99) reproduces the deposited EV-Net matrix.
#
# Run from the root of the EV-Net repository, one use case at a time (low memory):
#   Rscript additional_experiments/parameter_sensitivity/sensitivity.R use_case_1
# Needs the NicheNet v2 mouse weighted networks (downloaded once into EVNET_CACHE).

suppressMessages({ library(dplyr); pkgload::load_all(".", quiet = TRUE) })
use_case <- commandArgs(TRUE)[1]
exp_dir <- "additional_experiments/parameter_sensitivity"
res_dir <- file.path(exp_dir, "results"); dir.create(res_dir, showWarnings = FALSE)
cache_dir <- Sys.getenv("EVNET_CACHE", tools::R_user_dir("EVNet", which = "cache"))
options(timeout = 3600)
path <- file.path(cache_dir, "weighted_networks_nsga2r_final_mouse.rds")
if (!file.exists(path)) download.file("https://zenodo.org/records/7074291/files/weighted_networks_nsga2r_final_mouse.rds", path, mode = "wb")

dampings <- c(0.1, 0.3, 0.5, 0.7, 0.789, 0.9)
cutoffs  <- c(0.9, 0.926, 0.95, 0.99, 0.999)
default  <- c(damping = 0.5, cutoff = 0.99)

inputs <- readRDS(file.path(exp_dir, "inputs", paste0(use_case, ".rds")))
EV_cargo <- inputs$EV_cargo
genes_used <- union(inputs$background, inputs$geneset)
cat(use_case, ": gene set", length(inputs$geneset), "| background", length(inputs$background), "| EV cargo", length(EV_cargo), "\n")

## Networks, as in nichenetr
weighted_networks <- readRDS(path)
lr_sig <- weighted_networks$lr_sig; gr <- weighted_networks$gr; rm(weighted_networks)
allgenes <- sort(unique(c(lr_sig$from, lr_sig$to, gr$from, gr$to)))
id <- setNames(seq_along(allgenes), allgenes)
signalling <- igraph::graph_from_adjacency_matrix(
  Matrix::sparseMatrix(id[lr_sig$from], id[lr_sig$to], x = lr_sig$weight, dims = rep(length(allgenes), 2)),
  weighted = TRUE, mode = "directed")
grn <- Matrix::sparseMatrix(id[gr$from], id[gr$to], x = gr$weight, dims = rep(length(allgenes), 2),
                            dimnames = list(allgenes, allgenes))
grn_used <- grn[, intersect(genes_used, allgenes)]
rm(lr_sig, gr, grn); invisible(gc())

# Personalised PageRank from each seed (rows: seeds, columns: all network genes)
propagate <- function(damping) {
  t(vapply(EV_cargo, function(seed) {
    restart <- rep(0, length(allgenes)); restart[id[seed]] <- 1
    igraph::page_rank(signalling, algo = "prpack", directed = TRUE, damping = damping, personalized = restart)$vector
  }, numeric(length(allgenes))))
}
# Cutoff on each seed's scores (as nichenetr: values <= the quantile are set to 0)
apply_cutoff <- function(ppr, cutoff) {
  t(apply(ppr, 1, function(x) { x[x <= quantile(x, cutoff)] <- 0; x }))
}
score <- function(ltf) {
  m <- t(as.matrix(ltf %*% grn_used)); colnames(m) <- EV_cargo; m      # genes x EV cargo
}
rank_cargo <- function(m) {
  suppressWarnings(suppressMessages(
    predict_EV_cargo_activities(inputs$geneset, inputs$background, m, EV_cargo))) %>%
    arrange(-aupr_corrected) %>% mutate(rank = row_number())
}

## Grid
activities <- list(); columns_default <- NULL; columns <- list()
for (d in dampings) {
  t0 <- Sys.time(); ppr <- propagate(d)
  for (k in cutoffs) {
    m <- score(apply_cutoff(ppr, k))
    if (d == default["damping"] && k == default["cutoff"]) columns_default <- m
    columns[[paste(d, k)]] <- m
    activities[[paste(d, k)]] <- rank_cargo(m) %>% mutate(damping = d, ltf_cutoff = k, .before = 1)
  }
  cat(sprintf("damping %.3f done (%s)\n", d, format(Sys.time() - t0, digits = 2)))
}
activities <- bind_rows(activities)

## Check the default against the deposited EV-Net matrix (only the EV cargo columns are kept)
evnet <- load_EV_cargo_target_matrix("mouse", cache_dir = cache_dir)
check <- max(abs(evnet[rownames(columns_default), EV_cargo] - columns_default))
rm(evnet); invisible(gc())
cat("default setting vs deposited matrix: max abs difference", signif(check, 3), "\n")

## Outcomes per setting, compared with the default
ref <- activities %>% filter(damping == default["damping"], ltf_cutoff == default["cutoff"])
top <- function(x, n) x$test_EV_cargo[x$rank <= n]
summary <- activities %>% group_by(damping, ltf_cutoff) %>% group_modify(function(x, key) {
  j <- match(ref$test_EV_cargo, x$test_EV_cargo)
  mcol <- columns[[paste(key$damping, key$ltf_cutoff)]]
  col_cor <- vapply(EV_cargo, function(cg) suppressWarnings(cor(mcol[, cg], columns_default[, cg])), numeric(1))
  tibble(spearman_ranking_vs_default = suppressWarnings(cor(ref$rank, x$rank[j], method = "spearman")),
         top10_overlap = length(intersect(top(ref, 10), top(x, 10))),
         top20_overlap = length(intersect(top(ref, 20), top(x, 20))),
         best_auroc = max(x$auroc, na.rm = TRUE),
         top3 = paste(head(x$test_EV_cargo, 3), collapse = ", "),
         median_column_cor_vs_default = median(col_cor, na.rm = TRUE))
}) %>% ungroup() %>% mutate(use_case = use_case, .before = 1)

write.csv(activities %>% mutate(use_case = use_case, .before = 1), file.path(res_dir, paste0(use_case, "_activities.csv")), row.names = FALSE)
write.csv(summary, file.path(res_dir, paste0(use_case, "_summary.csv")), row.names = FALSE)
options(width = 170); print(as.data.frame(summary %>% mutate(across(where(is.double), ~ round(.x, 3)))))
