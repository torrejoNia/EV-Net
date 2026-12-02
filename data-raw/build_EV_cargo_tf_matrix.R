# Builds the EV cargo-to-regulator matrix ("EV_cargo_tf_matrix") used by
# get_EV_cargo_signaling_path(): for every seed of the EV cargo-target matrix, the
# personalised PageRank scores over the ligand-signalling network after ltf_cutoff,
# i.e. the first two steps of nichenetr's construct_ligand_target_matrix(). Multiplying
# this matrix by the gene regulatory network gives the EV cargo-target matrix.
#
# Same settings as the deposited EV cargo-target matrices: damping factor 0.5,
# ltf_cutoff 0.99, every node of the ligand-signalling network and every transcriptional regulator
# as a seed. Stored as a sparse matrix (genes in rows, EV cargo in columns).
#
# Run from the root of the repository (single core, low memory; about 1-2 h per organism):
#   Rscript data-raw/build_EV_cargo_tf_matrix.R mouse <output_dir>
#   Rscript data-raw/build_EV_cargo_tf_matrix.R human <output_dir>

suppressMessages(library(Matrix))
organism <- commandArgs(TRUE)[1]; out_dir <- commandArgs(TRUE)[2]
cache_dir <- Sys.getenv("EVNET_CACHE", tools::R_user_dir("EVNet", which = "cache"))
file <- if (organism == "mouse") "weighted_networks_nsga2r_final_mouse.rds" else "weighted_networks_nsga2r_final.rds"
path <- file.path(cache_dir, file)
if (!file.exists(path)) download.file(paste0("https://zenodo.org/records/7074291/files/", file), path, mode = "wb")

damping_factor <- 0.5
ltf_cutoff <- 0.99

weighted_networks <- readRDS(path)
lr_sig <- weighted_networks$lr_sig; gr <- weighted_networks$gr; rm(weighted_networks)
seeds <- unique(c(lr_sig$from, lr_sig$to, gr$from))                       # as in the build vignettes
allgenes <- sort(unique(c(lr_sig$from, lr_sig$to, gr$from, gr$to)))       # as in nichenetr
id <- setNames(seq_along(allgenes), allgenes)
signalling <- igraph::graph_from_adjacency_matrix(
  sparseMatrix(id[lr_sig$from], id[lr_sig$to], x = lr_sig$weight, dims = rep(length(allgenes), 2)),
  weighted = TRUE, mode = "directed")
cat(organism, ":", length(seeds), "seeds,", length(allgenes), "genes\n")

i_list <- vector("list", length(seeds)); x_list <- vector("list", length(seeds))
t0 <- Sys.time()
for (s in seq_along(seeds)) {
  restart <- rep(0, length(allgenes)); restart[id[seeds[s]]] <- 1
  scores <- igraph::page_rank(signalling, algo = "prpack", directed = TRUE, damping = damping_factor,
                              personalized = restart)$vector
  keep <- which(scores > quantile(scores, ltf_cutoff))                    # nichenetr sets x <= quantile to 0
  i_list[[s]] <- keep; x_list[[s]] <- scores[keep]
  if (s %% 1000 == 0) cat(sprintf("%d / %d seeds (%s)\n", s, length(seeds), format(Sys.time() - t0, digits = 3)))
}
EV_cargo_tf_matrix <- sparseMatrix(i = unlist(i_list), j = rep(seq_along(seeds), lengths(i_list)), x = unlist(x_list),
                                   dims = c(length(allgenes), length(seeds)), dimnames = list(allgenes, seeds))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_file <- file.path(out_dir, if (organism == "mouse") "EV_cargo_tf_matrix.rds" else "EV_cargo_tf_matrix_human.rds")
saveRDS(EV_cargo_tf_matrix, out_file)
cat("saved", out_file, ":", nrow(EV_cargo_tf_matrix), "x", ncol(EV_cargo_tf_matrix), "|", length(EV_cargo_tf_matrix@x),
    "non-zero values |", round(file.size(out_file) / 1e6, 1), "MB | total time", format(Sys.time() - t0, digits = 3), "\n")
