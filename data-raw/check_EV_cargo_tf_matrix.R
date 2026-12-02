# Checks that EV_cargo_tf_matrix %*% gene regulatory network reproduces the deposited
# EV cargo-target matrix, for a random sample of EV cargo.
#   Rscript data-raw/check_EV_cargo_tf_matrix.R mouse <dir with EV_cargo_tf_matrix*.rds> <dir with EV_cargo_target_matrix*.rds>
suppressMessages(library(Matrix))
organism <- commandArgs(TRUE)[1]; tf_dir <- commandArgs(TRUE)[2]; target_dir <- commandArgs(TRUE)[3]
cache_dir <- Sys.getenv("EVNET_CACHE", tools::R_user_dir("EVNet", which = "cache"))
sfx <- if (organism == "mouse") "" else "_human"
tf <- readRDS(file.path(tf_dir, paste0("EV_cargo_tf_matrix", sfx, ".rds")))
wn <- readRDS(file.path(cache_dir, if (organism == "mouse") "weighted_networks_nsga2r_final_mouse.rds" else "weighted_networks_nsga2r_final.rds"))
id <- setNames(seq_len(nrow(tf)), rownames(tf))
grn <- sparseMatrix(id[wn$gr$from], id[wn$gr$to], x = wn$gr$weight, dims = rep(nrow(tf), 2), dimnames = list(rownames(tf), rownames(tf)))
rm(wn); invisible(gc())
set.seed(1); sample_cargo <- sample(colnames(tf), 200)
rebuilt <- as.matrix(t(grn) %*% tf[, sample_cargo])                           # genes x EV cargo
rm(grn); invisible(gc())
target <- readRDS(file.path(target_dir, paste0("EV_cargo_target_matrix", sfx, ".rds")))
cat(organism, ": EV_cargo_tf_matrix", nrow(tf), "x", ncol(tf), "; deposited target matrix", nrow(target), "x", ncol(target), "\n")
cat("same EV cargo (columns) as the deposited matrix:", setequal(colnames(tf), colnames(target)), "\n")
genes <- rownames(target)
d <- max(abs(rebuilt[genes, ] - target[, sample_cargo]))
cat("max abs difference over 200 random EV cargo:", signif(d, 3), "\n")
