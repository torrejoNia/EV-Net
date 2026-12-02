# Builds data/EV_cargo_annotation_mouse.rda and data/EV_cargo_annotation_human.rda:
# for every EV cargo (column) of the EV cargo-target matrices, its role and connectivity
# in the NicheNet v2 networks and the evidence behind its gene regulatory links.
#
# Run from the root of the repository: Rscript data-raw/EV_cargo_annotation.R
# Input networks (NicheNet v2, Zenodo 7074291) are downloaded once into the EVNet cache
# folder, or into the folder given in the environment variable EVNET_CACHE.

library(dplyr)
cache_dir <- Sys.getenv("EVNET_CACHE", tools::R_user_dir("EVNet", which = "cache"))
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
options(timeout = 3600)
cached <- function(file) {
  path <- file.path(cache_dir, file)
  if (!file.exists(path))
    utils::download.file(paste0("https://zenodo.org/records/7074291/files/", file), path, mode = "wb", quiet = TRUE)
  readRDS(path)
}
load("data/annotation_data_sources.rda")
load("data/ncitations.rda")

files <- list(
  mouse = c(lr = "lr_network_mouse_21122021.rds", weighted = "weighted_networks_nsga2r_final_mouse.rds",
            gr = "gr_network_mouse_21122021.rds"),
  human = c(lr = "lr_network_human_21122021.rds", weighted = "weighted_networks_nsga2r_final.rds",
            gr = "gr_network_human_21122021.rds"))

for (organism in names(files)) {
  lr_network <- cached(files[[organism]][["lr"]])
  weighted_networks <- cached(files[[organism]][["weighted"]])
  lr_sig <- weighted_networks$lr_sig; gr <- weighted_networks$gr
  # Seeds of the EV cargo-target matrix, as in the build vignettes
  EV_cargo <- unique(c(lr_sig$from, lr_sig$to, gr$from))

  degree <- function(x, col) { d <- table(x[[col]]); v <- as.integer(d[EV_cargo]); v[is.na(v)] <- 0L; v }
  annotation <- tibble(
    EV_cargo = EV_cargo,
    is_ligand = EV_cargo %in% lr_network$from,
    is_receptor = EV_cargo %in% lr_network$to,
    is_transcriptional_regulator = EV_cargo %in% gr$from,
    lr_sig_out_degree = degree(lr_sig, "from"),
    lr_sig_in_degree = degree(lr_sig, "to"),
    gr_out_degree = degree(gr, "from"))
  rm(weighted_networks, lr_sig, gr); invisible(gc())

  # Evidence behind the gene regulatory links of each EV cargo (source-level network)
  gr_network <- cached(files[[organism]][["gr"]]) %>% distinct(from, to, source) %>% filter(from %in% EV_cargo)
  evidence <- gr_network %>%
    left_join(annotation_data_sources %>% select(source, type_db), by = "source") %>%
    group_by(from) %>%
    summarise(n_regulatory_sources = n_distinct(source),
              regulatory_evidence = paste(sort(unique(type_db)), collapse = "; "),
              .groups = "drop")
  main_source <- gr_network %>%
    count(from, source, name = "n_targets_source") %>%
    group_by(from) %>% slice_max(n_targets_source, n = 1, with_ties = FALSE) %>% ungroup() %>%
    left_join(gr_network %>% distinct(from, to) %>% count(from, name = "n_targets"), by = "from") %>%
    transmute(from, main_regulatory_source = source, main_source_fraction = n_targets_source / n_targets)
  rm(gr_network); invisible(gc())

  symbol_col <- if (organism == "mouse") "symbol_mouse" else "symbol"
  citations <- ncitations %>% filter(!is.na(.data[[symbol_col]])) %>%
    group_by(symbol = .data[[symbol_col]]) %>% summarise(ncitations = max(ncitations), .groups = "drop")

  annotation <- annotation %>%
    left_join(evidence, by = c("EV_cargo" = "from")) %>%
    left_join(main_source, by = c("EV_cargo" = "from")) %>%
    left_join(citations, by = c("EV_cargo" = "symbol")) %>%
    mutate(n_regulatory_sources = coalesce(n_regulatory_sources, 0L)) %>%
    arrange(EV_cargo)

  object_name <- paste0("EV_cargo_annotation_", organism)
  assign(object_name, annotation)
  save(list = object_name, file = file.path("data", paste0(object_name, ".rda")), compress = "xz")
  cat(object_name, ":", nrow(annotation), "EV cargo\n")
}
