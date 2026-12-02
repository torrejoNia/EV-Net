In this use case, the EV cargo is **RNA**: the transcripts most enriched
in EVs released by MLP29 cells, a mouse liver progenitor cell line,
compared with the cells themselves (Royo et al., 2013, *PLoS One*
8:e68693, Table S3; microarray). These transcripts are scored as the
proteins they encode. The recipient cells are mouse 3T3-L1 fibroblasts
treated for 24 h with EVs from MLP29 cells, compared with a control
prepared in the same way from medium never in contact with cells (Royo
et al., 2021, *Front. Cell Dev. Biol.* 8:613583; bulk RNA-seq, 3 vs 3,
GEO GSE157022).

This use case shows how to use EV RNA-seq (or microarray) data as EV
cargo, and how to check whether the top-ranked EV cargo score through
signalling or through their own gene regulatory links.

**Caveats.** The EV cargo (2013) and the recipient experiment (2020)
come from different EV preparations of the same cell line. The authors
suggest that part of the fibroblast response may be driven by DNA in the
EVs, which EV-Net cannot model. The differential expression analysis was
redone from the count table deposited in GEO, which does not reproduce
the published result (see step 3).

### 0. Load required packages

    # DESeq2 (step 3) is installed from Bioconductor if it is not already installed
    if (!requireNamespace("DESeq2", quietly = TRUE)) {
      if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
      BiocManager::install("DESeq2")
    }

    library(EVNet)
    library(DESeq2)
    library(dplyr)
    library(tibble)
    library(ggplot2)

    cache_dir <- Sys.getenv("EVNET_CACHE", tools::R_user_dir("EVNet", which = "cache"))
    dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
    options(timeout = 3600)
    cached <- function(url, file) {
      path <- file.path(cache_dir, file)
      if (!file.exists(path)) download.file(url, path, mode = "wb", quiet = TRUE)
      path
    }

### 1. EV cargo: transcripts enriched in MLP29 EVs

Table S3 of Royo et al. (2013) lists the top transcripts enriched in
MLP29 EVs (Ingenuity names). The table has 49 rows (its title says top
50), and ANP32B has no fold change in the original table. The file
`MLP29_EV_cargo_TableS3.csv`, distributed with EVNet, contains the table
after removing duplicated rows and Ingenuity annotations, with mouse
gene symbols: `FAM40A` was renamed `Strip1` and `C1orf115` was mapped to
its mouse ortholog `C130074G19Rik`. `PRAMEF13` (a primate-specific
family), `Gm10125`, `Gm9753` and `Ccdc144b` are not in the EV-Net mouse
matrix.

    cargo_table <- read.csv(system.file("extdata", "MLP29_EV_cargo_TableS3.csv", package = "EVNet"))
    MLP29_EV_cargo <- cargo_table %>% filter(in_matrix) %>% pull(mouse_symbol)
    length(MLP29_EV_cargo)

    #> [1] 42

### 2. Recipient cells: counts from GEO

    counts_file <- cached("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE157nnn/GSE157022/suppl/GSE157022_JF_12_A_mRNAseq_ProcessedFile.tsv.gz",
                          "GSE157022_JF_12_A_mRNAseq_ProcessedFile.tsv.gz")
    counts_table <- read.delim(counts_file)
    counts <- as.matrix(counts_table[, -1])
    rownames(counts) <- counts_table$ENTREZ_GENE_ID
    colSums(counts)   # reads assigned per sample

    #>  bg1_1  bg2_1  bg3_1  ex1_1  ex2_1  ex4_1 
    #> 539735 612180 665465 508599 629040 570308

    # Entrez gene IDs to mouse gene symbols (table bundled with EVNet)
    entrez2symbol <- geneinfo_2022 %>% filter(!is.na(entrez_mouse)) %>% distinct(entrez_mouse, symbol_mouse)
    symbols <- entrez2symbol$symbol_mouse[match(rownames(counts), entrez2symbol$entrez_mouse)]

This is the only supplementary file of GEO series GSE157022
(`GSE157022_JF_12_A_mRNAseq_ProcessedFile.tsv.gz`), described as the raw
counts per gene (STAR alignment, Rsubread counting) for the six samples:
`bg1`, `bg2`, `bg3` (control, GSM4751007–GSM4751009) and `ex1`, `ex2`,
`ex4` (EV-treated, GSM4751010–GSM4751012). The paper reports about 30
million reads per sample; this table contains 0.5–0.7 million counts per
sample.

### 3. Differentially expressed genes (DESeq2)

We redid the differential expression analysis from the GEO count table
above, because the published table (Supplementary Table 1 of Royo et
al., 2021) contains only the 45 significant genes, which is not enough
to define the genes expressed in the fibroblasts. Genes with at least 10
counts in at least 3 of the 6 samples are kept; DESeq2 (version 1.52.0,
default settings, design `~ condition`) compares EV-treated (`ex1`,
`ex2`, `ex4`) with control (`bg1`, `bg2`, `bg3`) samples.

    condition <- factor(c("control", "control", "control", "EV", "EV", "EV"), levels = c("control", "EV"))
    expressed <- rowSums(counts >= 10) >= 3
    dds <- DESeqDataSetFromMatrix(counts[expressed, ], data.frame(condition), ~ condition)
    dds <- DESeq(dds, quiet = TRUE)
    DE_table <- as.data.frame(results(dds, contrast = c("condition", "EV", "control"))) %>%
      rownames_to_column("entrez") %>%
      mutate(symbol = entrez2symbol$symbol_mouse[match(entrez, entrez2symbol$entrez_mouse)]) %>%
      arrange(padj)

    DE_genes <- DE_table %>% filter(!is.na(padj), padj < 0.05)
    c(total = nrow(DE_genes), up = sum(DE_genes$log2FoldChange > 0), down = sum(DE_genes$log2FoldChange < 0))

    #> total    up  down 
    #>   534   247   287

    head(DE_genes %>% select(symbol, baseMean, log2FoldChange, padj), 15)

    #>    symbol  baseMean log2FoldChange         padj
    #> 1     Fn1 271.45618     -1.1081630 1.609421e-13
    #> 2    Mdm2 541.21277     -0.9785091 3.881523e-13
    #> 3   Rps18 132.73106     -1.4219253 2.024875e-12
    #> 4   Uba52 107.11153     -1.6512373 1.275399e-11
    #> 5   Rps24 189.31355     -1.1933268 3.755706e-10
    #> 6   Rpl19 159.68191     -1.1058262 1.643933e-09
    #> 7   Gapdh 173.44760     -1.1452052 2.709775e-09
    #> 8   Hspa8 158.50323     -1.2112234 3.201356e-09
    #> 9   Rpl12 125.20797     -1.3018522 3.201356e-09
    #> 10   Fth1 124.40930     -1.3654469 5.313691e-09
    #> 11   Rpl6  91.49893     -1.4870901 5.313691e-09
    #> 12    Vim 127.52416     -1.1605172 6.918082e-09
    #> 13 Rpl23a 187.95595     -1.0633309 6.918082e-09
    #> 14  Rpl32 124.23690     -1.2900454 1.033640e-08
    #> 15   Tpt1 216.96632     -0.9071016 1.930603e-08

This result differs from the published one (45 genes at padj &lt; 0.05,
Supplementary Table 1): only a few genes overlap, and the list is
dominated by downregulated ribosomal protein, housekeeping and
extracellular matrix genes. Several published genes have very low counts
in the GEO table (for example Ptgs2, Dusp6 and Spry2 have 0–3 counts in
every sample), and 15 of the 45 published genes are absent from it. The
GEO table is therefore probably not the table used for the publication.

    published <- c("Cxcl12", "Ifit3", "Dbp", "Shfm1", "Ptgs2", "Serpine1", "Ube2c", "Ctcfl", "Tnc", "Srf",
                   "Dusp6", "Peg10", "Zyx", "Ccnb1", "Spry2", "Ppm1k", "Prc1", "Mical2", "Ifi27", "Foxm1",
                   "Tubb6", "Bub1")   # named genes of Supplementary Table 1 (predicted genes omitted)
    c(published_named = length(published), also_DE_here = sum(published %in% DE_genes$symbol))

    #> published_named    also_DE_here 
    #>              22               3

    c(ribosomal_protein_genes_in_DE = sum(grepl("^Rp[sl]", DE_genes$symbol)))

    #> ribosomal_protein_genes_in_DE 
    #>                            60

### 4. Load the networks and the EV cargo-target matrix

    weighted_networks <- readRDS(cached("https://zenodo.org/records/7074291/files/weighted_networks_nsga2r_final_mouse.rds",
                                        "weighted_networks_nsga2r_final_mouse.rds"))
    lr_sig <- weighted_networks$lr_sig
    gr <- weighted_networks$gr
    EV_cargo_target_matrix <- load_EV_cargo_target_matrix("mouse", cache_dir = cache_dir)

### 5. Gene set of interest, background genes and EV cargo

Background genes are the genes expressed in the 3T3-L1 cells (the genes
tested in step 3) that are in the matrix. The gene set of interest is
the differentially expressed genes (both directions) that are in the
matrix.

    expressed_genes_receiver <- unique(na.omit(symbols[expressed]))
    background_expressed_genes <- intersect(expressed_genes_receiver, rownames(EV_cargo_target_matrix))
    geneset_oi <- intersect(unique(na.omit(DE_genes$symbol)), background_expressed_genes)

    expressed_interactors <- intersect(rownames(EV_cargo_target_matrix), expressed_genes_receiver)
    potential_EV_cargo <- unique(c(lr_sig$from[lr_sig$to %in% expressed_interactors],
                                   gr$from[gr$to %in% expressed_interactors]))
    EV_cargo <- intersect(MLP29_EV_cargo, potential_EV_cargo)

    c(gene_set = length(geneset_oi), background = length(background_expressed_genes),
      ratio = round(length(background_expressed_genes) / length(geneset_oi), 1), EV_cargo = length(EV_cargo))

    #>   gene_set background      ratio   EV_cargo 
    #>        508       5061         10         42

    setdiff(MLP29_EV_cargo, EV_cargo)   # EV cargo without a link to the expressed genes

    #> character(0)

    # Keep the full columns of the EV cargo for step 9, then reduce the matrix
    full_columns <- EV_cargo_target_matrix[, EV_cargo]
    EV_cargo_target_matrix <- EV_cargo_target_matrix[rownames(EV_cargo_target_matrix) %in% expressed_genes_receiver, EV_cargo]
    invisible(gc())

### 6. EV cargo activity analysis, with p-values and network annotation

P-values come from 1,000 random gene sets of the same size drawn from
the background genes.

    EV_cargo_activities <- predict_EV_cargo_activities(geneset = geneset_oi,
                                                       background_expressed_genes = background_expressed_genes,
                                                       EV_cargo_target_matrix = EV_cargo_target_matrix,
                                                       potential_EV_cargo = EV_cargo,
                                                       n_iter = 1000, seed = 1, n_cores = 4,
                                                       annotate = "mouse")
    EV_cargo_activities <- EV_cargo_activities %>% arrange(-aupr_corrected) %>% mutate(rank = row_number())

    EV_cargo_activities %>%
      select(rank, test_EV_cargo, auroc, aupr, aupr_corrected, pval, p_adj, is_transcriptional_regulator, gr_out_degree) %>%
      mutate(across(c(auroc, aupr, aupr_corrected), ~ round(.x, 4)), across(c(pval, p_adj), ~ signif(.x, 2)))

    #> # A tibble: 42 × 9
    #>     rank test_EV_cargo auroc  aupr aupr_corrected  pval p_adj
    #>    <int> <chr>         <dbl> <dbl>          <dbl> <dbl> <dbl>
    #>  1     1 Slc11a1       0.557 0.130         0.0292 0.001 0.01 
    #>  2     2 Actb          0.553 0.124         0.0235 0.001 0.01 
    #>  3     3 Zfp60         0.56  0.121         0.0211 0.001 0.01 
    #>  4     4 Anp32b        0.542 0.117         0.0165 0.001 0.01 
    #>  5     5 Uaca          0.539 0.116         0.0157 0.004 0.021
    #>  6     6 Strip1        0.538 0.116         0.0153 0.002 0.017
    #>  7     7 D5Ertd579e    0.544 0.115         0.0144 0.003 0.021
    #>  8     8 Cplx2         0.533 0.115         0.0142 0.004 0.021
    #>  9     9 Atpaf2        0.533 0.112         0.0119 0.012 0.046
    #> 10    10 Chka          0.530 0.112         0.0119 0.007 0.033
    #> # ℹ 32 more rows
    #> # ℹ 2 more variables: is_transcriptional_regulator <lgl>, gr_out_degree <int>

    c(best_auroc = round(max(EV_cargo_activities$auroc, na.rm = TRUE), 3),
      pval_below_0.05 = sum(EV_cargo_activities$pval < 0.05, na.rm = TRUE),
      p_adj_below_0.05 = sum(EV_cargo_activities$p_adj < 0.05, na.rm = TRUE),
      expected_by_chance = round(0.05 * sum(!is.na(EV_cargo_activities$pval)), 1))

    #>         best_auroc    pval_below_0.05   p_adj_below_0.05 expected_by_chance 
    #>               0.56              20.00              12.00               2.10

### 7. EV cargo activity heatmap

    vis_EV_cargo_aupr <- EV_cargo_activities %>% filter(!is.na(aupr_corrected)) %>%
      column_to_rownames("test_EV_cargo") %>% select(aupr_corrected) %>% arrange(aupr_corrected) %>% as.matrix(ncol = 1)
    print(make_heatmap_ggplot(vis_EV_cargo_aupr, "MLP29 EV cargo", "EV cargo activity",
                              legend_title = "AUPR (corrected)", color = "darkorange") +
            theme(axis.text.x.top = element_blank()))

![](figures/use_case_3-activity-heatmap-1.png)

### 8. Predicted target genes of the top 5 EV cargo

For each of the top 5 EV cargo, the predicted targets within the gene
set of interest (top 250 targets of each EV cargo).

    top5 <- head(EV_cargo_activities$test_EV_cargo, 5)
    active_EV_cargo_target_links_df <- top5 %>%
      lapply(get_weighted_EV_cargo_target_links, geneset = geneset_oi,
             EV_cargo_target_matrix = EV_cargo_target_matrix, n = 250) %>%
      bind_rows() %>% filter(!is.na(weight))
    active_EV_cargo_target_links_df %>% group_by(EV_cargo) %>%
      summarise(n_targets_in_gene_set = n(), targets = paste(head(target, 12), collapse = ", "))

    #> # A tibble: 5 × 3
    #>   EV_cargo n_targets_in_gene_set targets                                        
    #>   <chr>                    <int> <chr>                                          
    #> 1 Actb                        40 Acta2, Actb, Ahnak, Anxa1, App, Atf4, B2m, Brd…
    #> 2 Anp32b                      32 Actb, Ahnak, App, Arid5b, C3, Cav1, Col1a2, Co…
    #> 3 Slc11a1                     45 Ahnak, Ankzf1, Bsg, Cav1, Col6a1, Cxcl12, Eef1…
    #> 4 Uaca                        36 Ahnak, Ankzf1, Arid5b, C3, Cav1, Cnn3, Cxcl12,…
    #> 5 Zfp60                       28 Acsbg2, App, Atf4, B3gnt8, Calm1, Cog5, Col1a1…

    active_EV_cargo_target_links <- prepare_EV_cargo_target_visualization(active_EV_cargo_target_links_df,
                                                                          EV_cargo_target_matrix, cutoff = 0.5)
    order_EV_cargo <- intersect(top5, colnames(active_EV_cargo_target_links)) %>% rev()
    order_targets <- active_EV_cargo_target_links_df$target %>% unique() %>% intersect(rownames(active_EV_cargo_target_links))
    print(make_heatmap_ggplot(t(active_EV_cargo_target_links[order_targets, order_EV_cargo, drop = FALSE]),
                              "Top 5 EV cargo", "Predicted target genes", color = "purple",
                              legend_title = "Regulatory potential"))

![](figures/use_case_3-targets-1.png)

### 9. Do the top EV cargo score through their own regulatory links?

An EV cargo molecule annotated as a transcriptional regulator passes
part of its score directly to its own regulatory targets. To measure
this, the propagation of each of the top 5 EV cargo is recomputed as in
nichenetr (personalised PageRank on the signalling network, damping
factor 0.5, top 1% kept), checked against the matrix, and then
recomputed without the EV cargo’s own regulatory links.

    allgenes <- sort(unique(c(lr_sig$from, lr_sig$to, gr$from, gr$to)))
    id <- setNames(seq_along(allgenes), allgenes)
    signalling <- igraph::graph_from_adjacency_matrix(
      Matrix::sparseMatrix(id[lr_sig$from], id[lr_sig$to], x = lr_sig$weight, dims = rep(length(allgenes), 2)),
      weighted = TRUE, mode = "directed")
    grn <- Matrix::sparseMatrix(id[gr$from], id[gr$to], x = gr$weight, dims = rep(length(allgenes), 2),
                                dimnames = list(allgenes, allgenes))

    propagate <- function(seed) {
      restart <- rep(0, length(allgenes)); restart[id[seed]] <- 1
      scores <- igraph::page_rank(signalling, algo = "prpack", directed = TRUE, damping = 0.5, personalized = restart)$vector
      scores[scores <= quantile(scores, 0.99)] <- 0
      scores
    }

    own_links <- lapply(top5, function(seed) {
      ltf <- propagate(seed)
      full <- as.vector(ltf %*% grn)
      ltf_signalling <- ltf; ltf_signalling[id[seed]] <- 0
      signalling_only <- as.vector(ltf_signalling %*% grn)
      names(full) <- names(signalling_only) <- allgenes
      genes <- rownames(full_columns)
      list(check = max(abs(full[genes] - full_columns[, seed])),
           share_in_gene_set = 1 - sum(signalling_only[geneset_oi]) / sum(full[geneset_oi]),
           signalling_only = signalling_only)
    })
    names(own_links) <- top5
    c(max_difference_from_matrix = max(sapply(own_links, `[[`, "check")))   # should be 0

    #> max_difference_from_matrix 
    #>                          0

    # Re-rank with the signalling-only columns of the top 5
    signalling_matrix <- EV_cargo_target_matrix
    for (seed in top5) signalling_matrix[, seed] <- own_links[[seed]]$signalling_only[rownames(signalling_matrix)]
    rescored <- suppressWarnings(predict_EV_cargo_activities(geneset_oi, background_expressed_genes, signalling_matrix, EV_cargo)) %>%
      arrange(-aupr_corrected) %>% mutate(rank_signalling_only = row_number())

    own_links_table <- tibble(EV_cargo = top5) %>%
      left_join(EV_cargo_activities %>% select(EV_cargo = test_EV_cargo, rank, is_transcriptional_regulator, gr_out_degree,
                                               main_regulatory_source), by = "EV_cargo") %>%
      mutate(share_of_gene_set_score_from_own_links = round(sapply(own_links[EV_cargo], `[[`, "share_in_gene_set"), 3)) %>%
      left_join(rescored %>% select(EV_cargo = test_EV_cargo, rank_signalling_only), by = "EV_cargo")
    own_links_table

    #> # A tibble: 5 × 7
    #>   EV_cargo  rank is_transcriptional_regul…¹ gr_out_degree main_regulatory_source
    #>   <chr>    <int> <lgl>                              <int> <chr>                 
    #> 1 Slc11a1      1 TRUE                                   2 evex_regulation_expre…
    #> 2 Actb         2 TRUE                                  10 evex_regulation_expre…
    #> 3 Zfp60        3 TRUE                                1115 Remap_5               
    #> 4 Anp32b       4 FALSE                                  0 <NA>                  
    #> 5 Uaca         5 FALSE                                  0 <NA>                  
    #> # ℹ abbreviated name: ¹​is_transcriptional_regulator
    #> # ℹ 2 more variables: share_of_gene_set_score_from_own_links <dbl>,
    #> #   rank_signalling_only <int>

### 10. Signalling paths from SLC11A1 to FN1 and S100A4

The predicted targets of the top-ranked EV cargo, SLC11A1, within the
gene set (step 8) include glycolytic enzymes (GAPDH, PGK1, ENO1B) and
genes of the extracellular matrix and fibroblast activation (FN1,
S100A4, COL6A1, VCAN, MMP14, VIM). This agrees with the original study,
which reported reduced metabolic activity in the treated fibroblasts and
chose 3T3-L1 cells because they produce collagen and can mimic a
fibrotic response (Royo et al., 2021). SLC11A1 (also known as NRAMP1) is
a metal ion transporter of the phagosome membrane with a well-known role
in innate immunity, and the original study also reported the induction
of immune-response molecules in the fibroblasts.

As an example, we infer the signalling paths from SLC11A1 to FN1
(fibronectin) and S100A4 (fibroblast-specific protein 1).
`get_EV_cargo_signaling_path()` needs the EV cargo-to-regulator matrix,
loaded with `load_EV_cargo_tf_matrix()`; its rows are restricted to the
genes expressed in the 3T3-L1 cells (plus the EV cargo), so that only
expressed transcriptional regulators are selected.

    EV_cargo_oi <- "Slc11a1"
    targets_oi <- c("Fn1", "S100a4")
    EV_cargo_tf_matrix <- load_EV_cargo_tf_matrix("mouse", cache_dir = cache_dir)
    EV_cargo_tf_matrix <- EV_cargo_tf_matrix[rownames(EV_cargo_tf_matrix) %in% c(expressed_genes_receiver, EV_cargo_oi),
                                             EV_cargo_oi, drop = FALSE]

    active_signaling_network <- get_EV_cargo_signaling_path(EV_cargo_tf_matrix = EV_cargo_tf_matrix,
                                                            EV_cargo_all = EV_cargo_oi, targets_all = targets_oi,
                                                            top_n_regulators = 4, weighted_networks = weighted_networks,
                                                            minmax_scaling = TRUE)
    active_signaling_network$sig %>% select(from, to)   # signalling interactions

    #> # A tibble: 59 × 2
    #>    from  to   
    #>    <chr> <chr>
    #>  1 Atm   Ezh2 
    #>  2 Atm   Hif1a
    #>  3 Atm   Jak2 
    #>  4 Atm   Nfkb1
    #>  5 Atm   Stat3
    #>  6 Egfr  Atm  
    #>  7 Egfr  Hif1a
    #>  8 Egfr  Irak1
    #>  9 Egfr  Jak2 
    #> 10 Egfr  Nfkb1
    #> # ℹ 49 more rows

    active_signaling_network$gr %>% select(from, to)    # gene regulatory interactions

    #> # A tibble: 9 × 2
    #>   from  to    
    #>   <chr> <chr> 
    #> 1 Atm   Fn1   
    #> 2 Atm   S100a4
    #> 3 Hif1a Fn1   
    #> 4 Hif1a S100a4
    #> 5 Nfkb1 Fn1   
    #> 6 Pcgf2 Fn1   
    #> 7 Pcgf2 S100a4
    #> 8 Stat3 Fn1   
    #> 9 Stat3 S100a4

    graph_min_max <- diagrammer_format_signaling_graph(signaling_graph_list = active_signaling_network,
                                                       EV_cargo_all = EV_cargo_oi, targets_all = targets_oi,
                                                       sig_color = "indianred", gr_color = "steelblue")
    DiagrammeR::render_graph(graph_min_max, layout = "tree")

<div class="grViz html-widget html-fill-item" id="htmlwidget-a9fce727b33aee5fcca9" style="width:2100px;height:1500px;"></div>
<script type="application/json" data-for="htmlwidget-a9fce727b33aee5fcca9">{"x":{"diagram":"digraph {\n\ngraph [layout = \"neato\",\n       outputorder = \"edgesfirst\",\n       bgcolor = \"white\"]\n\nnode [fontname = \"Helvetica\",\n      fontsize = \"10\",\n      shape = \"circle\",\n      fixedsize = \"true\",\n      width = \"0.5\",\n      style = \"filled\",\n      fillcolor = \"aliceblue\",\n      color = \"gray70\",\n      fontcolor = \"gray50\"]\n\nedge [fontname = \"Helvetica\",\n     fontsize = \"8\",\n     len = \"1.5\",\n     color = \"gray80\",\n     arrowsize = \"0.5\"]\n\n  \"1\" [label = \"Atm\", style = \"filled\", width = \"0.75\", fillcolor = \"#7F7F7F\", fontcolor = \"white\", pos = \"15.5,9!\"] \n  \"2\" [label = \"Egfr\", style = \"filled\", width = \"0.75\", fillcolor = \"#7F7F7F\", fontcolor = \"white\", pos = \"23.5,4!\"] \n  \"3\" [label = \"Ezh2\", style = \"filled\", width = \"0.75\", fillcolor = \"#7F7F7F\", fontcolor = \"white\", pos = \"28.5,7!\"] \n  \"4\" [label = \"Hif1a\", style = \"filled\", width = \"0.75\", fillcolor = \"#7F7F7F\", fontcolor = \"white\", pos = \"24.5,7!\"] \n  \"5\" [label = \"Ifngr2\", style = \"filled\", width = \"0.75\", fillcolor = \"#7F7F7F\", fontcolor = \"white\", pos = \"14,6!\"] \n  \"6\" [label = \"Il10ra\", style = \"filled\", width = \"0.75\", fillcolor = \"#7F7F7F\", fontcolor = \"white\", pos = \"17,7!\"] \n  \"7\" [label = \"Irak1\", style = \"filled\", width = \"0.75\", fillcolor = \"#7F7F7F\", fontcolor = \"white\", pos = \"22,6!\"] \n  \"8\" [label = \"Jak2\", style = \"filled\", width = \"0.75\", fillcolor = \"#7F7F7F\", fontcolor = \"white\", pos = \"14.5,8!\"] \n  \"9\" [label = \"Nfkb1\", style = \"filled\", width = \"0.75\", fillcolor = \"#7F7F7F\", fontcolor = \"white\", pos = \"18,3!\"] \n  \"10\" [label = \"Pcgf2\", style = \"filled\", width = \"0.75\", fillcolor = \"#7F7F7F\", fontcolor = \"white\", pos = \"26,6!\"] \n  \"11\" [label = \"Slc11a1\", style = \"filled\", width = \"0.75\", fillcolor = \"#CD5C5C\", fontcolor = \"white\", pos = \"13,9!\"] \n  \"12\" [label = \"Stat3\", style = \"filled\", width = \"0.75\", fillcolor = \"#7F7F7F\", fontcolor = \"white\", pos = \"25,2!\"] \n  \"13\" [label = \"Tlr2\", style = \"filled\", width = \"0.75\", fillcolor = \"#7F7F7F\", fontcolor = \"white\", pos = \"19,5!\"] \n  \"14\" [label = \"Fn1\", style = \"filled\", width = \"0.75\", fillcolor = \"#4682B4\", fontcolor = \"white\", pos = \"19,1!\"] \n  \"15\" [label = \"S100a4\", style = \"filled\", width = \"0.75\", fillcolor = \"#4682B4\", fontcolor = \"white\", pos = \"41,1!\"] \n\"1\"->\"3\" [penwidth = \"1.09870211100392\", color = \"indianred\"] \n\"1\"->\"4\" [penwidth = \"1.26688268041677\", color = \"indianred\"] \n\"1\"->\"8\" [penwidth = \"0.84301245548951\", color = \"indianred\"] \n\"1\"->\"9\" [penwidth = \"0.912243106962639\", color = \"indianred\"] \n\"1\"->\"12\" [penwidth = \"0.832939924811014\", color = \"indianred\"] \n\"2\"->\"1\" [penwidth = \"1.13677067141586\", color = \"indianred\"] \n\"2\"->\"4\" [penwidth = \"1.00520653067647\", color = \"indianred\"] \n\"2\"->\"7\" [penwidth = \"0.756696910983089\", color = \"indianred\"] \n\"2\"->\"8\" [penwidth = \"1.4216553316054\", color = \"indianred\"] \n\"2\"->\"9\" [penwidth = \"0.912243106962639\", color = \"indianred\"] \n\"2\"->\"12\" [penwidth = \"1.53163041169546\", color = \"indianred\"] \n\"2\"->\"13\" [penwidth = \"0.999707048928317\", color = \"indianred\"] \n\"3\"->\"9\" [penwidth = \"0.824426805623444\", color = \"indianred\"] \n\"3\"->\"10\" [penwidth = \"0.92550820055876\", color = \"indianred\"] \n\"3\"->\"12\" [penwidth = \"0.943506058122184\", color = \"indianred\"] \n\"4\"->\"2\" [penwidth = \"0.90246758670265\", color = \"indianred\"] \n\"4\"->\"8\" [penwidth = \"0.814278621225898\", color = \"indianred\"] \n\"4\"->\"9\" [penwidth = \"0.978941431928164\", color = \"indianred\"] \n\"4\"->\"10\" [penwidth = \"0.878891104217023\", color = \"indianred\"] \n\"4\"->\"13\" [penwidth = \"0.962535372350777\", color = \"indianred\"] \n\"5\"->\"6\" [penwidth = \"0.823382495345206\", color = \"indianred\"] \n\"5\"->\"8\" [penwidth = \"1.36515001474422\", color = \"indianred\"] \n\"5\"->\"12\" [penwidth = \"0.803765713752835\", color = \"indianred\"] \n\"6\"->\"5\" [penwidth = \"0.825378057867776\", color = \"indianred\"] \n\"6\"->\"7\" [penwidth = \"1.13746704786864\", color = \"indianred\"] \n\"6\"->\"8\" [penwidth = \"0.947713898851727\", color = \"indianred\"] \n\"6\"->\"9\" [penwidth = \"0.873635016929912\", color = \"indianred\"] \n\"6\"->\"12\" [penwidth = \"1.21817816691676\", color = \"indianred\"] \n\"7\"->\"2\" [penwidth = \"0.75\", color = \"indianred\"] \n\"7\"->\"6\" [penwidth = \"0.94289670527227\", color = \"indianred\"] \n\"7\"->\"9\" [penwidth = \"1.21090717846205\", color = \"indianred\"] \n\"7\"->\"12\" [penwidth = \"1.57556264121296\", color = \"indianred\"] \n\"7\"->\"13\" [penwidth = \"1.27343766419763\", color = \"indianred\"] \n\"8\"->\"2\" [penwidth = \"1.20138831919346\", color = \"indianred\"] \n\"8\"->\"3\" [penwidth = \"1.28994514041649\", color = \"indianred\"] \n\"8\"->\"4\" [penwidth = \"0.803695287510119\", color = \"indianred\"] \n\"8\"->\"5\" [penwidth = \"1.41615807809125\", color = \"indianred\"] \n\"8\"->\"6\" [penwidth = \"1.05372424541662\", color = \"indianred\"] \n\"8\"->\"9\" [penwidth = \"1.09467723463781\", color = \"indianred\"] \n\"8\"->\"12\" [penwidth = \"1.75\", color = \"indianred\"] \n\"9\"->\"2\" [penwidth = \"0.901263506656972\", color = \"indianred\"] \n\"9\"->\"12\" [penwidth = \"1.18916779572254\", color = \"indianred\"] \n\"9\"->\"13\" [penwidth = \"0.969344615820172\", color = \"indianred\"] \n\"10\"->\"3\" [penwidth = \"0.900857165019689\", color = \"indianred\"] \n\"10\"->\"4\" [penwidth = \"0.860836164095326\", color = \"indianred\"] \n\"11\"->\"4\" [penwidth = \"0.803695287510119\", color = \"indianred\"] \n\"11\"->\"5\" [penwidth = \"0.823584545810063\", color = \"indianred\"] \n\"11\"->\"6\" [penwidth = \"0.821622127657308\", color = \"indianred\"] \n\"11\"->\"10\" [penwidth = \"0.757807306630029\", color = \"indianred\"] \n\"11\"->\"13\" [penwidth = \"0.82413600095102\", color = \"indianred\"] \n\"12\"->\"2\" [penwidth = \"1.17978525733097\", color = \"indianred\"] \n\"12\"->\"3\" [penwidth = \"0.945416825439412\", color = \"indianred\"] \n\"12\"->\"4\" [penwidth = \"1.26419453996259\", color = \"indianred\"] \n\"12\"->\"5\" [penwidth = \"0.825378057867776\", color = \"indianred\"] \n\"12\"->\"9\" [penwidth = \"1.18362357107297\", color = \"indianred\"] \n\"13\"->\"2\" [penwidth = \"0.929144309886637\", color = \"indianred\"] \n\"13\"->\"7\" [penwidth = \"1.31229737780973\", color = \"indianred\"] \n\"13\"->\"9\" [penwidth = \"0.983379007589316\", color = \"indianred\"] \n\"13\"->\"12\" [penwidth = \"0.827521646256592\", color = \"indianred\"] \n\"1\"->\"14\" [penwidth = \"0.75\", color = \"steelblue\"] \n\"1\"->\"15\" [penwidth = \"1.3897597947541\", color = \"steelblue\"] \n\"4\"->\"14\" [penwidth = \"1.75\", color = \"steelblue\"] \n\"4\"->\"15\" [penwidth = \"1.5868713638134\", color = \"steelblue\"] \n\"9\"->\"14\" [penwidth = \"1.44720867811619\", color = \"steelblue\"] \n\"10\"->\"14\" [penwidth = \"0.845081762820558\", color = \"steelblue\"] \n\"10\"->\"15\" [penwidth = \"0.843922746546068\", color = \"steelblue\"] \n\"12\"->\"14\" [penwidth = \"1.11248581845705\", color = \"steelblue\"] \n\"12\"->\"15\" [penwidth = \"1.27414238874031\", color = \"steelblue\"] \n}","config":{"engine":"dot","options":null}},"evals":[],"jsHooks":[]}</script>

The predicted paths run from SLC11A1 through innate immune and cytokine signalling
components (TLR2, IFNGR2, IL10RA, IRAK1, JAK2 and EGFR) to the transcriptional
regulators STAT3, NF-κB (NFKB1), HIF1A, ATM and PCGF2, which regulate FN1 and S100A4.

### 11. Summary

-   EV cargo scored: 42 of the 46 unique transcripts of Table S3; gene
    set of interest: 508 genes; background: 5061 expressed genes.
-   Highest AUROC: 0.56 (0.5 = random). Top-ranked EV cargo: Slc11a1
    (AUROC 0.557, adjusted p = 0.01).
-   EV cargo with p &lt; 0.05: 20 (about 2.1 expected by chance); with
    adjusted p &lt; 0.05: 12.
-   The AUROC values are close to random. With a large gene set made
    largely of ribosomal protein, housekeeping and extracellular matrix
    genes, which are well connected in the networks, many EV cargo can
    pass the random gene set test; the p-values therefore mainly
    describe the gene set, and the ranking should be read together with
    the AUROC (see “How EV-Net works”).
-   The top-ranked EV cargo do not depend on their own regulatory links
    (step 9).
-   The gene set comes from the GEO count table, which does not
    reproduce the published differential expression; the results should
    be interpreted with this in mind.
