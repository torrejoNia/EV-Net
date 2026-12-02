In this use case, the EV cargo is the **proteins enriched in EVs from M1
(LPS-activated) macrophages** compared with EVs from unstimulated (M0)
macrophages, measured in mouse bone marrow-derived macrophages (Liu et
al., 2023, *J. Nanobiotechnology* 21:352, Additional file 4: Table S3;
proteomics, 3 biological replicates). The recipient cells are human MV3
melanoma cells treated for 24 h with EVs from M1 or M0 macrophages
derived from the human THP-1 cell line (Mäki-Mantila et al., 2026, *Cell
Commun. Signal.* 24:10; bulk RNA-seq, 3 vs 3, GEO GSE305018). The
authors report that M1 EVs carry TNFα and IL-1β, activate NF-κB in MV3
cells and induce inflammatory genes such as CXCL8, IL32, CXCL1 and IL1B,
and that a TLR4 inhibitor reversed the induction of IL1B, whereas TNF
receptor and CXCR antagonists had no effect.

This use case shows how to use EV cargo measured in one species with
recipient data from another, by converting gene symbols to their
one-to-one orthologs, and how to follow the signalling path from an EV
cargo molecule to its target genes.

**Caveats.**

-   **Different species and EV preparations.** The EV cargo was measured
    in EVs from mouse primary macrophages, whereas the recipient cells
    were treated with EVs from human THP-1-derived macrophages, isolated
    with different protocols. The EV cargo list is therefore a proxy for
    the cargo of the EVs used in the recipient experiment.
-   **Matched design.** Both comparisons are made against M0: the EV
    cargo are the proteins enriched in M1 EVs relative to M0 EVs, and
    the gene set of interest is the genes that change in cells treated
    with M1 EVs relative to cells treated with M0 EVs.
-   **LPS.** In both studies, M1 macrophages were stimulated with LPS,
    so the EV preparations may carry LPS, which acts on TLR4. EV-Net
    cannot model LPS or other non-protein cargo; this matters when
    interpreting the TLR4 inhibitor result.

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

### 1. EV cargo: M1 macrophage EV signature proteins (mouse), converted to human

Table S3 of Liu et al. (2023) lists the 73 signature proteins of M1 EVs:
proteins at least 1.5-fold more abundant in M1 EVs than in M0 EVs, with
P &lt; 0.05. The file `M1_macrophage_EV_cargo_TableS3.csv`, distributed
with EVNet, contains this table (accession, mouse gene symbol, log2 fold
change, p-value and protein name; CC BY 4.0). The mouse gene symbols are
converted to their human one-to-one orthologs with
`convert_mouse_to_human_symbols()`.

    cargo_table <- read.csv(system.file("extdata", "M1_macrophage_EV_cargo_TableS3.csv", package = "EVNet"))
    nrow(cargo_table)

    #> [1] 73

    cargo_table$human_symbol <- unname(convert_mouse_to_human_symbols(cargo_table$mouse_symbol))
    cargo_table %>% filter(is.na(human_symbol)) %>% select(mouse_symbol, protein)   # no one-to-one human ortholog

    #>   mouse_symbol                                                     protein
    #> 1         Saa3                                   Serum amyloid A-3 protein
    #> 2      Lilrb4a Leukocyte immunoglobulin-like receptor subfamily B member 4
    #> 3        H2-K1     H-2 class I histocompatibility antigen, K-B alpha chain

    M1_EV_cargo <- unique(na.omit(cargo_table$human_symbol))
    length(M1_EV_cargo)

    #> [1] 69

Saa3, Lilrb4a and H2-K1 (a mouse MHC class I gene) have no one-to-one
human ortholog in the ortholog table and are not scored. Irgm1 and Irgm2
both correspond to human IRGM, so 69 human EV cargo remain.

### 2. Recipient cells: counts from GEO

The supplementary file of GEO series GSE305018 contains the read counts
per RefSeq transcript (STAR alignment to hg38, counting with HOMER) for
12 samples: untreated MV3 cells and MV3 cells treated with M0, M1 or M2
EVs, 3 replicates each. Transcripts are mapped to gene symbols with the
RefSeq annotation of the UCSC Genome Browser (hg38 `refGene` table),
which also gives the transcript lengths needed to compute transcripts
per million (TPM).

    counts_file <- cached("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE305nnn/GSE305018/suppl/GSE305018_rawCounts.MV3_RNAseq.txt.gz",
                          "GSE305018_rawCounts.MV3_RNAseq.txt.gz")
    counts_table <- read.delim(counts_file, check.names = FALSE)
    colnames(counts_table)

    #>  [1] "Transcript"           "MV3_RNAseq_ctrl_rep1" "MV3_RNAseq_ctrl_rep2"
    #>  [4] "MV3_RNAseq_ctrl_rep3" "MV_RNAseq_M0EV_rep1"  "MV3_RNAseq_M0EV_rep2"
    #>  [7] "MV3_RNAseq_M0EV_rep3" "MV3_RNAseq_M1EV_rep1" "MV3_RNAseq_M1EV_rep2"
    #> [10] "MV3_RNAseq_M1EV_rep3" "MV3_RNAseq_M2EV_rep1" "MV3_RNAseq_M2EV_rep2"
    #> [13] "MV3_RNAseq_M2EV_rep3"

    refgene <- read.delim(cached("https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/refGene.txt.gz",
                                 "refGene_hg38.txt.gz"), header = FALSE)
    exon_length <- function(starts, ends) sum(as.numeric(strsplit(ends, ",")[[1]]) - as.numeric(strsplit(starts, ",")[[1]]))
    transcripts <- refgene %>%
      transmute(transcript = V2, symbol = V13, length = mapply(exon_length, V10, V11)) %>%
      group_by(transcript) %>%                    # a few transcripts map to several loci
      summarise(symbol = dplyr::first(symbol), length = median(length), .groups = "drop")

    counts_table <- inner_join(counts_table %>% rename(transcript = Transcript), transcripts, by = "transcript")
    counts <- round(as.matrix(counts_table[, 2:13]))   # HOMER counts can be fractional
    rownames(counts) <- counts_table$transcript
    group <- sub(".*_(ctrl|M0EV|M1EV|M2EV)_.*", "\\1", colnames(counts))
    table(group)

    #> group
    #> ctrl M0EV M1EV M2EV 
    #>    3    3    3    3

    round(colSums(counts) / 1e6, 1)   # million reads per sample

    #> MV3_RNAseq_ctrl_rep1 MV3_RNAseq_ctrl_rep2 MV3_RNAseq_ctrl_rep3 
    #>                 31.8                 31.0                 35.9 
    #>  MV_RNAseq_M0EV_rep1 MV3_RNAseq_M0EV_rep2 MV3_RNAseq_M0EV_rep3 
    #>                 39.2                 32.2                 36.2 
    #> MV3_RNAseq_M1EV_rep1 MV3_RNAseq_M1EV_rep2 MV3_RNAseq_M1EV_rep3 
    #>                 30.9                 35.0                 32.4 
    #> MV3_RNAseq_M2EV_rep1 MV3_RNAseq_M2EV_rep2 MV3_RNAseq_M2EV_rep3 
    #>                 32.5                 45.9                 42.0

    tpm <- counts / (counts_table$length / 1000)
    tpm <- t(t(tpm) / colSums(tpm)) * 1e6
    gene_tpm <- rowsum(tpm, counts_table$symbol)   # TPM per gene: sum of its transcripts

### 3. Differentially expressed genes (DESeq2), as in the original study

As in Mäki-Mantila et al., DESeq2 is run on the transcript counts,
comparing MV3 cells treated with M1 EVs with cells treated with M0 EVs;
transcripts with adjusted p &lt; 0.01, |log2 fold change| &gt; 0.5 and
TPM &gt; 2 (mean of either group) are differentially expressed.
Transcripts with at least 10 counts in at least 3 of the 6 samples are
tested.

    keep <- group %in% c("M0EV", "M1EV")
    dds <- DESeqDataSetFromMatrix(counts[, keep], data.frame(group = factor(group[keep], levels = c("M0EV", "M1EV"))), ~ group)
    dds <- dds[rowSums(counts(dds) >= 10) >= 3, ]
    dds <- DESeq(dds, quiet = TRUE)
    DE_table <- as.data.frame(results(dds, contrast = c("group", "M1EV", "M0EV"))) %>%
      rownames_to_column("transcript") %>%
      left_join(transcripts %>% select(transcript, symbol), by = "transcript") %>%
      mutate(tpm_M0 = rowMeans(tpm[transcript, group == "M0EV"]),
             tpm_M1 = rowMeans(tpm[transcript, group == "M1EV"])) %>%
      arrange(padj)

    DE_transcripts <- DE_table %>% filter(!is.na(padj), padj < 0.01, abs(log2FoldChange) > 0.5, pmax(tpm_M0, tpm_M1) > 2)
    c(transcripts = nrow(DE_transcripts),
      genes_up = n_distinct(DE_transcripts$symbol[DE_transcripts$log2FoldChange > 0]),
      genes_down = n_distinct(DE_transcripts$symbol[DE_transcripts$log2FoldChange < 0]))

    #> transcripts    genes_up  genes_down 
    #>         663         139         104

The original study reports 138 upregulated and 102 downregulated genes.
The fold changes of the genes in its Table 1 are also reproduced:

    published <- tibble(symbol = c("CXCL8", "IL32", "CXCL1", "CXCL5", "IL1B"),
                        log2FC_published = c(5.16, 4.30, 3.77, 3.36, 3.19))
    DE_transcripts %>% group_by(symbol) %>% slice_min(padj, n = 1, with_ties = FALSE) %>% ungroup() %>%
      select(symbol, log2FoldChange, padj) %>% inner_join(published, by = "symbol") %>%
      mutate(log2FoldChange = round(log2FoldChange, 2))

    #> # A tibble: 5 × 4
    #>   symbol log2FoldChange      padj log2FC_published
    #>   <chr>           <dbl>     <dbl>            <dbl>
    #> 1 CXCL1            3.77 0                     3.77
    #> 2 CXCL5            3.36 0                     3.36
    #> 3 CXCL8            5.25 1.04e-230             5.16
    #> 4 IL1B             3.2  4.93e-103             3.19
    #> 5 IL32             4.23 1.07e- 83             4.3

### 4. Load the networks and the EV cargo-target matrix (human)

The human matrix needs about 6.6 GB of RAM once loaded (see the README).

    weighted_networks <- readRDS(cached("https://zenodo.org/records/7074291/files/weighted_networks_nsga2r_final.rds",
                                        "weighted_networks_nsga2r_final.rds"))
    lr_sig <- weighted_networks$lr_sig
    gr <- weighted_networks$gr
    EV_cargo_target_matrix <- load_EV_cargo_target_matrix("human", cache_dir = cache_dir)

### 5. Gene set of interest, background genes and EV cargo

Genes are considered expressed in MV3 cells if their TPM is above 2
(mean of the M0 EV or M1 EV group), the expression cutoff of the
original study. The background genes are the expressed genes that are in
the matrix; the gene set of interest is the differentially expressed
genes (both directions) that are in the matrix.

    expressed_genes_receiver <- rownames(gene_tpm)[pmax(rowMeans(gene_tpm[, group == "M0EV"]),
                                                        rowMeans(gene_tpm[, group == "M1EV"])) > 2]
    background_expressed_genes <- intersect(expressed_genes_receiver, rownames(EV_cargo_target_matrix))
    geneset_oi <- intersect(unique(DE_transcripts$symbol), background_expressed_genes)

    expressed_interactors <- intersect(rownames(EV_cargo_target_matrix), expressed_genes_receiver)
    potential_EV_cargo <- unique(c(lr_sig$from[lr_sig$to %in% expressed_interactors],
                                   gr$from[gr$to %in% expressed_interactors]))
    EV_cargo <- intersect(M1_EV_cargo, potential_EV_cargo)

    c(gene_set = length(geneset_oi), background = length(background_expressed_genes),
      ratio = round(length(background_expressed_genes) / length(geneset_oi), 1), EV_cargo = length(EV_cargo))

    #>   gene_set background      ratio   EV_cargo 
    #>      241.0    11428.0       47.4       69.0

    setdiff(M1_EV_cargo, EV_cargo)   # EV cargo without a link to the expressed genes

    #> character(0)

    # Keep the full columns of the EV cargo for step 10, then reduce the matrix
    full_columns <- EV_cargo_target_matrix[, EV_cargo]
    EV_cargo_target_matrix <- EV_cargo_target_matrix[rownames(EV_cargo_target_matrix) %in% expressed_genes_receiver, EV_cargo]
    invisible(gc())

### 6. EV cargo activity analysis, with network annotation

    EV_cargo_activities <- predict_EV_cargo_activities(geneset = geneset_oi,
                                                       background_expressed_genes = background_expressed_genes,
                                                       EV_cargo_target_matrix = EV_cargo_target_matrix,
                                                       potential_EV_cargo = EV_cargo,
                                                       annotate = "human")
    EV_cargo_activities <- EV_cargo_activities %>% arrange(-aupr_corrected) %>% mutate(rank = row_number())

    EV_cargo_activities %>%
      select(rank, test_EV_cargo, auroc, aupr, aupr_corrected, is_ligand, is_receptor, is_transcriptional_regulator, gr_out_degree) %>%
      mutate(across(c(auroc, aupr, aupr_corrected), ~ round(.x, 3)))

    #> # A tibble: 69 × 9
    #>     rank test_EV_cargo auroc  aupr aupr_corrected is_ligand is_receptor
    #>    <int> <chr>         <dbl> <dbl>          <dbl> <lgl>     <lgl>      
    #>  1     1 ICAM1         0.729 0.134          0.113 TRUE      TRUE       
    #>  2     2 TLR2          0.718 0.128          0.107 FALSE     TRUE       
    #>  3     3 CD40          0.741 0.126          0.105 TRUE      TRUE       
    #>  4     4 WAS           0.726 0.111          0.09  FALSE     FALSE      
    #>  5     5 CD14          0.693 0.106          0.085 TRUE      FALSE      
    #>  6     6 CXCL10        0.7   0.102          0.081 TRUE      FALSE      
    #>  7     7 ITGA5         0.75  0.101          0.08  FALSE     TRUE       
    #>  8     8 TNFAIP3       0.722 0.101          0.08  FALSE     FALSE      
    #>  9     9 CD69          0.694 0.097          0.076 FALSE     TRUE       
    #> 10    10 SRGAP2        0.752 0.097          0.076 FALSE     FALSE      
    #> # ℹ 59 more rows
    #> # ℹ 2 more variables: is_transcriptional_regulator <lgl>, gr_out_degree <int>

    summary(EV_cargo_activities$auroc)

    #>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    #>  0.4907  0.6440  0.6812  0.6693  0.7059  0.7524

The highest AUROC is above 0.6, so EV-Net does not recommend the random
gene set test; p-values can still be added with `n_iter = 1000` (see
“How EV-Net works”). Almost all EV cargo have an AUROC above 0.6: the
gene set is dominated by inflammatory and NF-κB target genes, which are
reached by many well-connected inflammatory proteins in the networks.
The ranking of the EV cargo (corrected AUPR) is therefore more
informative than the AUROC values themselves.

### 7. EV cargo activity heatmap

    vis_EV_cargo_aupr <- EV_cargo_activities %>% head(20) %>%
      column_to_rownames("test_EV_cargo") %>% select(aupr_corrected) %>% arrange(aupr_corrected) %>% as.matrix(ncol = 1)
    print(make_heatmap_ggplot(vis_EV_cargo_aupr, "M1 macrophage EV cargo (top 20)", "EV cargo activity",
                              legend_title = "AUPR (corrected)", color = "darkorange") +
            scale_fill_gradient(low = "whitesmoke", high = "darkorange", n.breaks = 3) +
            theme(axis.text.x.top = element_blank()))

![](figures/use_case_4-activity-heatmap-1.png)

### 8. Predicted target genes of the top 5 EV cargo

For each of the top 5 EV cargo, the predicted targets within the gene
set of interest (top 250 targets of each EV cargo).

    top5 <- head(EV_cargo_activities$test_EV_cargo, 5)
    active_EV_cargo_target_links_df <- top5 %>%
      lapply(get_weighted_EV_cargo_target_links, geneset = geneset_oi,
             EV_cargo_target_matrix = EV_cargo_target_matrix, n = 250) %>%
      bind_rows() %>% filter(!is.na(weight))
    active_EV_cargo_target_links_df %>% group_by(EV_cargo) %>% arrange(-weight, .by_group = TRUE) %>%
      summarise(n_targets_in_gene_set = n(), top_targets = paste(head(target, 10), collapse = ", "))

    #> # A tibble: 5 × 3
    #>   EV_cargo n_targets_in_gene_set top_targets                                    
    #>   <chr>                    <int> <chr>                                          
    #> 1 CD14                        46 IL1B, CXCL8, IL6, ICAM1, NFKB1, IFIT1, THBS1, …
    #> 2 CD40                        54 CXCL8, GBP1, IL32, TFPI2, IER3, TNFAIP2, TNIP1…
    #> 3 ICAM1                       52 IL6, IL1B, CXCL3, ICAM1, CDKN1A, CXCL8, TNFAIP…
    #> 4 TLR2                        49 IL6, IL1B, CXCL8, ICAM1, CDKN1A, NFKBIA, NFKB1…
    #> 5 WAS                         44 CDKN1A, ICAM1, IL6, CXCL8, IER3, SERPINE1, BIR…

    active_EV_cargo_target_links <- prepare_EV_cargo_target_visualization(active_EV_cargo_target_links_df,
                                                                          EV_cargo_target_matrix, cutoff = 0.5)
    order_EV_cargo <- intersect(top5, colnames(active_EV_cargo_target_links)) %>% rev()
    order_targets <- active_EV_cargo_target_links_df %>% arrange(-weight) %>% pull(target) %>% unique() %>%
      intersect(rownames(active_EV_cargo_target_links)) %>% head(60)
    print(make_heatmap_ggplot(t(active_EV_cargo_target_links[order_targets, order_EV_cargo, drop = FALSE]),
                              "Top 5 EV cargo", "Predicted target genes (top 60)", color = "purple",
                              legend_title = "Regulatory potential"))

![](figures/use_case_4-targets-1.png)

WAS, the fourth EV cargo, is not shown: its regulatory potential scores
are much lower than those of the other top EV cargo (at most 0.006) and
fall below the display cutoff of
`prepare_EV_cargo_target_visualization()` (`cutoff = 0.5`). Its rank
reflects how its scores order the genes, not their size. The scores of
CD40 are the highest because most of them come from its own regulatory
links (see step 10).

### 9. Signalling path from CD14 to IL1B and CXCL8

CD14 is the co-receptor that presents LPS to TLR4. To follow how an EV
cargo molecule is predicted to reach its targets,
`get_EV_cargo_signaling_path()` needs the EV cargo-to-regulator matrix,
loaded with `load_EV_cargo_tf_matrix()` (75 MB for human). Its rows are
restricted to the genes expressed in the recipient cells (plus the EV
cargo), so that only expressed transcriptional regulators are selected.

    EV_cargo_oi <- "CD14"
    targets_oi <- c("IL1B", "CXCL8")
    EV_cargo_tf_matrix <- load_EV_cargo_tf_matrix("human", cache_dir = cache_dir)
    EV_cargo_tf_matrix <- EV_cargo_tf_matrix[rownames(EV_cargo_tf_matrix) %in% c(expressed_genes_receiver, EV_cargo_oi),
                                             EV_cargo_oi, drop = FALSE]

    active_signaling_network <- get_EV_cargo_signaling_path(EV_cargo_tf_matrix = EV_cargo_tf_matrix,
                                                            EV_cargo_all = EV_cargo_oi, targets_all = targets_oi,
                                                            top_n_regulators = 4, weighted_networks = weighted_networks,
                                                            minmax_scaling = TRUE)
    active_signaling_network$sig %>% select(from, to)   # signalling interactions

    #> # A tibble: 17 × 2
    #>    from  to   
    #>    <chr> <chr>
    #>  1 CD14  IKBKB
    #>  2 CD14  LY96 
    #>  3 CD14  MYD88
    #>  4 CD14  NFKB1
    #>  5 CD14  TLR4 
    #>  6 IKBKB NFKB1
    #>  7 LY96  IKBKB
    #>  8 LY96  MYD88
    #>  9 LY96  NFKB1
    #> 10 MYD88 IKBKB
    #> 11 MYD88 NFKB1
    #> 12 NFKB1 IKBKB
    #> 13 NFKB1 LY96 
    #> 14 TLR4  IKBKB
    #> 15 TLR4  LY96 
    #> 16 TLR4  MYD88
    #> 17 TLR4  NFKB1

    active_signaling_network$gr %>% select(from, to)    # gene regulatory interactions

    #> # A tibble: 9 × 2
    #>   from  to   
    #>   <chr> <chr>
    #> 1 CD14  CXCL8
    #> 2 CD14  IL1B 
    #> 3 IKBKB CXCL8
    #> 4 LY96  CXCL8
    #> 5 LY96  IL1B 
    #> 6 MYD88 CXCL8
    #> 7 MYD88 IL1B 
    #> 8 NFKB1 CXCL8
    #> 9 NFKB1 IL1B

    graph_min_max <- diagrammer_format_signaling_graph(signaling_graph_list = active_signaling_network,
                                                       EV_cargo_all = EV_cargo_oi, targets_all = targets_oi,
                                                       sig_color = "indianred", gr_color = "steelblue")
    DiagrammeR::render_graph(graph_min_max, layout = "tree")

<div class="grViz html-widget html-fill-item" id="htmlwidget-bd0cc992b604fc60fc16" style="width:2100px;height:1500px;"></div>
<script type="application/json" data-for="htmlwidget-bd0cc992b604fc60fc16">{"x":{"diagram":"digraph {\n\ngraph [layout = \"neato\",\n       outputorder = \"edgesfirst\",\n       bgcolor = \"white\"]\n\nnode [fontname = \"Helvetica\",\n      fontsize = \"10\",\n      shape = \"circle\",\n      fixedsize = \"true\",\n      width = \"0.5\",\n      style = \"filled\",\n      fillcolor = \"aliceblue\",\n      color = \"gray70\",\n      fontcolor = \"gray50\"]\n\nedge [fontname = \"Helvetica\",\n     fontsize = \"8\",\n     len = \"1.5\",\n     color = \"gray80\",\n     arrowsize = \"0.5\"]\n\n  \"1\" [label = \"CD14\", style = \"filled\", width = \"0.75\", fillcolor = \"#CD5C5C\", fontcolor = \"white\", pos = \"0,7!\"] \n  \"2\" [label = \"IKBKB\", style = \"filled\", width = \"0.75\", fillcolor = \"#7F7F7F\", fontcolor = \"white\", pos = \"6,3!\"] \n  \"3\" [label = \"LY96\", style = \"filled\", width = \"0.75\", fillcolor = \"#7F7F7F\", fontcolor = \"white\", pos = \"8,5!\"] \n  \"4\" [label = \"MYD88\", style = \"filled\", width = \"0.75\", fillcolor = \"#7F7F7F\", fontcolor = \"white\", pos = \"9.5,4!\"] \n  \"5\" [label = \"NFKB1\", style = \"filled\", width = \"0.75\", fillcolor = \"#7F7F7F\", fontcolor = \"white\", pos = \"8.5,2!\"] \n  \"6\" [label = \"TLR4\", style = \"filled\", width = \"0.75\", fillcolor = \"#7F7F7F\", fontcolor = \"white\", pos = \"8,6!\"] \n  \"7\" [label = \"CXCL8\", style = \"filled\", width = \"0.75\", fillcolor = \"#4682B4\", fontcolor = \"white\", pos = \"6.5,1!\"] \n  \"8\" [label = \"IL1B\", style = \"filled\", width = \"0.75\", fillcolor = \"#4682B4\", fontcolor = \"white\", pos = \"11.5,1!\"] \n\"1\"->\"2\" [penwidth = \"0.919776303958332\", color = \"indianred\"] \n\"1\"->\"3\" [penwidth = \"1.34968294264248\", color = \"indianred\"] \n\"1\"->\"4\" [penwidth = \"1.16493131575024\", color = \"indianred\"] \n\"1\"->\"5\" [penwidth = \"0.75\", color = \"indianred\"] \n\"1\"->\"6\" [penwidth = \"1.41891780356219\", color = \"indianred\"] \n\"2\"->\"5\" [penwidth = \"1.75\", color = \"indianred\"] \n\"3\"->\"2\" [penwidth = \"1.19278285708626\", color = \"indianred\"] \n\"3\"->\"4\" [penwidth = \"1.21880792863887\", color = \"indianred\"] \n\"3\"->\"5\" [penwidth = \"0.75\", color = \"indianred\"] \n\"4\"->\"2\" [penwidth = \"1.17204385877774\", color = \"indianred\"] \n\"4\"->\"5\" [penwidth = \"0.922953005175306\", color = \"indianred\"] \n\"5\"->\"2\" [penwidth = \"1.24723134325453\", color = \"indianred\"] \n\"5\"->\"3\" [penwidth = \"0.762905957105144\", color = \"indianred\"] \n\"6\"->\"2\" [penwidth = \"1.19278285708626\", color = \"indianred\"] \n\"6\"->\"3\" [penwidth = \"1.3597672934954\", color = \"indianred\"] \n\"6\"->\"4\" [penwidth = \"1.55045692710325\", color = \"indianred\"] \n\"6\"->\"5\" [penwidth = \"1.1840161199665\", color = \"indianred\"] \n\"1\"->\"7\" [penwidth = \"0.751539946999429\", color = \"steelblue\"] \n\"1\"->\"8\" [penwidth = \"0.898771443102873\", color = \"steelblue\"] \n\"2\"->\"7\" [penwidth = \"1.01872178307325\", color = \"steelblue\"] \n\"3\"->\"7\" [penwidth = \"0.75\", color = \"steelblue\"] \n\"3\"->\"8\" [penwidth = \"0.754456702871386\", color = \"steelblue\"] \n\"4\"->\"7\" [penwidth = \"0.856119808279211\", color = \"steelblue\"] \n\"4\"->\"8\" [penwidth = \"0.769862279319409\", color = \"steelblue\"] \n\"5\"->\"7\" [penwidth = \"1.75\", color = \"steelblue\"] \n\"5\"->\"8\" [penwidth = \"1.43491313925153\", color = \"steelblue\"] \n}","config":{"engine":"dot","options":null}},"evals":[],"jsHooks":[]}</script>

The predicted path runs from CD14 through TLR4, its co-receptor LY96
(MD-2) and the adaptor MYD88 to NF-κB (NFKB1, IKBKB), which regulates
IL1B and CXCL8. This is the LPS–TLR4 pathway, consistent with the
reversal of IL1B induction by the TLR4 inhibitor in the original study.
As noted in the caveats, the same pathway would be activated by LPS
carried over in the EV preparations, which EV-Net cannot distinguish
from an effect of the CD14 protein.

### 10. Do the top EV cargo score through their own regulatory links?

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

    tibble(EV_cargo = top5) %>%
      left_join(EV_cargo_activities %>% select(EV_cargo = test_EV_cargo, rank, is_transcriptional_regulator, gr_out_degree,
                                               main_regulatory_source), by = "EV_cargo") %>%
      mutate(share_from_own_links = round(sapply(own_links[EV_cargo], `[[`, "share_in_gene_set"), 3)) %>%
      left_join(rescored %>% select(EV_cargo = test_EV_cargo, rank_signalling_only), by = "EV_cargo") %>%
      select(EV_cargo, rank, rank_signalling_only, share_from_own_links, gr_out_degree, main_regulatory_source)

    #> # A tibble: 5 × 6
    #>   EV_cargo  rank rank_signalling_only share_from_own_links gr_out_degree
    #>   <chr>    <int>                <int>                <dbl>         <int>
    #> 1 ICAM1        1                    2                0.281            17
    #> 2 TLR2         2                    1                0.193            24
    #> 3 CD40         3                    3                0.896           349
    #> 4 WAS          4                    5                0                 1
    #> 5 CD14         5                    4                0.21              6
    #> # ℹ 1 more variable: main_regulatory_source <chr>

`share_from_own_links` is the fraction of the EV cargo’s scores on the
gene set of interest that comes from its own gene regulatory links.

Most of the score of CD40 on the gene set of interest (about 90%) comes
from its own regulatory links (349 links, mainly from CytoSig, a
database of genes that change when cells are treated with a cytokine or
ligand), but CD40 still ranks third with signalling only. The other top
EV cargo score mainly through signalling, and their ranks barely change.

### 11. Summary

-   EV cargo scored: 69 of the 73 M1 EV signature proteins (mouse),
    after conversion to human orthologs; gene set of interest: 241
    genes; background: 11428 expressed genes.
-   Highest AUROC: 0.752 (0.5 = random). Top-ranked EV cargo: ICAM1,
    TLR2, CD40, WAS, CD14.
-   The top-ranked EV cargo are inflammatory receptors, ligands and
    signalling proteins (ICAM1, TLR2, CD40, CD14, CXCL10, TNFAIP3), and
    their predicted targets in the gene set include the genes
    highlighted by the original study (CXCL8, IL1B, IL6, CXCL1, CXCL5,
    ICAM1), in line with the reported activation of NF-κB in MV3 cells.
-   The predicted signalling path from CD14 to IL1B and CXCL8 runs
    through TLR4, LY96, MYD88 and NF-κB (step 9).
-   The top-ranked EV cargo keep their ranks when their own regulatory
    links are removed (step 10).
-   TLR2 and CD14 take part in the recognition of bacterial products,
    including LPS through TLR4. Because the M1 EV preparations may
    contain LPS, which EV-Net cannot model, their high ranks may partly
    reflect LPS signalling rather than an effect of the proteins
    themselves.
-   The EV cargo list comes from mouse primary macrophages, whereas the
    recipient cells were treated with EVs from human THP-1-derived
    macrophages; the predictions are hypotheses about which proteins of
    M1 EVs could drive the response, to be tested experimentally.
