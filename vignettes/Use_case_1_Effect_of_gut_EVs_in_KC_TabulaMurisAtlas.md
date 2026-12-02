We applied EV-Net to investigate the impact of gut-derived EV cargo from
a prediabetic mouse model on the liver-resident macrophages, Kupffer
cells, as the recipient tissue of interest. We focused on genes that are
upregulated in Kupffer cells compared to hepatocytes.

### 0. Load required packages

    library(EVNet)
    library(Seurat)
    library(SeuratObject)
    library(tidyverse)
    library(dplyr)
    library(here)

**NOTE: If you encounter errors when loading Seurat or SeuratObject,
there may have been issues during package installation. Please refer to
the README section “If you have problems installing dependencies” and
install these dependencies manually.**

1.  Load filtered Seurat object

The dataset comes from the liver (FACS) subset of the Tabula Muris Atlas
(Tabula Muris Consortium, 2018). For quality control, we filtered the
Seurat object to retain only genes with at least 10 counts and expressed
in at least 5% of either the Kupffer cell or hepatocyte populations.

    options(timeout = 600)
    new_seurat_object <- readRDS(url("https://zenodo.org/record/15014486/files/filtered_seurat_obj_use_case_1.rds?download=1"))

### 2. Quality control of the filtered Seurat object

After filtering, we perform quality control on the new Seurat object to
explore the resulting subset of genes and assess the composition of cell
populations. **NOTE: SeuratObject version 5.1.0 or higher and Seurat
version 5.3.0 or higher are required to ensure proper execution of the
code chunks.**

    new_seurat_object@meta.data$cell_ontology_class %>% table() 

    ## .
    ##                               B cell endothelial cell of hepatic sinusoid 
    ##                                   41                                  182 
    ##                           hepatocyte                         Kupffer cell 
    ##                                  391                                   61 
    ##                  natural killer cell 
    ##                                   39

Visualize QC metrics using a violin plot

    VlnPlot(new_seurat_object, features = c("nFeature_RNA", "nCount_RNA"), ncol = 3)

![](figures/use_case_1-unnamed-chunk-4-1.png)

Visualize cell populations using UMAP

    DimPlot(new_seurat_object, reduction = "umap")

![](figures/use_case_1-unnamed-chunk-5-1.png)

### 3. Subset cell populations of interest (Kupffer cells and hepatocytes)

In this step, we retain only the Kupffer cell and hepatocyte populations
for downstream analysis. This allows us to focus on only these two types
and reduce noise from other populations.

    seurat_obj <- subset(new_seurat_object,
            subset = cell_ontology_class %in% c("Kupffer cell", "hepatocyte"))

    Idents(object = seurat_obj) <- seurat_obj@meta.data$cell_ontology_class

### 4. Verify that only Kupffer cells and hepatocytes are retained

    seurat_obj@meta.data$cell_ontology_class %>% table() 

    ## .
    ##   hepatocyte Kupffer cell 
    ##          391           61

### 5. Load NicheNet networks from Zenodo

EV-Net relies on NicheNet’s weighted networks, which contain prior
knowledge about signaling and regulatory interactions. For this use
case, we are loading the networks required for a mouse organism.

    options(timeout = 600)
    organism <- "mouse"

    if(organism == "human"){
      lr_network <- readRDS(url("https://zenodo.org/record/7074291/files/lr_network_human_21122021.rds"))
      weighted_networks <- readRDS(url("https://zenodo.org/record/7074291/files/weighted_networks_nsga2r_final.rds?download=1"))
    } else if(organism == "mouse"){
      lr_network <- readRDS(url("https://zenodo.org/record/7074291/files/lr_network_mouse_21122021.rds"))
      weighted_networks <- readRDS(url("https://zenodo.org/record/7074291/files/weighted_networks_nsga2r_final_mouse.rds?download=1"))

    }

    lr_network <- lr_network %>% distinct(from, to)
    head(lr_network)

    ## # A tibble: 6 × 2
    ##   from          to   
    ##   <chr>         <chr>
    ## 1 2300002M23Rik Ddr1 
    ## 2 2610528A11Rik Gpr15
    ## 3 9530003J23Rik Itgal
    ## 4 a             Atrn 
    ## 5 a             F11r 
    ## 6 a             Mc1r

### 6. Download and load the EV-Net EV\_cargo\_target\_matrix

`load_EV_cargo_target_matrix()` downloads the matrix from Zenodo the
first time and loads it.

    cache_dir <- Sys.getenv("EVNET_CACHE", tools::R_user_dir("EVNet", which = "cache"))
    EV_cargo_target_matrix <- load_EV_cargo_target_matrix("mouse", cache_dir = cache_dir)

### 7. Define receiver cell populations and select shared genes

In this step we extract the cells for each population (Kupffer cells and
hepatocytes), get their count matrices, and identify the genes expressed
in at least one cell. The two lists of genes are then combined and
duplicates removed, producing a unified set of genes to be used for the
EV-Net workflow.

> **Note:** Add an identity class label (idents) for your cell
> populations

    # Step 1: Extract the cells belonging to each cell type
    cells_type_1 <- WhichCells(new_seurat_object, idents = "Kupffer cell")
    cells_type_2 <- WhichCells(new_seurat_object, idents = "hepatocyte")

    # Step 2: Subset the Seurat object to get the count matrix for each cell type
    data_matrix <- GetAssayData(new_seurat_object, layer = "counts")

    # Get the features (genes) expressed in each cell type
    # Features expressed in at least one cell for cell_type_1 (Kupffer cells)
    features_type_1 <- rownames(data_matrix)[rowSums(data_matrix[, cells_type_1] > 0) > 0]

    # Features expressed in at least one cell for cell_type_2 (hepatocyte)
    features_type_2 <- rownames(data_matrix)[rowSums(data_matrix[, cells_type_2] > 0) > 0]

    # Step 3: Combine the two lists of features and remove duplicates
    combined_features <- unique(c(features_type_1, features_type_2))

Next, we define our receivers

    receiver = c("Kupffer cell", "hepatocyte")

    expressed_genes_receiver <- combined_features

### 8. Define expressed interactors and the potential EV cargo

In this step, we identify expressed interactors, which are all proteins
expressed in the receiving cell populations, including receptors,
downstream signaling proteins, and transcription factors, that could
potentially interact with the potential EV cargo (actual EV cargo will
be defined in a following step). These expressed interactors will be
used to link EV cargo to target genes in downstream analyses.

    all_genes <- unique(rownames(EV_cargo_target_matrix))  
    expressed_interactors <- intersect(all_genes, expressed_genes_receiver)

    lr_sig <- weighted_networks[["lr_sig"]]
    gr <- weighted_networks[["gr"]]

    potential_EV_cargo_prot <- lr_sig[lr_sig$to %in% expressed_interactors, "from"]
    potential_EV_cargo_tf <- gr[gr$to %in% expressed_interactors, "from"]
    potential_EV_cargo <- unique(c(potential_EV_cargo_prot$from, potential_EV_cargo_tf$from))

### 9. Reduce the size of the EV\_cargo\_target\_matrix

**Optional.** The EV\_cargo\_target\_matrix is large (3.6 GB). If your
system has limited RAM, it is recommended to filter the matrix to keep
only the expressed genes in the receiver and the potential EV cargo,
which significantly reduces its size. This step is optional for systems
with 32 GB of RAM or more.

    EV_cargo_target_matrix <- EV_cargo_target_matrix[rownames(EV_cargo_target_matrix) %in% expressed_genes_receiver, colnames(EV_cargo_target_matrix) %in% potential_EV_cargo]

Release memory using the garbage collector

    gc()

    ##             used   (Mb) gc trigger   (Mb)  max used   (Mb)
    ## Ncells   4122153  220.2    7501172  400.7   7501172  400.7
    ## Vcells 292474715 2231.5  887948103 6774.6 738284934 5632.7

### 10. Load the differentially abundant prediabetic EV cargo

The EV cargo are taken from the differential abundance analysis of the
gut EV proteome by Ferreira et al. (2022, *J. Proteome Res.*
21:910–920), an empirical Bayes moderated t-test implemented in limma
(Ritchie et al., 2015) comparing EVs from mice fed a high-fat diet (HFD,
prediabetic) with EVs from mice fed a normal chow diet (NCD). We keep
the proteins more abundant in the HFD group (log fold change &gt; 0)
with an adjusted p-value &lt; 0.05. The file
`prediabetic_gut_EV_cargo_Ferreira2022.csv`, distributed with EVNet,
contains these 548 proteins (gene symbol, log fold change, p-value and
adjusted p-value); how the data were obtained is described in
`inst/extdata/README.md`. These prediabetic EV cargo will be used to
assess their regulatory potential on the Kupffer cells.

    prediabetic_EV_cargo_table <- read.csv(system.file("extdata", "prediabetic_gut_EV_cargo_Ferreira2022.csv", package = "EVNet"))
    nrow(prediabetic_EV_cargo_table)

    ## [1] 548

    head(prediabetic_EV_cargo_table)

    ##   gene_symbol   logFC    pvalue adj_pvalue
    ## 1       Atp5i 19.4100 7.858e-22  2.540e-18
    ## 2   Hist2h2be  3.2533 4.949e-15  4.145e-12
    ## 3   Hist3h2bb  3.2581 5.128e-15  4.145e-12
    ## 4   Hist3h2ba  3.2581 5.128e-15  4.145e-12
    ## 5    Hist1h4a  3.6875 2.280e-14  1.474e-11
    ## 6   Hist1h2ba  3.0806 1.417e-13  7.635e-11

    c(all_HFD_higher = all(prediabetic_EV_cargo_table$logFC > 0), all_adj_p_below_0.05 = all(prediabetic_EV_cargo_table$adj_pvalue < 0.05))

    ##       all_HFD_higher all_adj_p_below_0.05 
    ##                 TRUE                 TRUE

    prediabetic_EV_cargo <- unique(prediabetic_EV_cargo_table$gene_symbol)

### 11. Get list of EV\_cargo

The final set of EV cargo is obtained by selecting proteins that are
present in both the actual prediabetic EV cargo and the list of
potential EV cargo (obtained in step 8). This ensures that we focus on
proteins that are differentially abundant in the prediabetic condition
and that may influence the expressed genes in the receiving tissue.

    EV_cargo <- intersect(potential_EV_cargo, prediabetic_EV_cargo)
    length(EV_cargo)

    ## [1] 491

### 12. Define the gene set of interest

To define the gene set of interest, we use Seurat’s `FindMarkers()`
function to assess differential expression between our cell populations.
Genes with an average log2 fold change `(avg_log2FC) ≥ 0.25` and an
`adjusted p-value <= 0.05` are selected as upregulated in Kupffer cells.

    condition_oi <-  "Kupffer cell"
    condition_reference <- "hepatocyte"

    seurat_obj_receiver <- subset(seurat_obj, idents = receiver)

    DE_table_receiver <-  FindMarkers(object = seurat_obj,
                                      ident.1 = condition_oi, ident.2 = condition_reference,
                                      group.by = "cell_ontology_class",
                                      min.pct = 0.05) %>% rownames_to_column("gene")

    geneset_oi <- DE_table_receiver %>% filter(p_val_adj <= 0.05 & avg_log2FC >= 0.25) %>% pull(gene)
    geneset_oi <- geneset_oi %>% .[. %in% rownames(EV_cargo_target_matrix)]

### 13. Defining background genes

Background genes are all genes expressed in the receiving cell
populations. They provide a reference set for statistical analyses and
enrichment calculations.

    background_expressed_genes <- expressed_genes_receiver %>% .[. %in% rownames(EV_cargo_target_matrix)]

### 14. Perform EV cargo activity analysis

    EV_cargo_activities <- predict_EV_cargo_activities(geneset = geneset_oi,
                                                   background_expressed_genes = background_expressed_genes,
                                                   EV_cargo_target_matrix = EV_cargo_target_matrix,
                                                   potential_EV_cargo = EV_cargo,
                                                   annotate = "mouse")

    EV_cargo_activities <- EV_cargo_activities %>% arrange(-aupr_corrected) %>% mutate(rank = rank(desc(aupr_corrected)))

    EV_cargo_activities %>%
      select(rank, test_EV_cargo, auroc, aupr, aupr_corrected, is_ligand, is_receptor,
             is_transcriptional_regulator, gr_out_degree, main_regulatory_source) %>%
      mutate(across(c(auroc, aupr, aupr_corrected), ~ round(.x, 4))) %>%
      head(10)

    ## # A tibble: 10 × 10
    ##     rank test_EV_cargo auroc  aupr aupr_corrected is_ligand is_receptor
    ##    <dbl> <chr>         <dbl> <dbl>          <dbl> <lgl>     <lgl>      
    ##  1     1 Dph1          0.567 0.154         0.0411 FALSE     FALSE      
    ##  2     2 Plac8         0.570 0.150         0.0369 FALSE     FALSE      
    ##  3     3 Paip1         0.562 0.150         0.0367 FALSE     FALSE      
    ##  4     4 Psmd5         0.564 0.147         0.0338 FALSE     FALSE      
    ##  5     5 Psme3         0.563 0.147         0.0335 FALSE     FALSE      
    ##  6     6 Pklr          0.567 0.147         0.0335 FALSE     FALSE      
    ##  7     7 Rpl30         0.558 0.143         0.03   FALSE     FALSE      
    ##  8     8 Scly          0.567 0.142         0.0289 FALSE     FALSE      
    ##  9     9 Idh2          0.563 0.142         0.0287 FALSE     FALSE      
    ## 10    10 Ahcyl2        0.561 0.142         0.0285 FALSE     FALSE      
    ## # ℹ 3 more variables: is_transcriptional_regulator <lgl>, gr_out_degree <int>,
    ## #   main_regulatory_source <chr>

With `annotate = "mouse"`, `predict_EV_cargo_activities()` adds a
description of each EV cargo’s position in the networks (see
`?annotate_EV_cargo`). An EV cargo annotated as a transcriptional
regulator (`is_transcriptional_regulator`) passes part of its score
directly to its own target genes, so its score depends on the evidence
behind those links (`n_regulatory_sources`, `main_regulatory_source`).
In this use case, the four top-ranked EV cargo (Dph1, Plac8, Paip1 and
Psmd5) are not transcriptional regulators: they score only through
signalling. Scly, in contrast, is annotated as a transcriptional
regulator with 1859 target genes, all from a single ChIP-derived data
source (harmonizome\_CHEA). Such links are worth checking in the
literature before choosing an EV cargo for validation.

#### Interpreting the EV cargo activity scores

`predict_EV_cargo_activities()` scores each EV cargo by how well its
predicted target genes (its column in the EV cargo-target matrix)
distinguish the gene set of interest from the other background genes:

-   `auroc`: area under the ROC curve. 0.5 corresponds to random
    prediction and 1 to perfect prediction.
-   `aupr`: area under the precision-recall curve. `aupr_corrected` is
    `aupr` minus the value expected by chance (the fraction of
    background genes that are in the gene set), so values above 0 are
    better than random. EV cargo are ranked by `aupr_corrected`, as in
    NicheNet.
-   `pearson`: correlation between the regulatory potential scores and
    gene set membership.

Keep in mind:

-   **The ranking is relative.** EV-Net always ranks the EV cargo you
    provide, even when none of them explains the gene set well. The
    top-ranked EV cargo is the best candidate within your list, not
    necessarily a strong regulator of the recipient cells.
-   **Check the absolute values.** If the highest AUROC is below 0.6,
    `predict_EV_cargo_activities()` warns that the ranking may not be
    much better than chance. The 0.6 threshold is a rule of thumb; for
    comparison, the top ligands in NicheNet’s tutorials have AUROCs of
    about 0.63-0.78.
-   **Optional p-values.** With `n_iter`, each EV cargo is also scored
    on random gene sets of the same size drawn from the background
    genes. `pval` is the fraction of random gene sets scoring at least
    as high, computed as (k + 1) / (n\_iter + 1), and `p_adj` is the
    Benjamini-Hochberg adjusted p-value. This tests whether an EV cargo
    explains the gene set better than random genes. With large gene
    sets, or gene sets rich in well-connected genes, many EV cargo can
    pass this test, so a small p-value does not by itself mean that an
    EV cargo stands out from the others.
-   **Before choosing EV cargo for experimental validation,** combine
    the scores with the predicted target genes and signalling paths
    shown below, the abundance of the EV cargo, and the literature.

<!-- -->

    # Optional: p-values from 1,000 random gene sets (about 2.3 hours with 4 cores for this use case)
    EV_cargo_activities_pval <- predict_EV_cargo_activities(geneset = geneset_oi,
                                                            background_expressed_genes = background_expressed_genes,
                                                            EV_cargo_target_matrix = EV_cargo_target_matrix,
                                                            potential_EV_cargo = EV_cargo,
                                                            n_iter = 1000, seed = 1, n_cores = 4)

In this use case, the highest AUROC is 0.57 (Plac8), so the warning is
shown. With 1,000 random gene sets (`seed = 1`), 284 of the 490 EV cargo
with predicted target genes have an adjusted p-value below 0.05,
including Scly (adjusted p = 0.003). With 1,157 genes, the Kupffer cell
gene set is better explained by most EV cargo than random gene sets of
the same size, so here the p-values mainly describe the gene set; the
ranking is what distinguishes the EV cargo.

### 15. We can visualize the EV cargo activity measure (AUPR) of these top-ranked EV cargo

> **Note:** We have selected the top 30 `best_upstream_EV_cargo` but
> this number can be changed.

    best_upstream_EV_cargo <- EV_cargo_activities %>% top_n(30, aupr_corrected) %>% arrange(-aupr_corrected) %>% pull(test_EV_cargo)

    vis_EV_cargo_aupr <- EV_cargo_activities %>% filter(test_EV_cargo %in% best_upstream_EV_cargo) %>%
      column_to_rownames("test_EV_cargo") %>% select(aupr_corrected) %>% arrange(aupr_corrected) %>% as.matrix(ncol = 1)

    (make_heatmap_ggplot(vis_EV_cargo_aupr,
                         "Prioritized EV cargo", "EV cargo activity", 
                         legend_title = "AUPR", color = "darkorange") + 
        theme(axis.text.x.top = element_blank()))  

![](figures/use_case_1-unnamed-chunk-21-1.png)

### 16. Infer Kupffer cell’s target genes of top-ranked EV cargo

    active_EV_cargo_target_links_df <- best_upstream_EV_cargo %>%
      lapply(get_weighted_EV_cargo_target_links,
             geneset = geneset_oi,
             EV_cargo_target_matrix = EV_cargo_target_matrix,
             n = 80) %>%
      bind_rows() %>% drop_na()

    active_EV_cargo_target_links <- prepare_EV_cargo_target_visualization(
      EV_cargo_target_df = active_EV_cargo_target_links_df,
      EV_cargo_target_matrix = EV_cargo_target_matrix,
      cutoff = 0.5) 

    order_EV_cargo <- intersect(best_upstream_EV_cargo, colnames(active_EV_cargo_target_links)) %>% rev()
    order_targets <- active_EV_cargo_target_links_df$target %>% unique() %>% intersect(rownames(active_EV_cargo_target_links))

    vis_EV_cargo_target <- t(active_EV_cargo_target_links[order_targets,order_EV_cargo])

    target_genes_heatmap <- make_heatmap_ggplot(vis_EV_cargo_target, "Prioritized EV cargo", "Predicted target genes",
                        color = "purple", legend_title = "Regulatory potential") +
      scale_fill_gradient2(low = "whitesmoke",  high = "purple", breaks = range(vis_EV_cargo_target, na.rm = TRUE), labels = scales::label_number(accuracy = 0.001))

    target_genes_heatmap

![](figures/use_case_1-unnamed-chunk-25-1.png)

Save plot (optional)

    png("target_genes_heatmap_prediabetic_EV_cargo_target_matrix_newHyper.png", res = 300, width = 5600, height = 2000)
    print(target_genes_heatmap)

### 17. Build an interaction network

Next, we build an interaction network for one of the top-ranked EV
cargo, the Scly protein, and two of its biologically relevant target
genes for prediabetes: Zeb2 and Foxo1. These targets were selected after
examining the `target_genes_heatmap` and performing a small literature
search, to prioritize genes with potential functional significance.

Load Nichenet’s sig\_network and gr\_network from zenodo

    sig_network <- readRDS(url("https://zenodo.org/records/7074291/files/signaling_network_mouse_21122021.rds"))
    gr_network <- readRDS(url("https://zenodo.org/records/7074291/files/gr_network_mouse_21122021.rds"))

Infer EV\_cargo-to-target signaling paths

`get_EV_cargo_signaling_path()` needs the EV cargo-to-regulator matrix,
loaded with `load_EV_cargo_tf_matrix()`. Because the recipient cells are
the Kupffer cells, its rows are restricted to the genes detected in at
least 10% of Kupffer cells (plus the EV cargo), so that only
transcriptional regulators expressed in Kupffer cells are selected.

    EV_cargo_oi <- "Scly"
    targets_oi <- c("Zeb2", "Foxo1")

    # Genes detected in at least 10% of Kupffer cells (cells_type_1 and data_matrix from step 7)
    genes_expressed_kupffer <- rownames(data_matrix)[rowMeans(data_matrix[, cells_type_1] > 0) >= 0.10]
    length(genes_expressed_kupffer)

    ## [1] 5348

    EV_cargo_tf_matrix <- load_EV_cargo_tf_matrix("mouse", cache_dir = cache_dir)
    EV_cargo_tf_matrix <- EV_cargo_tf_matrix[rownames(EV_cargo_tf_matrix) %in% c(genes_expressed_kupffer, EV_cargo_oi),
                                             EV_cargo_oi, drop = FALSE]

    active_signaling_network <- get_EV_cargo_signaling_path(EV_cargo_all = EV_cargo_oi,
                                                          targets_all = targets_oi, 
                                                          weighted_networks = weighted_networks,
                                                          EV_cargo_tf_matrix = EV_cargo_tf_matrix,
                                                          top_n_regulators = 4,
                                                          minmax_scaling = TRUE) 


    graph_min_max <- diagrammer_format_signaling_graph(signaling_graph_list = active_signaling_network,
                                                       EV_cargo_all = EV_cargo_oi, targets_all = targets_oi,
                                                       sig_color = "indianred", gr_color = "steelblue")

    active_signaling_network$gr %>% select(from, to)   # gene regulatory interactions

    ## # A tibble: 10 × 2
    ##    from  to   
    ##    <chr> <chr>
    ##  1 Max   Foxo1
    ##  2 Max   Zeb2 
    ##  3 Myc   Foxo1
    ##  4 Myc   Zeb2 
    ##  5 Scly  Foxo1
    ##  6 Scly  Zeb2 
    ##  7 Taf1  Foxo1
    ##  8 Taf1  Zeb2 
    ##  9 Tcf4  Zeb2 
    ## 10 Trp53 Zeb2

    DiagrammeR::render_graph(graph_min_max, layout = "tree")

<div class="grViz html-widget html-fill-item" id="htmlwidget-7e137559eb8004eefb29" style="width:2100px;height:1500px;"></div>
<script type="application/json" data-for="htmlwidget-7e137559eb8004eefb29">{"x":{"diagram":"digraph {\n\ngraph [layout = \"neato\",\n       outputorder = \"edgesfirst\",\n       bgcolor = \"white\"]\n\nnode [fontname = \"Helvetica\",\n      fontsize = \"10\",\n      shape = \"circle\",\n      fixedsize = \"true\",\n      width = \"0.5\",\n      style = \"filled\",\n      fillcolor = \"aliceblue\",\n      color = \"gray70\",\n      fontcolor = \"gray50\"]\n\nedge [fontname = \"Helvetica\",\n     fontsize = \"8\",\n     len = \"1.5\",\n     color = \"gray80\",\n     arrowsize = \"0.5\"]\n\n  \"1\" [label = \"Creb3\", style = \"filled\", width = \"0.75\", fillcolor = \"#7F7F7F\", fontcolor = \"white\", pos = \"40.5,7!\"] \n  \"2\" [label = \"Crebbp\", style = \"filled\", width = \"0.75\", fillcolor = \"#7F7F7F\", fontcolor = \"white\", pos = \"42,5!\"] \n  \"3\" [label = \"Ctnnb1\", style = \"filled\", width = \"0.75\", fillcolor = \"#7F7F7F\", fontcolor = \"white\", pos = \"22.5,9!\"] \n  \"4\" [label = \"Hcfc1\", style = \"filled\", width = \"0.75\", fillcolor = \"#7F7F7F\", fontcolor = \"white\", pos = \"54.5,6!\"] \n  \"5\" [label = \"Lnx2\", style = \"filled\", width = \"0.75\", fillcolor = \"#7F7F7F\", fontcolor = \"white\", pos = \"14,7!\"] \n  \"6\" [label = \"Mapk9\", style = \"filled\", width = \"0.75\", fillcolor = \"#7F7F7F\", fontcolor = \"white\", pos = \"24,10!\"] \n  \"7\" [label = \"Max\", style = \"filled\", width = \"0.75\", fillcolor = \"#7F7F7F\", fontcolor = \"white\", pos = \"50.5,7!\"] \n  \"8\" [label = \"Myc\", style = \"filled\", width = \"0.75\", fillcolor = \"#7F7F7F\", fontcolor = \"white\", pos = \"34,6!\"] \n  \"9\" [label = \"Numb\", style = \"filled\", width = \"0.75\", fillcolor = \"#7F7F7F\", fontcolor = \"white\", pos = \"12,8!\"] \n  \"10\" [label = \"Scly\", style = \"filled\", width = \"0.75\", fillcolor = \"#CD5C5C\", fontcolor = \"white\", pos = \"46,10!\"] \n  \"11\" [label = \"Smad3\", style = \"filled\", width = \"0.75\", fillcolor = \"#7F7F7F\", fontcolor = \"white\", pos = \"31.5,8!\"] \n  \"12\" [label = \"Sp1\", style = \"filled\", width = \"0.75\", fillcolor = \"#7F7F7F\", fontcolor = \"white\", pos = \"33,4!\"] \n  \"13\" [label = \"Taf1\", style = \"filled\", width = \"0.75\", fillcolor = \"#7F7F7F\", fontcolor = \"white\", pos = \"41.5,3!\"] \n  \"14\" [label = \"Tcf4\", style = \"filled\", width = \"0.75\", fillcolor = \"#7F7F7F\", fontcolor = \"white\", pos = \"35.5,8!\"] \n  \"15\" [label = \"Trp53\", style = \"filled\", width = \"0.75\", fillcolor = \"#7F7F7F\", fontcolor = \"white\", pos = \"33,2!\"] \n  \"16\" [label = \"Foxo1\", style = \"filled\", width = \"0.75\", fillcolor = \"#4682B4\", fontcolor = \"white\", pos = \"71,2!\"] \n  \"17\" [label = \"Zeb2\", style = \"filled\", width = \"0.75\", fillcolor = \"#4682B4\", fontcolor = \"white\", pos = \"46,1!\"] \n\"1\"->\"2\" [penwidth = \"0.984573663753472\", color = \"indianred\"] \n\"1\"->\"4\" [penwidth = \"1.19213633000325\", color = \"indianred\"] \n\"1\"->\"12\" [penwidth = \"0.825334618821421\", color = \"indianred\"] \n\"2\"->\"3\" [penwidth = \"1.38021705056888\", color = \"indianred\"] \n\"2\"->\"6\" [penwidth = \"0.840332671123336\", color = \"indianred\"] \n\"2\"->\"7\" [penwidth = \"0.822603121983688\", color = \"indianred\"] \n\"2\"->\"8\" [penwidth = \"1.28730086046399\", color = \"indianred\"] \n\"2\"->\"11\" [penwidth = \"1.54356830741923\", color = \"indianred\"] \n\"2\"->\"12\" [penwidth = \"1.02650124612269\", color = \"indianred\"] \n\"2\"->\"13\" [penwidth = \"0.812436129353615\", color = \"indianred\"] \n\"2\"->\"14\" [penwidth = \"0.886677914790954\", color = \"indianred\"] \n\"2\"->\"15\" [penwidth = \"1.44603900117962\", color = \"indianred\"] \n\"3\"->\"2\" [penwidth = \"1.39238298218015\", color = \"indianred\"] \n\"3\"->\"8\" [penwidth = \"1.38151792583234\", color = \"indianred\"] \n\"3\"->\"9\" [penwidth = \"0.936622281208956\", color = \"indianred\"] \n\"3\"->\"11\" [penwidth = \"1.1607887575526\", color = \"indianred\"] \n\"3\"->\"12\" [penwidth = \"0.805140711102788\", color = \"indianred\"] \n\"3\"->\"14\" [penwidth = \"1.47884205104178\", color = \"indianred\"] \n\"3\"->\"15\" [penwidth = \"0.812463488177436\", color = \"indianred\"] \n\"4\"->\"1\" [penwidth = \"1.44826408542224\", color = \"indianred\"] \n\"4\"->\"7\" [penwidth = \"0.768308581700645\", color = \"indianred\"] \n\"4\"->\"12\" [penwidth = \"1.23686951874341\", color = \"indianred\"] \n\"4\"->\"13\" [penwidth = \"0.866994388274212\", color = \"indianred\"] \n\"4\"->\"15\" [penwidth = \"0.763985304644288\", color = \"indianred\"] \n\"5\"->\"6\" [penwidth = \"0.952474199092716\", color = \"indianred\"] \n\"5\"->\"9\" [penwidth = \"1.15779009615193\", color = \"indianred\"] \n\"6\"->\"2\" [penwidth = \"0.826151238447895\", color = \"indianred\"] \n\"6\"->\"3\" [penwidth = \"1.64113585220424\", color = \"indianred\"] \n\"6\"->\"5\" [penwidth = \"0.986389014505395\", color = \"indianred\"] \n\"6\"->\"8\" [penwidth = \"1.35465794170879\", color = \"indianred\"] \n\"6\"->\"11\" [penwidth = \"1.02722156382631\", color = \"indianred\"] \n\"6\"->\"12\" [penwidth = \"0.980703379186998\", color = \"indianred\"] \n\"6\"->\"15\" [penwidth = \"1.75\", color = \"indianred\"] \n\"7\"->\"2\" [penwidth = \"0.82809399914998\", color = \"indianred\"] \n\"7\"->\"4\" [penwidth = \"0.770660158407383\", color = \"indianred\"] \n\"7\"->\"8\" [penwidth = \"1.37010241482824\", color = \"indianred\"] \n\"7\"->\"12\" [penwidth = \"0.864716044462721\", color = \"indianred\"] \n\"7\"->\"13\" [penwidth = \"0.87951584862148\", color = \"indianred\"] \n\"7\"->\"15\" [penwidth = \"1.08660563613661\", color = \"indianred\"] \n\"8\"->\"2\" [penwidth = \"1.21636472101322\", color = \"indianred\"] \n\"8\"->\"7\" [penwidth = \"1.39138433881547\", color = \"indianred\"] \n\"8\"->\"11\" [penwidth = \"1.42738832841866\", color = \"indianred\"] \n\"8\"->\"12\" [penwidth = \"1.39929919523736\", color = \"indianred\"] \n\"8\"->\"13\" [penwidth = \"0.826668708310153\", color = \"indianred\"] \n\"8\"->\"15\" [penwidth = \"1.25348305350852\", color = \"indianred\"] \n\"9\"->\"3\" [penwidth = \"0.908649101753629\", color = \"indianred\"] \n\"9\"->\"5\" [penwidth = \"1.24824344657099\", color = \"indianred\"] \n\"9\"->\"12\" [penwidth = \"0.770699226607221\", color = \"indianred\"] \n\"9\"->\"15\" [penwidth = \"1.22181136239137\", color = \"indianred\"] \n\"10\"->\"1\" [penwidth = \"1.00006969166541\", color = \"indianred\"] \n\"10\"->\"5\" [penwidth = \"1.03314730571803\", color = \"indianred\"] \n\"10\"->\"7\" [penwidth = \"0.801367994878426\", color = \"indianred\"] \n\"10\"->\"8\" [penwidth = \"0.793572071245225\", color = \"indianred\"] \n\"10\"->\"13\" [penwidth = \"0.794522838492228\", color = \"indianred\"] \n\"10\"->\"14\" [penwidth = \"0.75\", color = \"indianred\"] \n\"11\"->\"2\" [penwidth = \"1.39238298218015\", color = \"indianred\"] \n\"11\"->\"7\" [penwidth = \"1.43375052929958\", color = \"indianred\"] \n\"11\"->\"8\" [penwidth = \"1.19984216744939\", color = \"indianred\"] \n\"11\"->\"12\" [penwidth = \"1.37048012950414\", color = \"indianred\"] \n\"11\"->\"15\" [penwidth = \"1.03892091365214\", color = \"indianred\"] \n\"12\"->\"1\" [penwidth = \"0.843352154336284\", color = \"indianred\"] \n\"12\"->\"2\" [penwidth = \"1.02875622992398\", color = \"indianred\"] \n\"12\"->\"3\" [penwidth = \"0.799489899096389\", color = \"indianred\"] \n\"12\"->\"4\" [penwidth = \"1.23652474626792\", color = \"indianred\"] \n\"12\"->\"7\" [penwidth = \"0.858552683331783\", color = \"indianred\"] \n\"12\"->\"8\" [penwidth = \"1.44777121101402\", color = \"indianred\"] \n\"12\"->\"9\" [penwidth = \"0.77504835373893\", color = \"indianred\"] \n\"12\"->\"11\" [penwidth = \"1.37381395806587\", color = \"indianred\"] \n\"12\"->\"13\" [penwidth = \"0.812436129353615\", color = \"indianred\"] \n\"12\"->\"14\" [penwidth = \"0.83364741892987\", color = \"indianred\"] \n\"12\"->\"15\" [penwidth = \"1.36082096178549\", color = \"indianred\"] \n\"13\"->\"2\" [penwidth = \"0.826151238447895\", color = \"indianred\"] \n\"13\"->\"4\" [penwidth = \"0.886723690471684\", color = \"indianred\"] \n\"13\"->\"7\" [penwidth = \"0.893336997861783\", color = \"indianred\"] \n\"13\"->\"8\" [penwidth = \"0.825351470719196\", color = \"indianred\"] \n\"13\"->\"12\" [penwidth = \"0.825334618821421\", color = \"indianred\"] \n\"13\"->\"14\" [penwidth = \"0.762085021251868\", color = \"indianred\"] \n\"13\"->\"15\" [penwidth = \"1.67253182176997\", color = \"indianred\"] \n\"14\"->\"2\" [penwidth = \"0.875937245825574\", color = \"indianred\"] \n\"14\"->\"8\" [penwidth = \"1.09017069838902\", color = \"indianred\"] \n\"14\"->\"12\" [penwidth = \"0.825334618821421\", color = \"indianred\"] \n\"14\"->\"13\" [penwidth = \"0.753262623779907\", color = \"indianred\"] \n\"14\"->\"15\" [penwidth = \"0.879561321962283\", color = \"indianred\"] \n\"15\"->\"2\" [penwidth = \"1.23590331757666\", color = \"indianred\"] \n\"15\"->\"3\" [penwidth = \"0.818470066775788\", color = \"indianred\"] \n\"15\"->\"4\" [penwidth = \"0.770660158407383\", color = \"indianred\"] \n\"15\"->\"6\" [penwidth = \"1.24985946279969\", color = \"indianred\"] \n\"15\"->\"11\" [penwidth = \"1.0824222863174\", color = \"indianred\"] \n\"15\"->\"12\" [penwidth = \"1.42439466158972\", color = \"indianred\"] \n\"15\"->\"13\" [penwidth = \"1.24842877844121\", color = \"indianred\"] \n\"15\"->\"14\" [penwidth = \"0.914771318888717\", color = \"indianred\"] \n\"7\"->\"16\" [penwidth = \"0.791877002145679\", color = \"steelblue\"] \n\"7\"->\"17\" [penwidth = \"0.75037033145764\", color = \"steelblue\"] \n\"8\"->\"16\" [penwidth = \"0.954547836266047\", color = \"steelblue\"] \n\"8\"->\"17\" [penwidth = \"1.10381673151837\", color = \"steelblue\"] \n\"10\"->\"16\" [penwidth = \"0.989468566380953\", color = \"steelblue\"] \n\"10\"->\"17\" [penwidth = \"0.990624942846666\", color = \"steelblue\"] \n\"13\"->\"16\" [penwidth = \"0.75\", color = \"steelblue\"] \n\"13\"->\"17\" [penwidth = \"0.75037033145764\", color = \"steelblue\"] \n\"14\"->\"17\" [penwidth = \"1.75\", color = \"steelblue\"] \n\"15\"->\"17\" [penwidth = \"1.53754314906104\", color = \"steelblue\"] \n}","config":{"engine":"dot","options":null}},"evals":[],"jsHooks":[]}</script>

    # To export/draw the svg, you need to install DiagrammeRsvg
    #graph_svg <- DiagrammeRsvg::export_svg(DiagrammeR::render_graph(graph_min_max, layout = "tree", output = "graph"))
    #cowplot::ggdraw() + cowplot::draw_image(charToRaw(graph_svg))

**Optional:** Create a dataframe with annotations of collected data
sources supporting the interactions in this network.

    data_source_network <- infer_supporting_datasources(signaling_graph_list = active_signaling_network,
                                                        lr_network = lr_network, sig_network = sig_network, gr_network = gr_network)
    head(data_source_network) 

    ## # A tibble: 6 × 5
    ##   from  to    source             database       layer     
    ##   <chr> <chr> <chr>              <chr>          <chr>     
    ## 1 Max   Foxo1 harmonizome_ENCODE harmonizome_gr regulatory
    ## 2 Max   Foxo1 Remap_5            Remap          regulatory
    ## 3 Max   Zeb2  harmonizome_ENCODE harmonizome_gr regulatory
    ## 4 Myc   Foxo1 harmonizome_ENCODE harmonizome_gr regulatory
    ## 5 Myc   Foxo1 Remap_1            Remap          regulatory
    ## 6 Myc   Foxo1 Remap_5            Remap          regulatory
