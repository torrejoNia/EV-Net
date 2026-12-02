This use case explores the effect of EVs released by lipopolysaccharide
(LPS)-activated BV2 cells, an immortalised mouse microglial cell line,
on unstimulated (naïve) BV2 cells. LPS induces a pro-inflammatory
phenotype in microglia, the brain’s resident immune cells, which play a
central role in mediating neuroinflammatory responses across various
neurological disorders (Santiago et al., 2023).

This use case is an example of a poorly informative scenario: the EV
cargo list is not specific to the LPS condition, and the EV-Net scores
are close to random. It shows how to recognise such a result (step 12).

### 0. Load required packages

    library(EVNet)
    library(tidyverse)
    library(dplyr)
    library(here)

### 1. Load microglia EVs proteomics file

The dataset used in this vignette originates from Santiago et
al. (2023), “Identification of State-Specific Proteomic and
Transcriptomic Signatures of Microglia-Derived Extracellular Vesicles.”
It comprises proteomics data from EVs derived from LPS-activated BV2
cells and RNA-seq data from recipient unstimulated (naïve) BV2 cells
exposed to these EVs.

    LPS_microglia_EVs <- read.csv(url("https://zenodo.org/records/17391831/files/LPS_microglia_EVs.csv?download=1"), stringsAsFactors = FALSE)

### 2. Extracting the LPS\_EV\_cargo (more abundant in EVs from LPS-activated BV2 cells)

The table comes from Santiago et al. (2023, Supplemental data 4), who
compared the EV proteome of BV2 cells in four conditions (control, LPS,
IL10 and TGFB; n = 4 each) with a one-way ANOVA followed by Tukey’s
test. We selected the proteins with an ANOVA p-value &lt; 0.1 (`Pr..F.`)
that are more abundant in EVs from LPS-activated than from control BV2
cells (`diff.LPS.Control > 0`). Because the ANOVA tests for a difference
among any of the four conditions, this selection is not specific to LPS:
only two of these proteins differ between LPS and control after Tukey
adjustment.

    LPS_EV_cargo <- LPS_microglia_EVs %>%
      filter(diff.LPS.Control > 0, Pr..F. < 0.1) %>%
      pull(X)

### 3. Importing receiving microglia expression dataset

As input data for the recipient cells, we used the transcriptomics data
(DESeq2 results, Supplemental data 16) from naïve BV2 cells exposed to
EVs from LPS-activated BV2 cells, provided in the same study by Santiago
et al. (2023).

    receiving_microglia_expression <- readRDS(url("https://zenodo.org/records/17581185/files/receiving_microglia_expression.rds?download=1"))

### 4. Defining expressed genes in the recipient BV2 cells

Some genes appear in several rows of the table, so duplicates are
removed.

    expressed_genes_receiver <- unique(receiving_microglia_expression$UniProt)
    length(expressed_genes_receiver)

    ## [1] 11698

### 5. Loading Nichenet networks from Zenodo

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

### 7. Define expressed interactors and the potential EV cargo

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

### 8. Reduce the size of the EV\_cargo\_target\_matrix

**Optional.** The EV\_cargo\_target\_matrix is large (3.6 GB). If your
system has limited RAM, it is recommended to filter the matrix to keep
only the expressed genes in the receiver and the potential EV cargo,
which significantly reduces its size. This step is optional for systems
with 32 GB of RAM or more.

    EV_cargo_target_matrix <- EV_cargo_target_matrix[rownames(EV_cargo_target_matrix) %in% expressed_genes_receiver, colnames(EV_cargo_target_matrix) %in% potential_EV_cargo]

Release memory using the garbage collector

    gc()

    ##             used   (Mb) gc trigger   (Mb)  max used   (Mb)
    ## Ncells   3853344  205.8    7617568  406.9   4607901  246.1
    ## Vcells 222004477 1693.8  642707887 4903.5 667813757 5095.1

### 9. Define the gene set of interest

To define the gene set of interest, we focused on the genes of naïve BV2
cells that were differentially expressed after treatment with EVs from
LPS-activated BV2 cells, with an adjusted p-value &lt; 0.1
(`padj < 0.1`, as in the original study) and an absolute log2 fold
change ≥ 0.25 (`abs(log2FoldChange) >= 0.25`).

    geneset_oi <- receiving_microglia_expression %>%
      filter(padj < 0.1 & abs(log2FoldChange) >= 0.25) %>%
      pull(UniProt)

    geneset_oi <- unique(geneset_oi) %>% .[. %in% rownames(EV_cargo_target_matrix)]
    length(geneset_oi)

    ## [1] 77

### 10. Defining background genes

Background genes are all genes expressed in the recipient cells (naïve
BV2 cells). They provide a reference set for statistical analyses and
enrichment calculations.

    background_expressed_genes <- expressed_genes_receiver %>% .[. %in% rownames(EV_cargo_target_matrix)]
    length(background_expressed_genes)

    ## [1] 8610

### 11. Get list of EV\_cargo

The final set of EV cargo is obtained by selecting proteins that are
present in both the actual LPS-activated microglia EV cargo and the list
of potential EV cargo (obtained in step 7). This ensures that we focus
on proteins selected in step 2 that may influence the expressed genes in
the naïve recipient BV2 cells.

    EV_cargo <- intersect(potential_EV_cargo, LPS_EV_cargo)
    length(EV_cargo)

    ## [1] 34

### 12. Perform EV cargo activity analysis

Here the activity analysis is run with p-values from 1,000 random gene
sets (`n_iter`; about 6 minutes with 4 cores) and with the annotation of
each EV cargo (`annotate = "mouse"`).

    EV_cargo_activities <- predict_EV_cargo_activities(geneset = geneset_oi,
                                                   background_expressed_genes = background_expressed_genes,
                                                   EV_cargo_target_matrix = EV_cargo_target_matrix,
                                                   potential_EV_cargo = EV_cargo,
                                                   n_iter = 1000, seed = 1, n_cores = 4,
                                                   annotate = "mouse")

    EV_cargo_activities <- EV_cargo_activities %>% arrange(-aupr_corrected) %>% mutate(rank = rank(desc(aupr_corrected)))

    EV_cargo_activities %>%
      select(rank, test_EV_cargo, auroc, aupr_corrected, pval, p_adj,
             is_transcriptional_regulator, gr_out_degree, main_regulatory_source) %>%
      mutate(across(c(auroc, aupr_corrected), ~ round(.x, 4)), across(c(pval, p_adj), ~ signif(.x, 2))) %>%
      head(10)

    ## # A tibble: 10 × 9
    ##     rank test_EV_cargo auroc aupr_corrected  pval p_adj is_transcriptional_reg…¹
    ##    <dbl> <chr>         <dbl>          <dbl> <dbl> <dbl> <lgl>                   
    ##  1     1 Mtdh          0.524         0.0054 0.018  0.31 TRUE                    
    ##  2     2 Sqstm1        0.503         0.0045 0.016  0.31 TRUE                    
    ##  3     3 Dbnl          0.500         0.0037 0.028  0.32 FALSE                   
    ##  4     4 Psmb3         0.498         0.0027 0.061  0.36 FALSE                   
    ##  5     5 Hspa4         0.521         0.0027 0.065  0.36 TRUE                    
    ##  6     6 Ptprc         0.538         0.0024 0.081  0.36 TRUE                    
    ##  7     7 Psmb1         0.480         0.0023 0.098  0.36 FALSE                   
    ##  8     8 Psmc1         0.496         0.0022 0.098  0.36 FALSE                   
    ##  9     9 Actr1a        0.493         0.0021 0.1    0.36 TRUE                    
    ## 10    10 Ptgr1         0.537         0.002  0.097  0.36 TRUE                    
    ## # ℹ abbreviated name: ¹​is_transcriptional_regulator
    ## # ℹ 2 more variables: gr_out_degree <int>, main_regulatory_source <chr>

    c(best_auroc = round(max(EV_cargo_activities$auroc, na.rm = TRUE), 3),
      pval_below_0.05 = sum(EV_cargo_activities$pval < 0.05, na.rm = TRUE),
      expected_by_chance = round(0.05 * sum(!is.na(EV_cargo_activities$pval)), 1),
      lowest_p_adj = signif(min(EV_cargo_activities$p_adj, na.rm = TRUE), 2))

    ##         best_auroc    pval_below_0.05 expected_by_chance       lowest_p_adj 
    ##              0.538              3.000              1.700              0.310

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

In this use case, the highest AUROC is 0.538 (Ptprc), so the warning is
shown. With 1,000 random gene sets (`seed = 1`), 3 of the 34 EV cargo
have p &lt; 0.05 (Sqstm1, Mtdh, Dbnl), about what is expected by chance,
and none remains significant after correction for multiple testing
(lowest adjusted p = 0.31). This is an example of a poorly informative
scenario: none of the EV cargo explains the gene set clearly better than
chance, so this ranking should not be used on its own to select EV cargo
for validation.

The annotation columns add a second reason for caution. An EV cargo
annotated as a transcriptional regulator
(`is_transcriptional_regulator`) passes part of its score directly to
its own target genes, so its score depends on the evidence behind those
links. Most of the regulatory links of the two top-ranked EV cargo, Mtdh
and Sqstm1, come from gene perturbation signatures
(`main_regulatory_source`), which record genes whose expression changes
when the regulator is perturbed, not direct regulation.

### 13. We can visualize the EV cargo activity measure (AUPR) of these top-ranked EV cargo

> **Note:** We have selected the top 30 `best_upstream_EV_cargo` but
> this number can be changed.

    best_upstream_EV_cargo <- EV_cargo_activities %>% top_n(30, aupr_corrected) %>% arrange(-aupr_corrected) %>% pull(test_EV_cargo)

    vis_EV_cargo_aupr <- EV_cargo_activities %>% filter(test_EV_cargo %in% best_upstream_EV_cargo) %>%
      column_to_rownames("test_EV_cargo") %>% select(aupr_corrected) %>% arrange(aupr_corrected) %>% as.matrix(ncol = 1)

    (make_heatmap_ggplot(vis_EV_cargo_aupr,
                         "Prioritized EV cargo", "EV cargo activity", 
                         legend_title = "AUPR", color = "darkorange") + 
        theme(axis.text.x.top = element_blank()))  

![](figures/use_case_2-14-1.png)

### 14. Infer target genes of top-ranked EV cargo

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

![](figures/use_case_2-15.7-1.png)

### 15. Save plot (optional)

    png("target_genes_heatmap_microglia_EV_cargo_RNAseq.png", res = 300, width = 2000, height = 2000)
    print(target_genes_heatmap)

### 16. Build an interaction network

Next we build an interaction network between the top-ranked EV cargo,
the Mtdh protein, and two of its predicted targets with biological
relevance for inflammation: Ddr1 and Slc7a11 (chosen after studying the
`target_genes_heatmap` and performing a small literature search). Given
the results of step 12, this network illustrates the function rather
than a supported mechanism.

Loading Nichenet’s sig\_network and gr\_network from zenodo

    sig_network <- readRDS(url("https://zenodo.org/records/7074291/files/signaling_network_mouse_21122021.rds"))
    gr_network <- readRDS(url("https://zenodo.org/records/7074291/files/gr_network_mouse_21122021.rds"))

Inferring EV\_cargo-to-target signaling paths

`get_EV_cargo_signaling_path()` needs the EV cargo-to-regulator matrix,
loaded with `load_EV_cargo_tf_matrix()`. Its rows are restricted to the
genes expressed in the recipient BV2 cells (plus the EV cargo), so that
only transcriptional regulators expressed in these cells are selected.

    EV_cargo_oi <- "Mtdh"
    targets_oi <- c("Ddr1", "Slc7a11")

    EV_cargo_tf_matrix <- load_EV_cargo_tf_matrix("mouse", cache_dir = cache_dir)
    EV_cargo_tf_matrix <- EV_cargo_tf_matrix[rownames(EV_cargo_tf_matrix) %in% c(expressed_genes_receiver, EV_cargo_oi),
                                             EV_cargo_oi, drop = FALSE]

    active_signaling_network <- get_EV_cargo_signaling_path(EV_cargo_all = EV_cargo_oi,
                                                          targets_all = targets_oi, 
                                                          weighted_networks = weighted_networks,
                                                          EV_cargo_tf_matrix = EV_cargo_tf_matrix,
                                                          top_n_regulators = 3,
                                                          minmax_scaling = TRUE) 


    graph_min_max <- diagrammer_format_signaling_graph(signaling_graph_list = active_signaling_network,
                                                       EV_cargo_all = EV_cargo_oi, targets_all = targets_oi,
                                                       sig_color = "indianred", gr_color = "steelblue")

    active_signaling_network$gr %>% select(from, to)   # gene regulatory interactions

    ## # A tibble: 7 × 2
    ##   from  to     
    ##   <chr> <chr>  
    ## 1 Mtdh  Ddr1   
    ## 2 Mtdh  Slc7a11
    ## 3 Nfkb1 Ddr1   
    ## 4 Nfkb1 Slc7a11
    ## 5 Rela  Ddr1   
    ## 6 Rela  Slc7a11
    ## 7 Runx1 Slc7a11

    DiagrammeR::render_graph(graph_min_max, layout = "tree")

<div class="grViz html-widget html-fill-item" id="htmlwidget-4cc04f9ff829157b7b68" style="width:2100px;height:1500px;"></div>
<script type="application/json" data-for="htmlwidget-4cc04f9ff829157b7b68">{"x":{"diagram":"digraph {\n\ngraph [layout = \"neato\",\n       outputorder = \"edgesfirst\",\n       bgcolor = \"white\"]\n\nnode [fontname = \"Helvetica\",\n      fontsize = \"10\",\n      shape = \"circle\",\n      fixedsize = \"true\",\n      width = \"0.5\",\n      style = \"filled\",\n      fillcolor = \"aliceblue\",\n      color = \"gray70\",\n      fontcolor = \"gray50\"]\n\nedge [fontname = \"Helvetica\",\n     fontsize = \"8\",\n     len = \"1.5\",\n     color = \"gray80\",\n     arrowsize = \"0.5\"]\n\n  \"1\" [label = \"Mapk3\", style = \"filled\", width = \"0.75\", fillcolor = \"#7F7F7F\", fontcolor = \"white\", pos = \"1.5,5!\"] \n  \"2\" [label = \"Mtdh\", style = \"filled\", width = \"0.75\", fillcolor = \"#CD5C5C\", fontcolor = \"white\", pos = \"2.5,5!\"] \n  \"3\" [label = \"Nfkb1\", style = \"filled\", width = \"0.75\", fillcolor = \"#7F7F7F\", fontcolor = \"white\", pos = \"3,4!\"] \n  \"4\" [label = \"Rela\", style = \"filled\", width = \"0.75\", fillcolor = \"#7F7F7F\", fontcolor = \"white\", pos = \"0.5,3!\"] \n  \"5\" [label = \"Runx1\", style = \"filled\", width = \"0.75\", fillcolor = \"#7F7F7F\", fontcolor = \"white\", pos = \"0.5,2!\"] \n  \"6\" [label = \"Ddr1\", style = \"filled\", width = \"0.75\", fillcolor = \"#4682B4\", fontcolor = \"white\", pos = \"5,2!\"] \n  \"7\" [label = \"Slc7a11\", style = \"filled\", width = \"0.75\", fillcolor = \"#4682B4\", fontcolor = \"white\", pos = \"1.5,1!\"] \n\"1\"->\"3\" [penwidth = \"1.08445165563159\", color = \"indianred\"] \n\"1\"->\"4\" [penwidth = \"1.09050701760802\", color = \"indianred\"] \n\"1\"->\"5\" [penwidth = \"1.51213126562888\", color = \"indianred\"] \n\"2\"->\"3\" [penwidth = \"0.916219315806477\", color = \"indianred\"] \n\"2\"->\"4\" [penwidth = \"0.859051921029655\", color = \"indianred\"] \n\"2\"->\"5\" [penwidth = \"0.756758012832565\", color = \"indianred\"] \n\"3\"->\"1\" [penwidth = \"1.09517411478002\", color = \"indianred\"] \n\"3\"->\"4\" [penwidth = \"1.75\", color = \"indianred\"] \n\"4\"->\"1\" [penwidth = \"0.78962038514066\", color = \"indianred\"] \n\"4\"->\"3\" [penwidth = \"1.36700218468859\", color = \"indianred\"] \n\"4\"->\"5\" [penwidth = \"0.756758012832565\", color = \"indianred\"] \n\"5\"->\"4\" [penwidth = \"0.75\", color = \"indianred\"] \n\"2\"->\"6\" [penwidth = \"0.763406286669966\", color = \"steelblue\"] \n\"2\"->\"7\" [penwidth = \"0.75\", color = \"steelblue\"] \n\"3\"->\"6\" [penwidth = \"1.16718753276652\", color = \"steelblue\"] \n\"3\"->\"7\" [penwidth = \"0.816825627640873\", color = \"steelblue\"] \n\"4\"->\"6\" [penwidth = \"1.75\", color = \"steelblue\"] \n\"4\"->\"7\" [penwidth = \"1.5389961987551\", color = \"steelblue\"] \n\"5\"->\"7\" [penwidth = \"1.5389961987551\", color = \"steelblue\"] \n}","config":{"engine":"dot","options":null}},"evals":[],"jsHooks":[]}</script>

    # To export/draw the svg, you need to install DiagrammeRsvg
    #graph_svg <- DiagrammeRsvg::export_svg(DiagrammeR::render_graph(graph_min_max, layout = "tree", output = "graph"))
    #cowplot::ggdraw() + cowplot::draw_image(charToRaw(graph_svg))

**Optional:** Create a dataframe with annotations of collected data
sources supporting the interactions in this network.

    data_source_network <- infer_supporting_datasources(signaling_graph_list = active_signaling_network,
                                                        lr_network = lr_network, sig_network = sig_network, gr_network = gr_network)
    head(data_source_network) 

    ## # A tibble: 6 × 5
    ##   from  to      source               database       layer     
    ##   <chr> <chr>   <chr>                <chr>          <chr>     
    ## 1 Mtdh  Ddr1    harmonizome_GEO_GENE harmonizome_gr regulatory
    ## 2 Mtdh  Slc7a11 harmonizome_GEO_GENE harmonizome_gr regulatory
    ## 3 Nfkb1 Ddr1    harmonizome_JASPAR   harmonizome_gr regulatory
    ## 4 Nfkb1 Ddr1    harmonizome_TRANSFAC harmonizome_gr regulatory
    ## 5 Nfkb1 Slc7a11 harmonizome_TRANSFAC harmonizome_gr regulatory
    ## 6 Rela  Ddr1    harmonizome_CHEA     harmonizome_gr regulatory
