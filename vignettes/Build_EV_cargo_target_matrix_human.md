This vignette documents how the human EV cargo-target matrix used by
EV-Net (Zenodo record [19673145](https://zenodo.org/records/19673145))
was built, so that it can be regenerated or extended.

**Relationship to NicheNet.** The matrix is built with the NicheNet
procedure (Browaeys et al., 2020, *Nature Methods*) on the NicheNet v2
prior knowledge networks, without changing the algorithm: a personalized
PageRank (PPR) on the ligand-receptor + signalling network gives a
seed-to-signalling-node matrix, which is multiplied by the gene
regulatory matrix to obtain seed-to-target regulatory potential scores.
The difference with NicheNet is the **set of seeds**: NicheNet uses only
ligands, whereas EV-Net uses every node of the signalling network and
every transcriptional regulator, so that any protein or transcript found in EV
cargo can be scored.

The chunks are not evaluated when this page is rendered. Sections 0 to 4
build the matrix; section 5 contains exploratory analyses of the
direction of the signal.

### 0. Load packages

Only dplyr is attached; igraph and Matrix functions are called with
`::`.

    library(dplyr)

### 1. Helper functions from nichenetr

These three functions are copied unchanged from
[nichenetr](https://github.com/saeyslab/nichenetr)
(`R/supporting_functions.R`; GPL-3, © the nichenetr authors).

`PPR_wrapper()` runs the personalized PageRank for one seed and then
sets to 0 all scores at or below the `ppr_cutoff` quantile, so only the
strongest seed-to-signalling-node scores are kept.

    PPR_wrapper = function(ligand,E,G,delta,id2allgenes,ppr_cutoff) {
      partial_matrix = lapply(ligand,single_ligand_ppr_wrapper,E,G,delta,id2allgenes)
      ppr_matrix = matrix(unlist(partial_matrix), ncol = length(E), byrow = TRUE)
      if (delta == 0 & is.null(ppr_cutoff)){
        ppr_cutoff = 0
      }
      # put cutoff
      if (ppr_cutoff > 0){
        ppr_matrix_TRUE = apply(ppr_matrix,1,function(x){x <= quantile(x,ppr_cutoff)}) %>% t()
        ppr_matrix[ppr_matrix_TRUE] = 0
      }
      # if multiple ligands: total ligand-tf score = maximum score a particular ligand-tf interaction; if only one ligand: just the normal score
      return(apply(ppr_matrix, 2, mean))
    }

`single_ligand_ppr_wrapper()` puts the seed in the personalization
vector `E` and returns the PageRank score of every node in the network.

    single_ligand_ppr_wrapper = function(l,E,G,delta,id2allgenes){
      # set ligand as seed in preference vector E
      E[id2allgenes[l]] = 1
      return(igraph::page_rank(G, algo = c("prpack"), vids = igraph::V(G),directed = TRUE, damping = delta, personalized = E) %>% .$vector)
    }

`SPL_wrapper()` is nichenetr’s shortest-path alternative to PPR. It is
not used to build the EV-Net matrix and is kept only for reference.

    SPL_wrapper = function(ligand,G,id2allgenes,spl_cutoff) {
      # calculate spl distance between ligand and every other node in graph
      distances = igraph::distances(graph = G, v = id2allgenes[ligand], to = igraph::V(G),mode = "out")
      # the shorter the better
      # change na and infinite predictions to -1 in order to later replace them by the maximum (= no probability)
      distances[is.nan(distances)] = -1
      distances[is.infinite(distances)] = -1

      distances[distances == -1] = max(distances)

      # reverse distances to weights: short distance: high weight
      spl_matrix = max(distances) - distances

      if (spl_cutoff > 0){
        spl_matrix_TRUE = apply(spl_matrix,1,function(x){x <= quantile(x,spl_cutoff)}) %>% t()
        spl_matrix[spl_matrix_TRUE] = 0
      }

      spl_vector = apply(spl_matrix, 2, mean)
      return(spl_vector)
    }

### 2. Load the NicheNet v2 networks

NicheNet v2 human networks from Zenodo record
[7074291](https://zenodo.org/records/7074291) (version 21-12-2021).
`weighted_networks` contains the weighted ligand-receptor + signalling
network (`lr_sig`) and the weighted gene regulatory network (`gr`),
which are used to build the matrix. The unweighted `lr_network`,
`sig_network` and `gr_network` are used to define the seeds and for the
annotations in section 5.

    weighted_networks <- readRDS(url("https://zenodo.org/records/7074291/files/weighted_networks_nsga2r_final.rds"))
    #ligand_tf_matrix <- readRDS(url("https://zenodo.org/records/7074291/files/ligand_tf_matrix_nsga2r_final_mouse.rds"))

    lr_network <- readRDS(url("https://zenodo.org/records/7074291/files/lr_network_human_21122021.rds"))
    sig_network <- readRDS(url("https://zenodo.org/records/7074291/files/signaling_network_human_21122021.rds"))
    gr_network <- readRDS(url("https://zenodo.org/records/7074291/files/gr_network_human_21122021.rds"))

### 3. Seeds and parameters

The seeds are every source and target node of the ligand-receptor +
signalling network plus every transcriptional regulator: these are the molecules
that can be scored as EV cargo. The object is still called `ligands`, as
in nichenetr, so that the rest of the code does not need to change.

`damping_factor` (0.5) and `ltf_cutoff` (0.99) start from NicheNet’s
recommended values (the defaults of `construct_ligand_target_matrix()`).
Other values were tested and did not change the results substantially.

    ligands <- unique(c(weighted_networks[["lr_sig"]][["from"]],
                                  weighted_networks[["lr_sig"]][["to"]],
                                  gr_network$from))

    damping_factor <- 0.5
    ltf_cutoff <- 0.99

### 4. Build the matrix

The matrix is built in five steps that follow nichenetr’s
`construct_ligand_target_matrix()`.

**Step 1.** Take the weighted ligand-receptor + signalling network and
the weighted gene regulatory network.

    ligand_signaling_network = weighted_networks$lr_sig
    regulatory_network = weighted_networks$gr

**Step 2.** Give every gene in both networks an integer ID
(`id2allgenes`), needed to build sparse matrices.

    allgenes = c(ligand_signaling_network$from, ligand_signaling_network$to, regulatory_network$from, regulatory_network$to) %>% unique() %>% sort()
    allgenes_integer = allgenes %>% factor() %>% as.numeric()
    allgenes_id_tbl = data.frame(allgenes,allgenes_integer) %>% as_tibble()
    mapper = function(df, value_col, name_col) setNames(df[[value_col]], df[[name_col]])
    id2allgenes = mapper(allgenes_id_tbl,"allgenes_integer","allgenes")

**Step 3.** Build the seed-to-signalling-node matrix (`ltf_matrix`).
First, convert the weighted signalling network into a sparse adjacency
matrix:

    ligand_signaling_network = ligand_signaling_network %>% mutate(from_allgenes = id2allgenes[from], to_allgenes = id2allgenes[to]) %>% arrange(from_allgenes) %>% dplyr::select(from_allgenes,to_allgenes,weight)
    ligand_signaling_network_matrix = Matrix::sparseMatrix(ligand_signaling_network$from_allgenes %>% as.integer, ligand_signaling_network$to_allgenes %>% as.integer, x=ligand_signaling_network$weight %>% as.numeric, dims = c(length(allgenes), length(allgenes)))

Then run one personalized PageRank per seed. This is the slow step
(about one night for all seeds). Each row of `ltf_matrix` is a seed and
each column a gene.

    signaling_igraph = igraph::graph_from_adjacency_matrix(ligand_signaling_network_matrix, weighted=TRUE, mode="directed")
    E = rep(0,times = length(igraph::V(signaling_igraph)))
    complete_matrix = lapply(ligands,PPR_wrapper,E,signaling_igraph,damping_factor,id2allgenes,ltf_cutoff)
    ltf_matrix = matrix(unlist(complete_matrix), ncol = length(igraph::V(signaling_igraph)), byrow = TRUE)

    rownames(ltf_matrix) = sapply(ligands,function(x){paste0(x,collapse = "-")})
    colnames(ltf_matrix) = allgenes

Save intermediate objects (do not run as part of the build: some of
these objects are only created further down).

    save(ltf_matrix, file="ltf_matrix_EVNet_human.Rdata")
    save(grn_matrix, file="grn_matrix_EVNet_human.Rdata")
    save(ligand_to_target, file="ligand_to_target_NotTransposed_EVNet_human.Rdata")
    save(complete_matrix, file="complete_matrix_EVNet.Rdata")
    save(ltf_no_zero_var, file="ltf_no_zero_var_EVNet_newHyper.Rdata")

**Step 4.** Build the gene regulatory matrix (`grn_matrix`: regulators
in rows, target genes in columns). Steps 1 and 2 are repeated first,
because `ligand_signaling_network` was overwritten in step 3.

    ligand_signaling_network = weighted_networks$lr_sig
    regulatory_network = weighted_networks$gr

    allgenes = c(ligand_signaling_network$from, ligand_signaling_network$to, regulatory_network$from, regulatory_network$to) %>% unique() %>% sort()
    allgenes_integer = allgenes %>% factor() %>% as.numeric()
    allgenes_id_tbl = data.frame(allgenes,allgenes_integer) %>% as_tibble()
    mapper = function(df, value_col, name_col) setNames(df[[value_col]], df[[name_col]])
    id2allgenes = mapper(allgenes_id_tbl,"allgenes_integer","allgenes")

Convert the weighted gene regulatory network into a sparse matrix:

    regulatory_network = regulatory_network %>% mutate(from_allgenes = id2allgenes[from], to_allgenes = id2allgenes[to]) %>% arrange(from_allgenes) %>% dplyr::select(from_allgenes,to_allgenes,weight)
    grn_matrix = Matrix::sparseMatrix(regulatory_network$from_allgenes %>% as.integer, regulatory_network$to_allgenes %>% as.integer, x=regulatory_network$weight %>% as.numeric, dims = c(length(allgenes), length(allgenes)))

    rownames(grn_matrix) = allgenes
    colnames(grn_matrix) = allgenes

**Step 5.** Multiply both matrices to obtain the seed-to-target
regulatory potential scores.

    ligand_to_target = (ltf_matrix %*% grn_matrix)

Convert to a regular matrix and transpose it, so that seeds (EV cargo)
are in columns and target genes in rows, the format that EV-Net
functions expect.

    ligand_to_target <- ligand_to_target %>% as.matrix()
    ligand_to_target <- t(ligand_to_target)

Save the EV cargo-target matrix.

    save(ligand_to_target, file="EV_cargo_target_matrix_human.Rdata")

### 5. Exploratory analyses: direction of the signal

These chunks are not needed to build the matrix. They check whether,
when non-ligand nodes are used as seeds, the signal flows downstream
(towards transcriptional regulators) rather than back towards ligands. A cleaned-up
version of these analyses is in
`additional_experiments/signal_directionality_experiment`.

**Annotations.** Label every protein by the network(s) it appears in.

    # Step 1: Extract unique protein names from each network (from and to columns)
    lr_proteins <- unique(c(lr_network$from, lr_network$to))
    sig_proteins <- unique(c(sig_network$from, sig_network$to))
    gr_proteins <- unique(c(gr_network$from, gr_network$to))

    # Step 2: Get all proteins involved in any network
    all_proteins <- unique(c(lr_proteins, sig_proteins, gr_proteins))

    # Step 3: Create a data frame for annotation
    protein_annotation <- data.frame(
      protein = all_proteins,
      in_lr = all_proteins %in% lr_proteins,
      in_sig = all_proteins %in% sig_proteins,
      in_gr = all_proteins %in% gr_proteins
    )

    # Step 4: Assign categories based on network presence
    protein_annotation$category <- with(protein_annotation, 
      ifelse(in_lr & !in_sig & !in_gr, "lr_network only",
      ifelse(!in_lr & in_sig & !in_gr, "sig_network only",
      ifelse(!in_lr & !in_sig & in_gr, "gr_network only",
      ifelse(in_lr & in_sig & !in_gr, "lr_network and sig_network",
      ifelse(in_lr & !in_sig & in_gr, "lr_network and gr_network",
      ifelse(!in_lr & in_sig & in_gr, "sig_network and gr_network",
      ifelse(in_lr & in_sig & in_gr, "present in all networks", 
             "unknown")))))))
    )

**Intermediary proteins.** Proteins that appear only in the signalling
network and are sources but never targets there.

    # 1. Get proteins in the category "sig_network only"
    sig_only_proteins <- protein_annotation %>%
      filter(category == "sig_network only") %>%
      pull(protein)

    # 2. Get unique sources and targets from the signalling network
    sig_from <- unique(sig_network$from)
    sig_to <- unique(sig_network$to)

    # 3. Check which sig_only_proteins are in 'from' but not in 'to'
    sig_only_sources_not_targets <- sig_only_proteins[sig_only_proteins %in% sig_from & !(sig_only_proteins %in% sig_to)]

    # 4. View the result
    sig_only_sources_not_targets

**Alternative annotation (do not run).** Uses
`infer_supporting_datasources()` and an `active_signaling_network`
object, which are not defined in this vignette.

    data_source_network <- infer_supporting_datasources(signaling_graph_list = active_signaling_network,
                                                        lr_network = lr_network, sig_network = sig_network, gr_network = gr_network)
    head(data_source_network) 

    specific_annotation_tbl <- bind_rows(tibble((gene = lr_network$from) %>% unique() %>% setdiff(ligands) %>% intersect(lr_network$to %>% unique()), annotation = "ligand"),
      
      tibble((gene = lr_network$to) %>% unique() %>% setdiff(ligands) %>%
        intersect(lr_network$to %>% unique()), annotation = "receptor"))
        
        #intersect(gr_network$from %>% unique()) %>% setdiff(c(data_source_network$from, data_source_network$to) %>% unique() %>% intersect(lr_network$to %>% unique())),annotation = "transcriptional regulator")
    #)
    non_specific_annotation_tbl <- tibble(gene = c(data_source_network$from, data_source_network$to) %>% unique() %>% setdiff(specific_annotation_tbl$gene), annotation = "signaling mediator")

**Assessment 1: Directional Flow Index (DFI) for intermediary
proteins.** For each intermediary protein used as a seed, DFI =
downstream score / (downstream score + upstream score), where the
downstream score is the sum of PPR scores on gene regulatory network
nodes and the upstream score the sum on ligand-receptor network nodes. A
DFI close to 1 means that the signal flows downstream.

Rebuild the signalling graph with gene names as vertex names:

    signaling_igraph <- igraph::graph_from_adjacency_matrix(
      ligand_signaling_network_matrix,
      weighted = TRUE,
      mode = "directed"
    )

    # Set vertex names using allgenes
    igraph::V(signaling_igraph)$name <- allgenes

Run the PPR from each intermediary protein:

    # Initialize the seed vector E (same for each call, will get overwritten inside the function)
    names(E) <- names(id2allgenes)


    # Compute PPR vectors for each protein in the sig_only_sources_not_targets list
    ppr_results <- lapply(sig_only_sources_not_targets, function(l) {
      E_copy <- E
      single_ligand_ppr_wrapper(l, E_copy, signaling_igraph, damping_factor, id2allgenes)
    })

    # Optionally name the list
    names(ppr_results) <- sig_only_sources_not_targets

DFI for one protein (the second in the list), as an example:

    # Extract the first PPR vector from your list (you can loop this later!)
    ppr_vec <- as.numeric(ppr_results[[2]])
    names(ppr_vec) <- names(ppr_results[[2]]) 

    # Subset protein_annotation to only include those present in ppr_vec
    protein_annotation_ordered <- protein_annotation[match(names(ppr_vec), protein_annotation$protein), ]

    # Drop NA entries, if any
    protein_annotation_ordered <- na.omit(protein_annotation_ordered)

    # Sanity check: do names match
    stopifnot(all(protein_annotation_ordered$protein == names(ppr_vec)))

    # Create named category vector
    protein_categories <- protein_annotation_ordered$category
    names(protein_categories) <- protein_annotation_ordered$protein
    # Define which categories represent the "downstream" and "upstream" groups
    downstream_categories <- c("gr_network only", "sig_network and gr_network")
    upstream_categories   <- c("lr_network only", "lr_network and sig_network") # optionally keep this flexible

    downstream_score <- sum(ppr_vec[names(ppr_vec) %in% names(protein_categories[protein_categories %in% downstream_categories])])
    upstream_score   <- sum(ppr_vec[names(ppr_vec) %in% names(protein_categories[protein_categories %in% upstream_categories])])

    # Compute Directional Flow Index (DFI)
    directional_flow_index <- downstream_score / (downstream_score + upstream_score)

The same calculation for all intermediary proteins:

    DFI_list <- lapply(ppr_results, function(ppr_vec) {
      names(ppr_vec) <- names(ppr_vec)  # ensure names are intact

      # Match annotation
      protein_annotation_ordered <- protein_annotation[match(names(ppr_vec), protein_annotation$protein), ]
      protein_annotation_ordered <- na.omit(protein_annotation_ordered)

      if (nrow(protein_annotation_ordered) == 0) return(NA)

      protein_categories <- protein_annotation_ordered$category
      names(protein_categories) <- protein_annotation_ordered$protein

      downstream_score <- sum(ppr_vec[names(ppr_vec) %in% names(protein_categories[protein_categories %in% downstream_categories])])
      upstream_score   <- sum(ppr_vec[names(ppr_vec) %in% names(protein_categories[protein_categories %in% upstream_categories])])

      # Return DFI
      dfi <- downstream_score / (downstream_score + upstream_score)
      return(dfi)
    })

    # Convert to named vector if you know the starting proteins
    names(DFI_list) <- sig_only_sources_not_targets

**Categories reached from one intermediary protein.** Counts how many of
the nodes reached (score &gt; 0) fall into each network category.

    # Choose a single starting node to inspect
    i <- 4  # or any number from 1 to 8, depending on your list
    starting_node <- names(ppr_results)[i]
    cat("Analyzing:", starting_node, "\n")

    # Get the PPR vector for this starting node
    ppr_vec <- ppr_results[[i]]
    names(ppr_vec) <- names(ppr_results[[i]])  # enforce correct names

    # Check what names we're working with
    cat("Example target names:\n")
    print(head(names(ppr_vec)))

    # Get visited nodes (those with score > 0)
    visited_nodes <- names(ppr_vec)[ppr_vec > 0]
    cat("Visited nodes:", length(visited_nodes), "\n")

    # Make sure these nodes have known categories
    valid_nodes <- visited_nodes[visited_nodes %in% names(protein_categories)]
    cat("Visited nodes with annotation:", length(valid_nodes), "\n")

    # Inspect some of them
    print(head(valid_nodes))
    print(protein_categories[valid_nodes[1:5]])

    # Count by category
    visited_categories <- protein_categories[valid_nodes]
    category_counts <- table(factor(visited_categories, levels = unique(protein_annotation$category)))
    print(category_counts)

**PPR score per category for every intermediary protein.** Sum of the
PPR scores over the nodes of each category.

    # Get the list of starting node names
    starting_nodes <- names(ppr_results)

    # Make sure protein categories are named correctly
    protein_categories <- protein_annotation$category
    names(protein_categories) <- protein_annotation$protein

    # Compute PPR score sums per category for each starting node
    score_by_category_list <- lapply(seq_along(ppr_results), function(i) {
      ppr_vec <- ppr_results[[i]]
      names(ppr_vec) <- names(ppr_vec)  # Ensure names are kept

      # Keep only nodes with known annotation
      valid_nodes <- names(ppr_vec)[names(ppr_vec) %in% names(protein_categories)]

      valid_scores <- ppr_vec[valid_nodes]
      valid_categories <- protein_categories[valid_nodes]

      # Sum scores per category
      category_sums <- tapply(valid_scores, valid_categories, sum)

      # Reorder to fixed category order (optional)
      category_sums[unique(protein_annotation$category)]
    })

    # Combine all into a data frame
    category_score_df <- do.call(rbind, score_by_category_list)
    rownames(category_score_df) <- starting_nodes

    # Show results
    print(round(category_score_df, 4))

Heatmap of these scores (requires the pheatmap package, which is not
loaded above):

    score_matrix <- as.matrix(category_score_df)

    heatmap <- pheatmap(score_matrix,
             cluster_rows = TRUE,
             cluster_cols = TRUE,
             scale = "row",  # Normalize scores per protein (row)
             display_numbers = TRUE,
             fontsize_row = 10,
             fontsize_col = 10,
             main = "PPR Score Sum per Category per Protein")

**Check:** are the intermediary proteins in the graph, and how many
edges do they have?

    # Are the intermediary proteins present in the graph?
    intermediary_present <- sig_only_sources_not_targets %in% names(igraph::V(signaling_igraph))
    print(intermediary_present)

    # Check the degree (number of edges) for each intermediary node
    intermediary_degrees <- igraph::degree(signaling_igraph, v = sig_only_sources_not_targets, mode = "all")
    print(intermediary_degrees)

    # Check neighbors of the first intermediary protein
    intermediary <- sig_only_sources_not_targets[1]
    neighbors <- igraph::neighbors(signaling_igraph, intermediary, mode = "out")  # outgoing edges
    print(neighbors)

**Check 2:** set the vertex names again and an alternative DFI
calculation.

    igraph::V(signaling_igraph)$name <- allgenes

    # Compute DFI
    sum_downstream <- sum(ppr_results[protein_annotation_ordered$category %in% downstream_categories], na.rm = TRUE)
    sum_upstream   <- sum(ppr_results[protein_annotation_ordered$category %in% upstream_categories], na.rm = TRUE)

    directional_flow_index <- sum_downstream / (sum_downstream + sum_upstream + 1e-6)

**Assessment 2: signal per category from `ltf_matrix`.** For every seed
(row of `ltf_matrix`), sum its scores over the genes of each network
category.

    # Make sure the column names of the PPR matrix match the protein_annotation
    all(colnames(ltf_matrix) %in% protein_annotation$protein)  # Should return TRUE

    # Reorder annotation to match column order of matrix
    protein_annotation_ordered <- protein_annotation[match(colnames(ltf_matrix), protein_annotation$protein), ]

    # Optional: check order alignment
    stopifnot(all(protein_annotation_ordered$protein == colnames(ltf_matrix)))

    # Sum signal per category for each pseudoligand (row in the matrix)
    category_signal <- t(apply(ltf_matrix, 1, function(row_scores) {
      tapply(row_scores, protein_annotation_ordered$category, sum)
    }))

    # Convert to data frame for visualization
    category_signal_df <- as.data.frame(category_signal)
    category_signal_df$pseudoligand <- rownames(ltf_matrix)

Transpose `ltf_matrix` (seeds in columns) for the PCA below:

    ltf_matrix <- t(ltf_matrix)

**PCA of visited nodes by category.** A finer annotation that also
splits ligand-receptor network nodes by direction: `lr_from_only` (only
ligands), `lr_to_only` (only receptors) and `lr_both`.

    # Step 1: Extract unique protein names
    lr_proteins <- unique(c(lr_network$from, lr_network$to))
    sig_proteins <- unique(c(sig_network$from, sig_network$to))
    gr_proteins <- unique(c(gr_network$from, gr_network$to))

    # Step 2: Combine all unique proteins
    all_proteins <- unique(c(lr_proteins, sig_proteins, gr_proteins))

    # Step 3: Create annotation dataframe
    protein_annotation <- data.frame(
      protein = all_proteins,
      in_lr = all_proteins %in% lr_proteins,
      in_sig = all_proteins %in% sig_proteins,
      in_gr = all_proteins %in% gr_proteins
    )

    # Step 4: Directionality-based subsets for LR
    lr_from_only <- setdiff(lr_network$from, lr_network$to)
    lr_to_only   <- setdiff(lr_network$to, lr_network$from)
    lr_both      <- intersect(lr_network$from, lr_network$to)

    # Step 5: Assign mutually exclusive categories
    protein_annotation$category <- ifelse(protein_annotation$protein %in% lr_from_only, "lr_from_only",
                                   ifelse(protein_annotation$protein %in% lr_to_only, "lr_to_only",
                                   ifelse(protein_annotation$protein %in% lr_both, "lr_both",
                                   ifelse(protein_annotation$in_lr & !protein_annotation$in_sig & !protein_annotation$in_gr, "lr_network only",
                                   ifelse(!protein_annotation$in_lr & protein_annotation$in_sig & !protein_annotation$in_gr, "sig_network only",
                                   ifelse(!protein_annotation$in_lr & !protein_annotation$in_sig & protein_annotation$in_gr, "gr_network only",
                                   ifelse(protein_annotation$in_lr & protein_annotation$in_sig & !protein_annotation$in_gr, "lr_network and sig_network",
                                   ifelse(protein_annotation$in_lr & !protein_annotation$in_sig & protein_annotation$in_gr, "lr_network and gr_network",
                                   ifelse(!protein_annotation$in_lr & protein_annotation$in_sig & protein_annotation$in_gr, "sig_network and gr_network",
                                   "present in all networks")))))))))

    table(protein_annotation$category)

Optional: random subset of 1/10 of the genes in each category, for a
faster PCA.

    #subset of protein_annotation with 1/10 of each category
    subset_annotation <- do.call(rbind, lapply(split(protein_annotation, protein_annotation$category), function(df) {
      n <- max(1, floor(nrow(df) / 10))  # Ensure at least 1 is selected if the group is small
      df[sample(nrow(df), n), ]
    }))

    ltf_matrix_subset <- ltf_matrix[rownames(ltf_matrix) %in% subset_annotation$protein, , drop = FALSE]

    protein_annotation <- protein_annotation[, c(1, 5)]

Remove genes and seeds with zero variance (required by `prcomp()`).
Check whether `ltf_matrix` has been transposed before running this.

On the subset:

    # Step 1: Remove genes (rows) with zero variance
    ltf_no_zero_var_rows <- ltf_matrix_subset[apply(ltf_matrix_subset, 1, function(x) var(x) > 0), ]

    # Step 2: Remove starting nodes (columns) with zero variance
    ltf_no_zero_var <- ltf_no_zero_var_rows[, apply(ltf_no_zero_var_rows, 2, function(x) var(x) > 0)]

On the whole matrix (no subset):

    # Step 1: Remove genes (rows) with zero variance
    ltf_no_zero_var_rows <- ltf_matrix[apply(ltf_matrix, 1, function(x) var(x) > 0), ]

    # Step 2: Remove starting nodes (columns) with zero variance
    ltf_no_zero_var <- ltf_no_zero_var_rows[, apply(ltf_no_zero_var_rows, 2, function(x) var(x) > 0)]

Run the PCA. To save memory, remove `ltf_matrix` before running this.

    pca_result <- prcomp(ltf_no_zero_var, scale. = TRUE)  # scale. = TRUE is usually a good idea

Match the PCA scores with the categories:

    # Ensure matching
    common_genes <- intersect(rownames(ltf_no_zero_var), protein_annotation$protein)

    # Subset PCA scores and annotations
    pca_scores <- pca_result$x[common_genes, ]
    categories <- protein_annotation$category[match(common_genes, protein_annotation$protein)]

Plot the first two components:

    library(ggplot2)

    pca_df <- data.frame(
      PC1 = pca_scores[, 1],
      PC2 = pca_scores[, 2],
      category = categories
    )

    ggplot(pca_df, aes(x = PC1, y = PC2, color = category)) +
      geom_point(alpha = 0.7, size = 2) +
      labs(title = "PCA of Gene Scores (from PPR)", x = "PC1", y = "PC2") +
      theme_minimal()

Category of every gene in the filtered matrix, then the same plot zoomed
in:

    # Step 1: Create a named vector of categories
    gene_category_vector <- setNames(protein_annotation$category, protein_annotation$protein)

    # Step 2: Retrieve category per gene in PCA subset
    your_gene_categories <- gene_category_vector[rownames(ltf_no_zero_var)]

    # Prepare PCA data frame
    pca_df <- as.data.frame(pca_result$x)
    pca_df$category <- your_gene_categories  # Make sure this matches the gene order

    ggplot(pca_df, aes(x = PC1, y = PC2, color = category)) +
      geom_point(alpha = 0.7, size = 2) +
      xlim(c(-3, 15)) +   # adjust values as needed
      ylim(c(-60, 10)) +   # adjust values as needed
      theme_minimal() +
      labs(title = "PCA of visited nodes", x = "PC1", y = "PC2")

Highlight ligands that only send signals (`lr_from_only`):

    ggplot(pca_df, aes(x = PC1, y = PC2, color = category)) +
      geom_point(data = subset(pca_df, category != "lr_from_only"), color = "gray80") +  # other points in gray
      geom_point(data = subset(pca_df, category == "lr_from_only"), color = "red", size = 2) +
      xlim(c(-3, 15)) +   # adjust values as needed
      ylim(c(-60, 10)) +# highlight target group
      labs(title = "PCA highlighting 'lr_from_only' nodes") +
      theme_minimal()

Export results as CSV files:

    write.csv(ltf_no_zero_var, "ltf_no_zero_var_EVNet_hyper.csv", row.names = TRUE)

    write.csv(ligand_target_matrix_nsga2r_final_mouse, "Nichenet_zenodo_matrix.csv", row.names = TRUE)

    write.csv(ltf_no_zero_var, "ltf_no_zero_var_EVNet_hyper.csv", row.names = TRUE)

    write.csv(protein_annotation, "protein_annotation.csv", row.names = TRUE)

**EV-Net matrix restricted to the columns of `ligand_to_target`.**
`EVNet_hyper_target_matrix` is not created in this vignette.

    common_cols <- intersect(colnames(ligand_to_target), colnames(EVNet_hyper_target_matrix))

    EVNet_hyper_target_matrix_ligands <- EVNet_hyper_target_matrix[, common_cols, drop = FALSE]
