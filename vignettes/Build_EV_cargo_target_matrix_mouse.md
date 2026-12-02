This vignette documents how the mouse EV cargo-target matrix used by
EV-Net (Zenodo record [15019664](https://zenodo.org/records/15019664))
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

NicheNet v2 mouse networks from Zenodo record
[7074291](https://zenodo.org/records/7074291) (version 21-12-2021).
`weighted_networks` contains the weighted ligand-receptor + signalling
network (`lr_sig`) and the weighted gene regulatory network (`gr`),
which are used to build the matrix. The unweighted `lr_network`,
`sig_network` and `gr_network` are used to define the seeds and for the
annotations in section 5.

    weighted_networks <- readRDS(url("https://zenodo.org/records/7074291/files/weighted_networks_nsga2r_final_mouse.rds"))
    #ligand_tf_matrix <- readRDS(url("https://zenodo.org/records/7074291/files/ligand_tf_matrix_nsga2r_final_mouse.rds"))

    lr_network <- readRDS(url("https://zenodo.org/records/7074291/files/lr_network_mouse_21122021.rds"))
    sig_network <- readRDS(url("https://zenodo.org/records/7074291/files/signaling_network_mouse_21122021.rds"))
    gr_network <- readRDS(url("https://zenodo.org/records/7074291/files/gr_network_mouse_21122021.rds"))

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

    save(ltf_matrix, file="ltf_matrix_EVNet_newHyper.Rdata")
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

    save(ligand_to_target, file="EV_cargo_target_matrix.Rdata")
