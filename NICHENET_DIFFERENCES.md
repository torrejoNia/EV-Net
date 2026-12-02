# EV-Net and NicheNet

EV-Net is a fork of [nichenetr](https://github.com/saeyslab/nichenetr), the R
package that implements NicheNet (Browaeys, Saelens & Saeys, 2020, *Nature
Methods* 17, 159–162,
[doi:10.1038/s41592-019-0667-5](https://doi.org/10.1038/s41592-019-0667-5)).
This document describes what EV-Net takes from nichenetr, what it changes, what
it adds and what it leaves out.

## Summary

- **Code.** Every function in EV-Net's `R/` folder is taken from nichenetr
  v2.2.0. The main change to the code is renaming: `ligand` became `EV_cargo` in
  function names, arguments, variables and messages (for example
  `predict_ligand_activities()` became `predict_EV_cargo_activities()`). The
  algorithms and scores are unchanged, except for one bug fix for EV cargo
  without predicted targets (see [Changes to the nichenetr code](#changes-to-the-nichenetr-code)).
- **Model.** EV-Net does not change the NicheNet model either. Its matrices are
  built with the NicheNet procedure (personalized PageRank on the NicheNet v2
  ligand-receptor + signalling network, multiplied by the gene regulatory
  network) and NicheNet's default parameters. The difference is the set of
  **seed nodes**: NicheNet uses only ligands, EV-Net uses every node of the
  signalling network and every transcriptional regulator, so that any protein or transcript
  found in EV cargo can be scored.
- **Scope.** EV-Net keeps only the functions needed for its workflow: predict
  which EV cargo best explain a gene set in recipient cells, find their target
  genes, and visualise the targets and signalling paths.

## Upstream version

| | |
|---|---|
| Upstream package | nichenetr 2.2.0 |
| Upstream commit | [`f9906f3`](https://github.com/saeyslab/nichenetr/commit/f9906f3) (merge of v2.2.0, 5 September 2024) |
| Fork date | September 2024 |
| License | GPL-3 (EV-Net is also GPL-3) |

The copyright holders of the adapted code are listed in `DESCRIPTION`
(`Authors@R`, roles `ctb` and `cph`) and in `inst/COPYRIGHTS`. Each adapted file
in `R/` starts with a header naming the nichenetr file it comes from.

## Why a separate package

- **Stable pairing with the EV-Net matrices.** The EV-Net matrices are large
  files (several GB) with a different set of columns than NicheNet's
  ligand-target matrices. A fork guarantees that the functions and tutorials
  keep working with them, independently of future changes in nichenetr.
- **A smaller, EV-focused interface.** nichenetr covers many workflows built
  around sender and receiver *cell types* (Seurat wrappers, sender-focused and
  sender-agnostic analyses, Differential NicheNet, circos plots, model
  construction and optimisation). In EV-Net the "sender" is a list of EV cargo,
  so most of these workflows do not apply. Keeping only the functions EV-Net uses
  makes the package easier to learn, and the `EV_cargo` naming matches what users
  provide as input.

## What EV-Net adds

- EV cargo-target matrices for **mouse** (Zenodo
  [15019664](https://zenodo.org/records/15019664)) and **human** (Zenodo
  [19673145](https://zenodo.org/records/19673145)), built with every network node
  as a seed.
- Vignettes that document how both matrices are built
  (`vignettes/Build_EV_cargo_target_matrix_mouse.Rmd`, `..._human.Rmd`).
- `load_EV_cargo_target_matrix()`, which downloads either matrix from Zenodo,
  checks it and keeps it in a local cache.
- `load_EV_cargo_tf_matrix()`, which downloads the EV cargo-to-regulator matrices
  (the equivalent of NicheNet's `ligand_tf_matrix`, used by
  `get_EV_cargo_signaling_path()`; Zenodo
  [24734666](https://zenodo.org/records/24734666)), built with
  `data-raw/build_EV_cargo_tf_matrix.R`.
- `annotate_EV_cargo()` and the bundled tables `EV_cargo_annotation_mouse` and
  `EV_cargo_annotation_human`: for every EV cargo, its role in the networks (ligand,
  receptor, transcriptional regulator), its number of links, the type and number of data sources
  behind its regulatory links, and its PubMed citations. Also available through
  `predict_EV_cargo_activities(annotate = "mouse")`.
- EV-focused tutorials (`vignettes/Use_case_*.Rmd`).

## What was kept, and why

### Exported functions (the EV-Net workflow)

| Step | EV-Net function | nichenetr function |
|---|---|---|
| 1. Rank EV cargo by how well they predict the gene set of interest | `predict_EV_cargo_activities()` | `predict_ligand_activities()` |
| 2. Get the target genes of the top EV cargo | `get_weighted_EV_cargo_target_links()` | `get_weighted_ligand_target_links()` |
| 3. Prepare the EV cargo-target heatmap | `prepare_EV_cargo_target_visualization()` | `prepare_ligand_target_visualization()` |
| 3. Draw heatmaps | `make_heatmap_ggplot()` | `make_heatmap_ggplot()` |
| 4. Infer the signalling path from an EV cargo to target genes | `get_EV_cargo_signaling_path()` | `get_ligand_signaling_path()` |
| 4. Format the signalling path as a graph | `diagrammer_format_signaling_graph()` | `diagrammer_format_signaling_graph()` |
| 4. List the data sources that support each interaction in the path | `infer_supporting_datasources()` | `infer_supporting_datasources()` |
| Optional: p-values from random gene sets | `bootstrap_EV_cargo_activity_analysis()`, `calculate_p_value_bootstrap()` | `bootstrap_ligand_activity_analysis()`, `calculate_p_value_bootstrap()` |
| Utility: genes expressed in the recipient cell type(s) (matrix or Seurat object) | `get_expressed_genes()` | same |
| Utility: convert gene symbols between mouse and human, and aliases to official symbols | `convert_mouse_to_human_symbols()`, `convert_human_to_mouse_symbols()`, `convert_alias_to_symbols()` | same |

### Internal functions (needed by the exported ones)

| EV-Net function | nichenetr function | nichenetr file |
|---|---|---|
| `convert_settings_EV_cargo_prediction` | `convert_settings_ligand_prediction` | `R/evaluate_model_ligand_prediction.R` |
| `get_single_EV_cargo_importances` | `get_single_ligand_importances` | `R/evaluate_model_ligand_prediction.R` |
| `get_multi_EV_cargo_importances` | `get_multi_ligand_importances` | `R/evaluate_model_ligand_prediction.R` |
| `convert_gene_list_settings_evaluation` | same | `R/evaluate_model_target_prediction.R` |
| `evaluate_target_prediction` | same | `R/evaluate_model_target_prediction.R` |
| `evaluate_multi_EV_cargo_target_prediction` | `evaluate_multi_ligand_target_prediction` | `R/evaluate_model_target_prediction.R` |
| `evaluate_target_prediction_strict` | same | `R/supporting_functions.R` |
| `classification_evaluation_continuous_pred` | same | `R/supporting_functions.R` |
| `classification_evaluation_categorical_pred` | same | `R/supporting_functions.R` |
| `get_split_auroc` | same | `R/supporting_functions.R` |
| `calculate_auc_iregulon`, `.calcAUC`, `rank_desc` | same | `R/supporting_functions.R` |
| `make_new_setting_EV_cargo_prediction_single_application` | `make_new_setting_ligand_prediction_single_application` | `R/supporting_functions.R` |
| `make_new_setting_EV_cargo_prediction_single_validation` | `make_new_setting_ligand_prediction_single_validation` | `R/supporting_functions.R` |
| `construct_EV_cargo_signaling_df`, `wrappper_visualization`, `get_network_df`, `get_shortest_path_signaling` | `construct_ligand_signaling_df`, same, same, same | `R/supporting_functions.R` |
| `scaling_zscore`, `scaling_modified_zscore`, `mapper` | same | `R/utils.R` |

Note: nichenetr's `predict_ligand_activities(single = FALSE)` (importances from a
multi-ligand classification model) relies on helpers that were never copied to
EV-Net, so this option never worked in EV-Net. It was removed, together with
`get_multi_EV_cargo_importances()`, `evaluate_multi_EV_cargo_target_prediction()` and
`filter_genes_EV_cargo_target_matrix()`; `single = FALSE` now gives a clear error.
The unused `get_weighted_EV_cargo_receptor_links()` was also removed.

### Changes to the nichenetr code

**EV cargo without predicted targets.** When an EV cargo's column in the
EV_cargo-target matrix is constant across the background genes (for example all
zeros, because the cargo never reaches a transcriptional regulator in the network),
nichenetr's `classification_evaluation_continuous_pred()` fills the start of the
precision-recall curve with precision = 1. The AUPR then comes out at about 0.5,
far above any informative cargo, so that cargo is ranked first by
`aupr_corrected`. In EV-Net:

- `classification_evaluation_continuous_pred()` returns `NA` for all scores when
  the prediction is constant, so these cargo are placed last when sorting;
- `predict_EV_cargo_activities()` prints a message listing them.

Scores of all other EV cargo are unchanged. The mouse and human EV cargo-target
matrices each have 106 all-zero columns (0.5% of 19,790 and 0.4% of 24,845; 42
gene names are shared); none of them is among the EV cargo of the use cases. Current nichenetr still has the same code, and the NicheNet v2
ligand-target matrices each have one all-zero column (`IGFL3` in human, `Igfl3` in
mouse), which nichenetr would also rank first.

**P-values from random gene sets.** nichenetr's random gene set test
(`bootstrap_ligand_activity_analysis()`, `calculate_p_value_bootstrap()`) was
restored, with these changes:

- the default number of random gene sets is 1000 instead of 10 (with 10, the
  smallest non-zero p-value is 0.1, so no EV cargo can remain significant after
  correction for multiple testing), and a `seed` argument makes results
  reproducible;
- the p-value is (k + 1) / (n + 1), where k is the number of random gene sets
  scoring at least as high as the gene set of interest, instead of k / n, which
  can return p = 0; a Benjamini-Hochberg adjusted p-value (`p_adj`) is added;
- random gene sets are drawn from expressed genes that are in the background and
  in the matrix, with as many genes in the matrix as the gene set of interest;
- `predict_EV_cargo_activities()` can compute the p-values directly
  (`n_iter`, `seed`, `n_cores` arguments).

This is a random gene set test: it does not randomize the network.

**Low-AUROC warning.** `predict_EV_cargo_activities()` warns when the highest
AUROC among the EV cargo is below 0.6 (0.5 = random) and, if p-values were not
computed, suggests the random gene set test. The threshold is a
rule of thumb, not a statistical test; the top ligands in nichenetr's own
tutorials have AUROCs of about 0.63–0.78.

**Gene symbol conversion.** `convert_mouse_to_human_symbols()`,
`convert_human_to_mouse_symbols()` and `convert_alias_to_symbols()` were restored.
They give the same results as nichenetr, but the default ortholog table is
`version = 2` (`geneinfo_2022`, which matches the NicheNet v2 networks) instead of
nichenetr's `version = 1` (`geneinfo_human`, 2018). Version 2 maps 82% of the
mouse network genes to a human one-to-one ortholog, version 1 maps 78%.

**Expressed genes.** `get_expressed_genes()` was restored. It gives the same
genes as nichenetr (checked on the use case 1 Seurat object), with three fixes:
several cell types can be given to the default method, and cells without
annotation are ignored (nichenetr's `==` comparison fails in both cases); the
Seurat method takes the object as `object`, matching the generic (nichenetr's
`seurat_obj` made calls by name fail); and the fraction of cells is computed with
`Matrix::rowSums()`, which does not convert sparse matrices to dense ones.

**Package dependencies.** nichenetr's dependency list was copied with the code, so
EV-Net required 32 packages, most of them unused (including ComplexHeatmap, which
caused installation problems). EV-Net now imports the packages its code uses plus
Seurat and SeuratObject (so that Seurat objects can always be used), declares the
functions it uses from them (so it no longer fails unless tidyverse is loaded), and
lists the packages needed only by the tutorials (tidyverse, ...) as suggested. `R CMD check` passes without
warnings, and a test suite (`tests/testthat`) runs on GitHub Actions.

### Bundled datasets

All datasets in `data/` are copied from nichenetr: `source_weights_df`,
`optimized_source_weights_df`, `expression_settings_validation`,
`annotation_data_sources`, `geneinfo_human`, `geneinfo_2022`,
`geneinfo_alias_human`, `geneinfo_alias_mouse` and `ncitations`. The NicheNet
v1 networks (`lr_network`, `sig_network`, `gr_network`, from 2018), which
nichenetr itself no longer bundles, were removed. The EV-Net matrices and
tutorials use the NicheNet v2 networks, which the tutorials download from Zenodo
([7074291](https://zenodo.org/records/7074291)).

## What was left out, and why

Rather than listing every function, the nichenetr functionality that EV-Net does
not include is grouped below.

| nichenetr functionality | Examples | Why it is not in EV-Net |
|---|---|---|
| Building the prior model and ligand-target matrices | `construct_weighted_networks()`, `construct_ligand_target_matrix()`, `apply_hub_corrections()`, `add_new_datasource()` | EV-Net provides precomputed matrices built with this procedure on NicheNet's own v2 weighted networks; the build vignettes document how. nichenetr can be used directly to rebuild them. |
| Parameter optimisation and model evaluation | `mlrmbo_optimization()`, `run_nsga2R_cluster()`, `evaluate_model()`, `construct_random_model()`, characterisation and `randomize_*` functions | These tune and validate the model against a gold standard of gene expression datasets from cells treated with known ligands. No comparable collection exists for EV cargo, so EV-Net uses NicheNet's optimised network weights and default parameters. |
| Cell-type-centred workflows | `nichenet_seuratobj_aggregate()` and other Seurat wrappers, sender-focused and sender-agnostic analyses, `generate_prioritization_tables()`, `get_lfc_celltype()`, `calculate_de()` | They prioritise ligands using their expression in sender cell types. In EV-Net the sender is a list of EV cargo measured in vesicles, not a cell type. |
| Differential NicheNet and spatial analyses | `calculate_niche_de()`, `process_niche_de()`, `calculate_spatial_DE()` | They compare cell-cell communication between niches of cell types. |
| Single-cell ligand activities | `predict_single_cell_ligand_activities()`, `normalize_single_cell_ligand_activities()` | Not used in the EV-Net workflow, which scores EV cargo against a gene set. |
| Additional visualisations | `make_circos_plot()`, `make_mushroom_plot()`, `make_line_plot()`, `make_ligand_receptor_lfc_plot()` | They are built around sender and receiver cell types. |
| Popularity-bias analyses | `get_slope_ligand_popularity()`, `get_slope_target_gene_popularity()` | They measure bias across the validation datasets used to build NicheNet. |

## Using the EV-Net matrices with nichenetr

Because the code is the same, the EV-Net matrices can also be used with nichenetr
directly. For example, `nichenetr::predict_ligand_activities()` with an EV-Net
matrix as `ligand_target_matrix` and a list of EV cargo as `potential_ligands`
gives the same scores as `EVNet::predict_EV_cargo_activities()`, except for EV
cargo without predicted targets (see above).
