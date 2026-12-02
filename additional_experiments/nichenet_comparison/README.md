# Comparison with NicheNet

Runs the four use cases through nichenetr with NicheNet's own ligand-target matrix and
through EV-Net with the EV cargo-target matrix, using the same gene set, background
genes and EV cargo list (NicheNet v2 networks, Zenodo 7074291; use cases 1–3 mouse,
use case 4 human).

**Result in short:** for the ligands both tools can score, the two give similar
rankings. The difference between the tools is coverage: NicheNet can score only the
few EV cargo that are ligands with an expressed receptor (none of the EV RNA cargo of
use case 3), while EV-Net can score almost all of them. EV-Net uses nichenetr's
scoring code, so nichenetr run on the EV-Net matrix gives exactly EV-Net's scores.

## Results

**Coverage** (`results/coverage.csv`, `results/coverage.png`)

| | EV cargo list | NicheNet can score | EV-Net can score |
|---|---|---|---|
| Use case 1 (prediabetic gut EVs → Kupffer cells; Ferreira et al.'s list) | 548 | 22 (4%) | 491 (90%) |
| Use case 2 (LPS-activated BV2 EVs → BV2 cells) | 37 | 4 (11%) | 34 (92%) |
| Use case 3 (MLP29 EV RNA cargo → 3T3-L1 fibroblasts) | 46 | 0 (0%) | 42 (91%) |
| Use case 4 (M1 macrophage EVs → MV3 melanoma cells; human) | 69 | 7 (10%) | 69 (100%) |

"Can score" means: in the matrix and passing each tool's usual filter (NicheNet:
ligands whose receptor is expressed in the recipient cells; EV-Net: network nodes
with a signalling or regulatory link to a gene expressed in the recipient cells).
In the NicheNet matrix at all: 26 of 548, 4 of 37, 0 of 46 and 9 of 69.

**Agreement on shared ligands** (`results/agreement.csv`,
`results/agreement_shared_ligands.png`, `results/activities_nichenet_vs_evnet.csv`)

| | Ligands scored by both | Spearman correlation of `aupr_corrected` | Best AUROC, NicheNet | Best AUROC, EV-Net |
|---|---|---|---|---|
| Use case 1 | 22 | 0.88 | 0.545 | 0.570 |
| Use case 2 | 4 | 0.80 | 0.527 | 0.538 |
| Use case 3 | 0 | – | – | 0.560 |
| Use case 4 | 7 | 1.00 | 0.755 | 0.752 |

The shared ligands can rank lower in EV-Net because EV-Net ranks them among all EV
cargo. Of EV-Net's top 30 EV cargo, NicheNet can score 2 (use case 1), 3 (use case
2), 0 (use case 3) and 4 (use case 4). With 4–22 shared ligands, the correlations are
only indicative.

**Matrix similarity** (`results/matrix_similarity_per_ligand.csv`). All NicheNet
ligands are also EV-Net columns (1,287 mouse, 1,226 human), and both tools use the same
genes. The per-ligand Pearson correlation between the two matrices has a median of
0.83 in mouse (IQR 0.72–0.91) and 0.86 in human (IQR 0.74–0.93); one ligand per
organism (IGFL3) has an all-zero column in both. Using more seeds does not change a
ligand's column (the `ltf_cutoff` quantile is applied per seed); the columns differ
because of the build settings: EV-Net used nichenetr's defaults
(`damping_factor = 0.5`, `ltf_cutoff = 0.99`), while NicheNet's published matrix was
built on the same networks with the settings from NicheNet's own parameter
optimisation (`damping_factor = 0.789`, `ltf_cutoff = 0.926`; rebuilding NicheNet
ligand columns with these values reproduces the published mouse matrix exactly).

**Same code** (`results/same_code_check.csv`). nichenetr's
`predict_ligand_activities()` on the EV-Net matrix gives scores identical to
`EVNet::predict_EV_cargo_activities()` for all scored EV cargo of the four use cases
(490, 34, 42 and 69; in use case 1, REEP5 has no predicted target among the background
genes).

## Reproduce

From the root of the repository (needs about 9 GB of free RAM; mouse and human are
processed one after the other, 7 minutes in total):

```sh
NICHENETR_PATH=/path/to/nichenetr/source Rscript additional_experiments/nichenet_comparison/compare_nichenet.R
```

`NICHENETR_PATH` is only needed if nichenetr is not installed (results above: nichenetr
2.2.1.1). Large files are downloaded from Zenodo once into the EV-Net cache folder, or
into the folder given in `EVNET_CACHE`.

| File | Description |
|---|---|
| `compare_nichenet.R` | The analysis |
| `inputs/use_case_1_inputs.rds` | Use case 1 gene set, background and expressed genes, produced by the use case 1 tutorial (the Seurat steps); the EV cargo list is read from `inst/extdata` |
| `inputs/use_case_3_inputs.rds` | Use case 3 gene set and expressed genes (DESeq2 analysis of the GEO count table, as in the tutorial); the EV cargo list is read from `inst/extdata` |
| `inputs/use_case_4_inputs.rds` | Use case 4 human EV cargo (orthologs of the mouse EV cargo), gene set and expressed genes, as in the tutorial |
| `results/` | Tables and figures (PNG and PDF) |

Use case 2 inputs are downloaded from Zenodo by the script and filtered as in the tutorial.
