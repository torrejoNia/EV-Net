# Comparison with NicheNet

Runs both use cases through nichenetr with NicheNet's own ligand-target matrix and
through EV-Net with the EV cargo-target matrix, using the same gene set, background
genes and EV cargo list (mouse; NicheNet v2 networks, Zenodo 7074291).

**Result in short:** for the ligands both tools can score, the two give similar
rankings. The difference between the tools is coverage: NicheNet can score only the
few EV cargo that are ligands with an expressed receptor, while EV-Net can score
almost all of them. EV-Net uses nichenetr's scoring code, so nichenetr run on the
EV-Net matrix gives exactly EV-Net's scores.

## Results

**Coverage** (`results/coverage.csv`, `results/coverage.png`)

| | EV cargo list | NicheNet can score | EV-Net can score |
|---|---|---|---|
| Use case 1 (prediabetic gut EVs → Kupffer cells) | 284 | 7 (2%) | 275 (97%) |
| Use case 2 (LPS-treated BV2 EVs → BV2 cells) | 37 | 4 (11%) | 34 (92%) |

"Can score" means: in the matrix and passing each tool's usual filter (NicheNet:
ligands whose receptor is expressed in the recipient cells; EV-Net: network nodes
with a signalling or regulatory link to a gene expressed in the recipient cells).
In the NicheNet matrix at all: 9 of 284 and 4 of 37.

**Agreement on shared ligands** (`results/agreement.csv`,
`results/agreement_shared_ligands.png`, `results/activities_nichenet_vs_evnet.csv`)

| | Ligands scored by both | Spearman correlation of `aupr_corrected` | Best AUROC, NicheNet | Best AUROC, EV-Net |
|---|---|---|---|---|
| Use case 1 | 7 | 0.89 | 0.545 | 0.567 |
| Use case 2 | 4 | 0.80 | 0.527 | 0.538 |

The shared ligands rank lower in EV-Net (e.g. Calr: 6th of 7 in NicheNet, 135th
of 275 in EV-Net) because EV-Net ranks them among all EV cargo. Of EV-Net's top 30
EV cargo, 3 can be scored by NicheNet in each use case. With so few shared ligands,
the correlations are only indicative.

**Matrix similarity** (`results/matrix_similarity_per_ligand.csv`). All 1,287
NicheNet mouse ligands are also EV-Net columns. The per-ligand Pearson correlation
between the two matrices has a median of 0.83 (IQR 0.72–0.91); one ligand (Igfl3)
has an all-zero column in both. Using more seeds does not change a ligand's column
(the `ltf_cutoff` quantile is applied per seed); the columns differ because of the
build settings: EV-Net used nichenetr's defaults (`damping_factor = 0.5`,
`ltf_cutoff = 0.99`), while NicheNet's published matrix was built on the same
networks with the settings from NicheNet's own parameter optimisation
(`damping_factor = 0.789`, `ltf_cutoff = 0.926`; rebuilding NicheNet ligand
columns with these values reproduces the published matrix exactly).

**Same code** (`results/same_code_check.csv`). nichenetr's
`predict_ligand_activities()` on the EV-Net matrix gives scores identical to
`EVNet::predict_EV_cargo_activities()` for all 275 (use case 1) and 34 (use case 2)
EV cargo.

## Reproduce

From the root of the repository (needs about 6 GB of free RAM):

```sh
NICHENETR_PATH=/path/to/nichenetr/source Rscript additional_experiments/nichenet_comparison/compare_nichenet.R
```

`NICHENETR_PATH` is only needed if nichenetr is not installed (results above: nichenetr
2.2.1.1). Large files are downloaded from Zenodo once into the EV-Net cache folder, or
into the folder given in `EVNET_CACHE`.

| File | Description |
|---|---|
| `compare_nichenet.R` | The analysis |
| `inputs/use_case_1_inputs.rds` | Use case 1 EV cargo list, gene set, background and expressed genes, produced by the use case 1 tutorial (the Seurat steps); use case 2 inputs are downloaded from Zenodo by the script |
| `results/` | Tables and figures (PNG and PDF) |
