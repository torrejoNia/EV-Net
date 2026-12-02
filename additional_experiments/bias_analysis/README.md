# Bias analysis

Do EV cargo activity scores reflect the EV cargo's position in the prior knowledge
network, its annotation as a transcriptional regulator, or how well studied it is? (Reviewer 3,
point VIII.) The script relates the use case activity scores (`aupr_corrected`, as
computed in the tutorials) to the annotation returned by `annotate_EV_cargo()`.

**Result in short:** transcriptional regulators do not score higher overall, and the top five
EV cargo of use case 1 are not transcriptional regulators at all: they score only through
signalling. There is a weak association with the number of signalling links and
with PubMed citations (Spearman rho about 0.2 in use case 1), so a mild hub and
popularity bias remains, as in NicheNet. Some highlighted EV cargo do score through
their own regulatory links from a single data source (SCLY: ChIP, MTDH: gene
perturbation), which `annotate_EV_cargo()` now makes visible.

## Results

**Correlation of `aupr_corrected` with the annotation** (`results/correlations.csv`, Spearman)

| | Use case 1 (275 EV cargo) | Use case 2 (34 EV cargo) |
|---|---|---|
| Regulatory targets (gr out-degree) | 0.02 (p = 0.77) | 0.28 (p = 0.11) |
| Signalling links out | 0.20 (p = 0.0007) | 0.35 (p = 0.04) |
| Signalling links in | 0.15 (p = 0.01) | 0.25 (p = 0.15) |
| Regulatory data sources | 0.02 (p = 0.79) | 0.21 (p = 0.22) |
| PubMed citations | 0.22 (p = 0.0003) | 0.15 (p = 0.41) |

**Transcriptional regulators vs other EV cargo** (`results/transcriptional_regulators.csv`)

| | Use case 1 | Use case 2 |
|---|---|---|
| Transcriptional regulators among the EV cargo | 73 of 275 | 12 of 34 |
| Median `aupr_corrected`, regulators vs others | 0.0083 vs 0.0084 (Wilcoxon p = 0.47) | 0.0019 vs 0.0011 (p = 0.19) |
| Transcriptional regulators in the top 30 (expected by chance) | 14 (8.0) | 10 (10.6) |
| ... with a single regulatory data source | 6 | 6 |

**Top-ranked EV cargo** (`results/activities_annotated.csv`): in use case 1, the top
five (Ifi35, Iars2, Gbp2, Rnpep, Psmb3) have no regulatory links; Scly (6th) has
1,859 regulatory targets, all from one ChIP-derived source (harmonizome_CHEA). In use
case 2, the top two (Mtdh, Sqstm1) are transcriptional regulators through gene perturbation
signatures (harmonizome_GEO_GENE).

Figure: `results/activity_vs_regulatory_targets.png` (and `.pdf`).

## Reproduce

From the root of the repository (no large downloads; uses the bundled annotation):

```sh
Rscript additional_experiments/bias_analysis/bias_analysis.R
```

`inputs/` contains the use case activity scores, computed with the tutorial code.
