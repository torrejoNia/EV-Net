# Parameter sensitivity

How much do the EV cargo rankings depend on the two settings used to build the EV
cargo-target matrix: the damping factor of the random walk and `ltf_cutoff`?
(Reviewer 3, points II and VII; Joeri Sleegers' suggestion to compare the outcomes,
not the raw matrices.)

For the EV cargo of each mouse use case, the matrix columns are recomputed exactly as
in nichenetr's `construct_ligand_target_matrix()` for 30 settings (damping factor
0.1, 0.3, 0.5, 0.7, 0.789, 0.9 × `ltf_cutoff` 0.9, 0.926, 0.95, 0.99, 0.999), and the
EV cargo are ranked again with `predict_EV_cargo_activities()`. The grid includes the
EV-Net default (0.5, 0.99) and NicheNet's optimised values (0.789, 0.926). In all three
use cases, the default setting reproduces the deposited EV-Net matrix exactly (maximum
difference 0).

**Result in short:** across damping factors 0.1–0.9 and `ltf_cutoff` 0.9–0.99, the
rankings stay close to the default ones (median Spearman correlation 0.83–0.92) and
the top-ranked EV cargo stay at the top. Only the most extreme cutoff tested,
`ltf_cutoff` = 0.999 (keeping 0.1% of each seed's propagation scores), changes the
rankings substantially. The prediction accuracy (best AUROC) hardly changes with the
settings, so the conclusions about how informative each use case is do not depend on
them.

## Results

`results/summary_all_use_cases.csv`, `results/use_case_*_summary.csv`,
`results/use_case_*_activities.csv` (all rankings), figure
`results/sensitivity_rankings.png` (and `.pdf`).

**Spearman correlation of the EV cargo ranking with the default ranking**

| | `ltf_cutoff` 0.9–0.99, all damping factors: median (minimum) | `ltf_cutoff` 0.999 | NicheNet's optimised values (0.789, 0.926) | Best AUROC across settings (`ltf_cutoff` ≤ 0.99) |
|---|---|---|---|---|
| Use case 1 (491 EV cargo; Ferreira et al.'s list) | 0.92 (0.77) | 0.26–0.41 | 0.86 | 0.557–0.586 |
| Use case 2 (34 EV cargo) | 0.83 (0.72) | 0.15–0.47 | 0.87 | 0.521–0.545 |
| Use case 3 (42 EV cargo) | 0.85 (0.60) | 0.42–0.49 | 0.70 | 0.557–0.566 |

**Ranks of the highlighted EV cargo** (`ltf_cutoff` ≤ 0.99: best–worst rank)

| EV cargo | Use case | Default | NicheNet's optimised values | Best–worst |
|---|---|---|---|---|
| Dph1 | 1 | 1 | 2 | 1–5 |
| Plac8 | 1 | 2 | 3 | 2–5 |
| Paip1 | 1 | 3 | 4 | 2–6 |
| Psmd5 | 1 | 4 | 36 | 4–47 |
| Scly | 1 | 8 | 1 | 1–15 |
| Mtdh | 2 | 1 | 1 | 1–2 |
| Sqstm1 | 2 | 2 | 2 | 1–13 |
| Dbnl | 2 | 3 | 3 | 2–3 |
| Slc11a1 | 3 | 1 | 1 | 1–1 |
| Actb | 3 | 2 | 2 | 2–5 |
| Zfp60 | 3 | 3 | 21 | 2–35 |

Most top-ranked EV cargo keep their position across settings. The most sensitive are
Zfp60 (use case 3), whose 1,115 regulatory links come from a single ChIP-derived
source, and Psmd5 (use case 1): their rank depends on how much of the propagation
reaches other regulators. With NicheNet's optimised values, Scly ranks first in use
case 1.

## Reproduce

From the root of the repository, one use case at a time (a few minutes each; the
EV-Net matrix is loaded only for the final check):

```sh
Rscript additional_experiments/parameter_sensitivity/sensitivity.R use_case_2
Rscript additional_experiments/parameter_sensitivity/sensitivity.R use_case_3
Rscript additional_experiments/parameter_sensitivity/sensitivity.R use_case_1
Rscript additional_experiments/parameter_sensitivity/summary.R
```

`inputs/` contains the gene set, background genes and EV cargo of each use case, as in
the tutorials (use case 2 with unique background genes; use case 3 from the DESeq2
analysis of the GEO count table).
