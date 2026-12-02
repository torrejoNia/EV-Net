# Signalling-only scores

Which EV cargo remain top-ranked when they are scored only through signalling, without
their own gene regulatory links? (Reviewer 3, point VIII; Anaïs Baudot's suggestion to look for candidates without these biases.)

In the NicheNet model, the score of an EV cargo c for a target gene t sums, over all
transcriptional regulators k, the propagation score of c to k (`ltf[c, k]`, after `ltf_cutoff`)
times the regulatory link from k to t. If c is itself annotated as a transcriptional regulator,
its own regulatory links enter through `ltf[c, c]`. Setting `ltf[c, c] = 0` for each
EV cargo removes exactly its own regulatory links and keeps everything that reaches
other regulators through signalling. (nichenetr's `remove_direct_links = "ligand"`
removes the regulatory links of all seeds at once; in EV-Net, where every node is a
seed, that would remove all transcriptional regulators, so it cannot be used here.)

**Result in short:** the rankings barely change for EV cargo that are not gene
regulators, and the top of use case 1 is stable: Scly does not depend on its 1,859
ChIP-derived regulatory links (it moves from 6th to 4th without them). In use case 2,
the top two, Mtdh and Sqstm1, do depend on their perturbation-derived regulatory links
and drop to 8th and 10th; the EV cargo that rise to the top (Dbnl, Hspa4, Psmb3) score
through signalling.

## Results

`results/summary.csv`, `results/ranks_with_and_without_own_regulatory_links.csv`,
figure `results/rank_signalling_only.png` (and `.pdf`).

| | Use case 1 (275 EV cargo) | Use case 2 (34 EV cargo) |
|---|---|---|
| Transcriptional regulators | 73 | 12 |
| Spearman correlation between the two rankings | 0.97 | 0.92 |
| Top 10 kept | 9 of 10 | 9 of 10 |
| Transcriptional regulators in the top 10, before / after | 4 / 4 | 6 / 6 |
| Highest AUROC, signalling only | 0.575 | 0.538 |

| EV cargo | Use case | Rank | Rank, own regulatory links removed | Regulatory links |
|---|---|---|---|---|
| Ifi35 | 1 | 1 | 1 | none |
| Scly | 1 | 6 | 4 | 1,859, all from harmonizome_CHEA (ChIP) |
| Ssrp1 | 1 | 96 | 5 | 1,186, mainly Remap_5 (ChIP) |
| Mtdh | 2 | 1 | 8 | 468, mainly harmonizome_GEO_GENE (perturbation) |
| Sqstm1 | 2 | 2 | 10 | 437, mainly harmonizome_GEO_GENE (perturbation) |
| Dbnl | 2 | 3 | 1 | none |

Removing an EV cargo's own regulatory links can also raise its rank (Scly, Ssrp1):
when most of its own regulatory targets are not in the gene set, they dilute its
score.

## Checks

- The rebuilt columns (nichenetr `construct_ligand_tf_matrix()` and
  `construct_tf_target_matrix()`, damping 0.5, `ltf_cutoff` 0.99) are identical to the
  deposited EV-Net matrix (maximum difference 0 over 22,521 genes and 304 EV cargo).
- EV cargo that are not transcriptional regulators have identical scores with and without the
  change, as expected.
- Use case 1 reproduces the tutorial scores exactly. In use case 2, the tutorial's
  background contains 365 duplicated genes (from the recipient table), which shifts its
  scores slightly; here genes are unique, and the "before" ranking is recomputed with
  the same inputs as the "after" ranking (the order of the top EV cargo is the same).

## Reproduce

From the root of the repository (about 7 GB of free RAM; a few minutes):

```sh
NICHENETR_PATH=/path/to/nichenetr/source Rscript additional_experiments/signalling_only/signalling_only.R
```

Inputs: use case activity scores from `../bias_analysis/inputs/`, use case 1 gene
lists from `../nichenet_comparison/inputs/`; networks, the EV-Net matrix and the use
case 2 recipient table are downloaded from Zenodo once.
