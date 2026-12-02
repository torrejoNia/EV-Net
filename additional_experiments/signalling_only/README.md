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

**Result in short:** in all four use cases, the rankings barely change when each EV
cargo's own regulatory links are removed (Spearman correlation 0.92–0.98), and the top
of the ranking is largely kept. In use case 1, the four top-ranked EV cargo have no
regulatory links, and Scly does not depend on its 1,859 ChIP-derived links (8th → 4th
without them). In use cases 3 and 4, the top-ranked EV cargo keep their places (for
example Slc11a1 1st → 2nd; ICAM1 1st → 3rd, CD40 3rd → 4th). The exception is use
case 2, where the top two, Mtdh and Sqstm1, depend on their perturbation-derived
regulatory links and drop to 8th and 10th; the EV cargo that rise to the top (Dbnl,
Hspa4, Psmb3) score through signalling.

## Results

`results/summary.csv`, `results/ranks_with_and_without_own_regulatory_links.csv`,
`results/rebuild_check.csv`, figure `results/rank_signalling_only.png` (and `.pdf`).

| | Use case 1 (491 EV cargo) | Use case 2 (34) | Use case 3 (42) | Use case 4 (69, human) |
|---|---|---|---|---|
| Transcriptional regulators | 149 | 12 | 14 | 31 |
| Spearman correlation between the two rankings | 0.98 | 0.92 | 0.93 | 0.93 |
| Top 10 kept | 10 of 10 | 9 of 10 | 9 of 10 | 8 of 10 |
| Transcriptional regulators in the top 10, before / after | 3 / 3 | 6 / 6 | 3 / 4 | 9 / 10 |
| Highest AUROC, signalling only | 0.575 | 0.538 | 0.563 | 0.752 |

| EV cargo | Use case | Rank | Rank, own regulatory links removed | Regulatory links |
|---|---|---|---|---|
| Dph1 | 1 | 1 | 1 | none |
| Scly | 1 | 8 | 4 | 1,859, all from harmonizome_CHEA (ChIP) |
| Cstb | 1 | 21 | 244 | 1,749 |
| Mtdh | 2 | 1 | 8 | 468, mainly harmonizome_GEO_GENE (perturbation) |
| Sqstm1 | 2 | 2 | 10 | 437, mainly harmonizome_GEO_GENE (perturbation) |
| Dbnl | 2 | 3 | 1 | none |
| Slc11a1 | 3 | 1 | 2 | 2 (EVEX text mining) |
| Zfp60 | 3 | 3 | 1 | 1,115, mainly Remap_5 (ChIP) |
| ICAM1 | 4 | 1 | 3 | 17 (EVEX text mining) |
| CD40 | 4 | 3 | 4 | 349, mainly CytoSig |
| TNFAIP3 | 4 | 8 | 1 | 43 (RegNetwork) |

Removing an EV cargo's own regulatory links can also raise its rank (Scly, Zfp60,
TNFAIP3): when most of its own regulatory targets are not in the gene set, they dilute
its score.

## Checks

- The rebuilt columns (nichenetr `construct_ligand_tf_matrix()` and
  `construct_tf_target_matrix()`, damping 0.5, `ltf_cutoff` 0.99) are identical to the
  deposited EV-Net matrices (maximum difference 0; mouse, 22,521 genes; human, 33,354
  genes).
- EV cargo that are not transcriptional regulators have identical scores with and
  without the change, as expected.
- The scores of the four tutorials are reproduced exactly (use case 2 with unique
  genes, as in the corrected tutorial).

## Reproduce

From the root of the repository (about 9 GB of free RAM; mouse then human; about 5 minutes):

```sh
NICHENETR_PATH=/path/to/nichenetr/source Rscript additional_experiments/signalling_only/signalling_only.R
```

Inputs: activity scores of the four use cases in `inputs/` (computed with the tutorial
code; use case 1 with Ferreira et al.'s EV cargo list, use case 2 with unique genes),
gene lists of use cases 1, 3 and 4 from `../nichenet_comparison/inputs/`; networks, the EV-Net matrices
and the use case 2 recipient table are downloaded from Zenodo once.
