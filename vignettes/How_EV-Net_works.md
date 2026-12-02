This page explains, without assuming a background in network biology,
what EV-Net does, how it computes its scores, how to read its results,
and when it should not be used. The use-case tutorials show how to run
an analysis step by step.

## 1. The question EV-Net answers

You have measured the molecular cargo of extracellular vesicles (EVs),
for example the proteins that are more abundant in EVs from a disease
condition, and you have measured the genes whose expression changes in
cells or tissues exposed to those EVs (the recipient tissue). EV-Net
asks:

> Which of these EV cargo molecules could best explain the gene
> expression changes observed in the recipient tissue, according to what
> is known about signalling and gene regulation?

The answer is a **ranking** of the EV cargo you provide, together with
the target genes each cargo molecule is predicted to regulate. EV-Net is
a screening tool: it helps choose which candidates to test
experimentally. It does not prove that an EV cargo molecule causes the
observed changes.

## 2. The prior knowledge behind EV-Net

EV-Net builds on [NicheNet](https://github.com/saeyslab/nichenetr)
(Browaeys et al., 2020) and uses NicheNet’s v2 prior knowledge networks
for mouse and human without modification ([Zenodo
7074291](https://doi.org/10.5281/zenodo.7074291)). These networks
summarise interactions collected from many public databases:

-   a **signalling network**, describing which protein can act on which:
    ligand–receptor interactions and intracellular signalling
    interactions;
-   a **gene regulatory network**, describing which proteins can change
    the expression of which genes. The proteins with outgoing links in
    this network are called **transcriptional regulators**. They include
    transcription factors, but also other proteins whose regulatory
    links come from experiments such as gene perturbations, ChIP data,
    the literature or co-expression.

Each interaction has a **weight** reflecting how many data sources
support it and how reliable those sources were found to be (NicheNet
optimised these source weights). Some proteins have a very large number
of interactions (**hubs**), often because they have been studied
intensively. To limit their influence, NicheNet applied a **hub
correction**: each interaction is down-weighted according to how many
interactions point to the same protein (weight × in-degree<sup>−h</sup>,
with h = 0.115 in the signalling network and h = 0.080 in the gene
regulatory network). EV-Net inherits this correction and applies no
further correction.

The networks do not say whether an interaction activates or inhibits its
target, and they are not specific to a cell type or tissue.

## 3. From an EV cargo molecule to its target genes

For every molecule in the networks, EV-Net has precomputed how strongly
it could regulate every gene. These scores (the **regulatory
potential**) are stored in the **EV cargo-target matrix**: one column
per EV cargo molecule, one row per target gene. The matrix is computed
in three steps, exactly as in NicheNet.

**Step 1: propagation through the signalling network.** A *random walk
with restart* (personalised PageRank) is started from the EV cargo
molecule, called the **seed**. At every step, the walk either follows an
interaction (more likely along interactions with high weights) or jumps
back to the seed. The probability of continuing is the **damping
factor**: with 0.5, the walk jumps back half of the time, so the scores
stay concentrated near the seed. The result is a score for every
protein, reflecting how easily the signal reaches it from the seed.

**Step 2: keeping the strongest propagation scores.** For each seed,
only the top 1% of these scores are kept and the rest are set to zero
(`ltf_cutoff = 0.99`). This cutoff is applied to the propagation scores
of each seed separately, before the regulatory step; it is not a cutoff
on the final EV cargo–target scores.

**Step 3: from regulators to target genes.** The remaining scores of the
transcriptional regulators are passed on to their target genes through the gene
regulatory network. A target gene receives a high regulatory potential
if its regulators lie close downstream of the EV cargo molecule.

**What EV-Net changes: the seeds.** NicheNet starts the random walk only
from ligands (1,287 in mouse), because it models communication through
ligand–receptor binding. EVs can also deliver intracellular proteins and
RNA by membrane fusion or endocytosis. EV-Net therefore starts the same
random walk from **every molecule in the networks**: every node of the
signalling network and every transcriptional regulator (19,790 seeds in mouse,
24,845 in human). The algorithm itself is NicheNet’s.

**Settings.** The EV-Net matrices use NicheNet’s default settings
(damping factor 0.5, `ltf_cutoff` 0.99). NicheNet’s own published
matrices use values optimised on experiments in which cells were treated
with individual ligands (damping factor 0.789, `ltf_cutoff` 0.926). No
comparable collection of experiments exists for individual EV cargo
molecules, so these optimised values cannot be checked for non-ligand
seeds; EV-Net uses the defaults. How the matrices were built is
documented in the vignettes *Building the EV cargo-target matrix*.

**Does the signal flow in the right direction?** Starting from a
downstream protein could, in principle, send the signal back to ligands.
It cannot: in the signalling network, ligands that are not also
receptors have no incoming interactions, so no path leads to them. A
random walk started from a downstream protein spreads to other
downstream proteins and receptors, never to ligands (see
`additional_experiments/signal_directionality_experiment` in the
repository).

**EV cargo without predicted targets.** About 0.5% of the seeds (106 in
mouse and 106 in human) never reach a transcriptional regulator, so they have no
predicted target genes. EV-Net lists them when they are among your EV
cargo and gives them no score.

### A small example

The code below builds a toy network with a ligand (`L`), its receptor
(`R`), three signalling proteins (`S1`, `S2`, `Cargo`) and two gene
regulators (`TF1`, `TF2`) that regulate four target genes. `Cargo` is an
intracellular protein delivered by EVs.

    library(igraph)

    # Signalling network (who acts on whom) with interaction weights
    signalling <- data.frame(
      from   = c("L", "R",  "R",  "S1",  "Cargo", "S2",  "S2"),
      to     = c("R", "S1", "S2", "TF1", "S2",    "TF1", "TF2"),
      weight = c(1,   1,    0.5,  1,     1,       0.5,   1))
    g <- graph_from_data_frame(signalling, directed = TRUE)

    # Gene regulatory network: regulator -> target gene, with weights
    regulation <- matrix(c(1, 1, 0, 0,
                           0, 0, 1, 1), nrow = 2, byrow = TRUE,
                         dimnames = list(c("TF1", "TF2"), c("Gene1", "Gene2", "Gene3", "Gene4")))

    # Step 1: random walk with restart from a seed (damping factor 0.5)
    propagate <- function(seed) {
      restart <- setNames(as.numeric(V(g)$name == seed), V(g)$name)
      page_rank(g, personalized = restart, damping = 0.5, directed = TRUE)$vector
    }
    scores <- sapply(c(L = "L", Cargo = "Cargo"), propagate)
    round(scores, 3)

    #>           L Cargo
    #> L     0.533 0.000
    #> R     0.267 0.000
    #> S1    0.089 0.000
    #> Cargo 0.000 0.571
    #> S2    0.044 0.286
    #> TF1   0.052 0.048
    #> TF2   0.015 0.095

Starting from the ligand `L`, the signal reaches the receptor, then the
signalling proteins and the regulators. Starting from `Cargo`, it
reaches `S2` and the regulators downstream, but never `L` or `R`: there
is no path back to them.

    # Step 3: pass the regulators' scores on to their target genes
    # (the ltf_cutoff of step 2 is left out in this tiny example)
    regulatory_potential <- t(scores[rownames(regulation), ]) %*% regulation
    round(regulatory_potential, 3)

    #>       Gene1 Gene2 Gene3 Gene4
    #> L     0.052 0.052 0.015 0.015
    #> Cargo 0.048 0.048 0.095 0.095

`Cargo` reaches `TF2` more directly than `L` does, so it has a higher
regulatory potential for `Gene3` and `Gene4`, the targets of `TF2`. In
EV-Net, these columns are computed for all 19,790 (mouse) or 24,845
(human) molecules of the networks.

## 4. Ranking the EV cargo

To rank the EV cargo, you provide:

-   the **EV cargo list**: the molecules you measured in the EVs, for
    example proteins that are differentially abundant between two
    conditions;
-   the **gene set of interest**: the genes that change in the recipient
    tissue, for example genes differentially expressed between two
    conditions or two cell populations;
-   the **background genes**: all genes expressed in the recipient
    tissue, used as the reference against which the gene set is
    compared.

For each EV cargo molecule, `predict_EV_cargo_activities()` asks: do the
genes with the highest regulatory potential for this molecule tend to be
in the gene set of interest, rather than elsewhere in the background?
This is measured as a prediction accuracy:

-   **AUROC** (area under the ROC curve): 0.5 means the regulatory
    potential is no better than random at picking out the gene set; 1
    would be perfect.
-   **AUPR** (area under the precision-recall curve) and
    **`aupr_corrected`**, the AUPR minus its value by chance. Values
    above 0 are better than random. EV cargo are ranked by
    `aupr_corrected`, as in NicheNet.
-   **Pearson correlation** between regulatory potential and membership
    of the gene set.

**The ranking is relative.** EV-Net always ranks the EV cargo you
provide, even if none of them explains the gene set well. The top-ranked
molecule is the best candidate within your list, not necessarily a
strong regulator of the recipient tissue.

## 5. Reading the results

Before choosing EV cargo for experimental validation, check:

1.  **The absolute scores.** If the highest AUROC is below 0.6,
    `predict_EV_cargo_activities()` warns that the ranking may not be
    much better than chance. The threshold is a rule of thumb; for
    comparison, the top ligands in NicheNet’s own tutorials reach AUROCs
    of about 0.63–0.78.
2.  **The p-values** (optional, `n_iter = 1000`). Each EV cargo is also
    scored on 1,000 random gene sets of the same size drawn from the
    background genes. The p-value is the fraction of random gene sets
    scoring at least as high, (k + 1) / (n + 1), and is adjusted for the
    number of EV cargo (Benjamini–Hochberg). This tests whether an EV
    cargo explains the gene set better than random genes; the network
    itself is not randomised. With large gene sets, or gene sets rich in
    well-connected genes, many EV cargo can pass this test, so a small
    p-value does not by itself mean that an EV cargo stands out from the
    others.
3.  **Why a top EV cargo scores high** (`annotate_EV_cargo()`, or
    `predict_EV_cargo_activities(annotate = "mouse")`). An EV cargo
    molecule that is itself annotated as a transcriptional regulator passes its
    score directly to its own regulatory targets. The annotation shows
    whether a molecule is a ligand, a receptor or a transcriptional regulator, how
    many interactions it has, and the type and number of data sources
    behind its regulatory links. For example, SCLY, a cytosolic enzyme,
    has 1,859 regulatory links in the mouse network, all from a single
    ChIP-derived data source. Half of the mouse transcriptional regulators rest on
    a single data source.
4.  **The predicted target genes and signalling paths** of the top EV
    cargo (`get_weighted_EV_cargo_target_links()`,
    `get_EV_cargo_signaling_path()`): do they make biological sense in
    your system?
5.  **The EV cargo itself**: its abundance in the EVs and what is known
    about it.

## 6. Preparing the input

<table>
<colgroup>
<col style="width: 33%" />
<col style="width: 33%" />
<col style="width: 33%" />
</colgroup>
<thead>
<tr>
<th>Input</th>
<th>What it should contain</th>
<th>Tips</th>
</tr>
</thead>
<tbody>
<tr>
<td>EV cargo list</td>
<td>Gene symbols of the EV molecules to rank, e.g. proteins
differentially abundant in EVs (proteomics), or transcripts
differentially expressed in EVs (RNA-seq)</td>
<td>Use a differential analysis with replicates. EV transcripts are
scored as the proteins they encode, which assumes they are translated in
the recipient cells. For RNA-seq, keep transcripts detected in all
samples, so that fold changes are not driven by transcripts absent from
one condition.</td>
</tr>
<tr>
<td>Gene set of interest</td>
<td>Genes differentially expressed in the recipient tissue between two
conditions or two cell populations</td>
<td>It should be clearly smaller than the background; a few hundred
genes is typical. Very small or poorly defined gene sets give unreliable
rankings.</td>
</tr>
<tr>
<td>Background genes</td>
<td>All genes expressed in the recipient tissue, across both groups</td>
<td>Use expressed genes, not the whole transcriptome: unexpressed genes
make the predictions look better than they are. For single-cell data,
<code>get_expressed_genes()</code> returns the genes detected in a
minimum fraction of cells of a cell type.</td>
</tr>
</tbody>
</table>

Gene symbols must match the organism of the matrix (mouse symbols such
as `Tnf`, human symbols such as `TNF`);
`convert_mouse_to_human_symbols()`, `convert_human_to_mouse_symbols()`
and `convert_alias_to_symbols()` help convert them. EV-Net works with
Seurat objects: the use case 1 tutorial shows how to obtain the gene set
of interest (with Seurat’s `FindMarkers()`) and the background genes
from a Seurat object. The EV cargo-target matrix is loaded with
`load_EV_cargo_target_matrix()`; it needs about 3.6 GB (mouse) or 6.6 GB
(human) of memory, and we recommend 16 GB of RAM.

## 7. When not to use EV-Net, and its limitations

EV-Net is **not** suitable when:

-   data are available for only one side of the communication. Both the
    EV cargo and the gene expression of the recipient tissue are needed;
-   you want to know which tissue will receive a population of EVs, or
    which EV cargo you have not measured could be involved. EV-Net only
    ranks the EV cargo you provide, for the recipient tissue you define;
-   you need a statement of statistical significance about a mechanism.
    EV-Net ranks candidates for experimental follow-up.

Limitations to keep in mind:

-   **Prior knowledge is incomplete and uneven.** Well-studied genes
    have more known interactions and tend to score somewhat higher (hub
    and popularity bias). Hub correction reduces, but does not remove,
    this effect. Transcriptional regulator annotations can rest on a single data
    source.
-   **The networks are generic.** They are not specific to the recipient
    cell type and do not distinguish activating from inhibitory
    interactions.
-   **EV biology is simplified.** EV-Net assumes that every EV cargo
    molecule could act on the recipient tissue. The fraction of EV cargo
    that reaches the recipient cells and remains functional is not known
    and is not modelled.
-   **The EV cargo list depends on how the EVs were isolated.** The
    isolation method determines which EV subpopulations and which
    non-vesicular contaminants are recovered (see MISEV2023, Welsh et
    al., 2024). EV-Net does not assess the quality of the EV cargo list;
    this has to be ensured during isolation and data processing.
-   **The settings were not optimised for EV cargo** (see section 3).

## 8. Glossary

<table>
<colgroup>
<col style="width: 50%" />
<col style="width: 50%" />
</colgroup>
<thead>
<tr>
<th>Term</th>
<th>Meaning</th>
</tr>
</thead>
<tbody>
<tr>
<td>EV cargo</td>
<td>Molecules carried by EVs (here: proteins, or RNA transcripts scored
as the proteins they encode)</td>
</tr>
<tr>
<td>Recipient tissue</td>
<td>The cells or tissue exposed to the EVs, in which gene expression is
measured</td>
</tr>
<tr>
<td>Seed</td>
<td>The molecule from which the random walk starts</td>
</tr>
<tr>
<td>Random walk with restart</td>
<td>A walk through the network that follows interactions at random and
regularly jumps back to the seed; it measures how easily a signal
reaches each protein</td>
</tr>
<tr>
<td>Damping factor</td>
<td>The probability that the walk continues rather than jumping back to
the seed</td>
</tr>
<tr>
<td><code>ltf_cutoff</code></td>
<td>The fraction of each seed’s propagation scores that are set to zero
(0.99: only the top 1% are kept)</td>
</tr>
<tr>
<td>Transcriptional regulator</td>
<td>A protein with links to target genes in the gene regulatory
network</td>
</tr>
<tr>
<td>Regulatory potential</td>
<td>The score of an EV cargo molecule for a target gene in the EV
cargo-target matrix</td>
</tr>
<tr>
<td>Gene set of interest</td>
<td>The genes that change in the recipient tissue</td>
</tr>
<tr>
<td>Background genes</td>
<td>All genes expressed in the recipient tissue</td>
</tr>
<tr>
<td>AUROC, AUPR</td>
<td>Measures of how well an EV cargo’s regulatory potential picks out
the gene set of interest (0.5 and 0, respectively, correspond to
random)</td>
</tr>
<tr>
<td>Hub</td>
<td>A protein with many interactions in the network</td>
</tr>
</tbody>
</table>

## References

Browaeys, R., Saelens, W. & Saeys, Y. (2020). NicheNet: modeling
intercellular communication by linking ligands to target genes. *Nature
Methods* 17, 159–162. <https://doi.org/10.1038/s41592-019-0667-5>

Welsh, J. A. et al. (2024). Minimal information for studies of
extracellular vesicles (MISEV2023): From basic to advanced approaches.
*Journal of Extracellular Vesicles* 13, e12404.
<https://doi.org/10.1002/jev2.12404>
