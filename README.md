
<!-- README.md is generated from README.Rmd. Please edit that file -->

<!-- github markdown built using
rmarkdown::render("README.Rmd",output_format = "md_document")
-->

<p align="center">

<img src="man/figures/logo.png" width="200"/>
</p>

**EV-Net: A computational framework to model extracellular
vesicles-mediated communication.** EV-Net enables the identification and
prioritization of EV cargo molecules with high regulatory potential in a
recipient tissue of interest.

## Relationship to NicheNet

EV-Net is built on [NicheNet](https://github.com/saeyslab/nichenetr)
(Browaeys, Saelens & Saeys, 2020, *Nature Methods*,
[doi:10.1038/s41592-019-0667-5](https://doi.org/10.1038/s41592-019-0667-5)).
The EVNet package is a fork of nichenetr v2.2.0 (GPL-3): its functions
and bundled datasets are adapted from nichenetr, with `ligand` renamed
to `EV_cargo`, and its EV cargo-target matrices are built with the
NicheNet procedure, using every node of the NicheNet prior knowledge
networks as a seed instead of only ligands. We thank the nichenetr
authors, Robin Browaeys and Chananchida Sang-aram, whose code is
credited in `DESCRIPTION` and `inst/COPYRIGHTS`.

What was kept, renamed and left out, and why, is described in
[NICHENET_DIFFERENCES.md](NICHENET_DIFFERENCES.md). If you use EV-Net,
please also cite NicheNet.

## Installation

EV-Net is an R package that requires R version 4.3.2 or higher for
installation.

Installation time depends on the number of dependencies already
installed. In our testing, it ranged from approximately 5 to 20 minutes.
You can install EV-Net (and its required dependencies) directly from
GitHub:

``` r
if(!requireNamespace("devtools", quietly = TRUE)) {
  install.packages("devtools") 
}

devtools::install_github("torrejoNia/EV-Net")

library(EVNet)
```

EV-Net has been tested on Windows, Linux and MacOS. Most recently tested
with R version 4.5.2.

## EV cargo-target matrices

EV-Net relies on precomputed EV cargo-target matrices (target genes in
rows, EV cargo in columns), deposited on Zenodo:

| Organism | File | Size | Zenodo |
|----|----|----|----|
| Mouse | `EV_cargo_target_matrix.rds` | 2.6 GB | [10.5281/zenodo.15019664](https://doi.org/10.5281/zenodo.15019664) |
| Human | `EV_cargo_target_matrix_human.rds` | 4.6 GB | [10.5281/zenodo.19673145](https://doi.org/10.5281/zenodo.19673145) |

`load_EV_cargo_target_matrix()` downloads the matrix the first time
(checking its MD5 checksum), keeps it in a local cache folder and loads
it:

``` r
EV_cargo_target_matrix <- load_EV_cargo_target_matrix(organism = "mouse")  # or "human"
```

**Memory.** The whole matrix is loaded into RAM: about 3.6 GB for mouse
and 6.6 GB for human, plus what the analysis needs. We recommend 16 GB
of RAM, with a minimum of 8 GB. With 8 GB, filter the matrix to the
genes expressed in the recipient cells and to your EV cargo right after
loading, as shown in the use-case tutorials. When using Docker Desktop,
check that its memory limit (Settings \> Resources) is high enough.

How both matrices were built is documented in the vignettes *Building
the EV cargo-target matrix (mouse)* and *(human)* on the [EV-Net
page](https://torrejonia.github.io/EV-Net/).

## Main functions

A typical analysis follows these steps (the use-case tutorials show each
of them):

| Step | Function | What it does |
|----|----|----|
| 1\. Load the matrix | `load_EV_cargo_target_matrix()` | Downloads (once) and loads the mouse or human EV cargo-target matrix |
| 2\. Define the recipient genes | `get_expressed_genes()` | Genes expressed in the recipient cell type(s), from a Seurat object or an expression matrix |
| 3\. Rank the EV cargo | `predict_EV_cargo_activities()` | Scores how well each EV cargo explains the gene set of interest. Optional: p-values from random gene sets (`n_iter`) and network annotation (`annotate`) |
| 4\. Check why an EV cargo scores high | `annotate_EV_cargo()` | Role in the network (ligand, receptor, gene regulator), number of links, evidence behind its regulatory links, PubMed citations |
| 5\. Find the target genes | `get_weighted_EV_cargo_target_links()`, `prepare_EV_cargo_target_visualization()`, `make_heatmap_ggplot()` | Predicted target genes of the top EV cargo, as a table and a heatmap |
| 6\. Follow the signalling path | `get_EV_cargo_signaling_path()`, `diagrammer_format_signaling_graph()`, `infer_supporting_datasources()` | Signalling and regulatory path from an EV cargo to its targets, and the data sources supporting it |
| Utilities | `convert_mouse_to_human_symbols()`, `convert_human_to_mouse_symbols()`, `convert_alias_to_symbols()` | Convert gene symbols between mouse and human, and aliases to official symbols |

The ranking is relative: EV-Net always ranks the EV cargo you provide.
Check the AUROC values (0.5 = random) and, if needed, the p-values
before choosing EV cargo for experimental validation.

## Docker

A `Dockerfile` is provided that builds an RStudio Server image with all
dependencies pre-installed via `renv` and the `EVNet` package ready to
load.

**1. Build the image**

``` bash
docker build -t evnet .
```

**2. Prepare a host folder for your work and data**

Create a folder on your machine and download the mouse EV cargo target
matrix from
[Zenodo](https://zenodo.org/records/15019664/files/EV_cargo_target_matrix.rds)
into it (for the human matrix, use [this
file](https://zenodo.org/records/19673145/files/EV_cargo_target_matrix_human.rds)
instead):

``` bash
mkdir -p ~/evnet-work
curl -Lo ~/evnet-work/EV_cargo_target_matrix.rds \
  https://zenodo.org/records/15019664/files/EV_cargo_target_matrix.rds
```

**3. Run the container with the folder mounted**

``` bash
docker run --rm -p 8787:8787 -e PASSWORD=evnet \
  -v ~/evnet-work:/home/rstudio/work \
  evnet
```

Open <http://localhost:8787> and log in with user `rstudio` / password
`evnet`. Then `library(EVNet)` works out of the box. Anything you save
under `/home/rstudio/work` inside RStudio (scripts, results, plots)
persists in `~/evnet-work` on your host across container restarts, and
the Zenodo data file is available at
`/home/rstudio/work/EV_cargo_target_matrix.rds`, so
`load_EV_cargo_target_matrix("mouse", cache_dir = "/home/rstudio/work")`
loads it without downloading it again.

## Learn more about EV-Net

For detailed documentation, tutorials, and examples, visit the: 👉
[EV-Net page](https://torrejonia.github.io/EV-Net/)

## Authors

[Estefania
Torrejón](https://scholar.google.com/citations?user=c5RvnlUAAAAJ&hl=en&oi=ao),
[Joeri
Sleegers](https://scholar.google.com/citations?user=hRSv5kwAAAAJ&hl=en&oi=ao),
[Rune
Matthiesen](https://scholar.google.com/citations?user=tsjn1BcAAAAJ&hl=en&oi=ao),
[Maria Paula
Macedo](https://scholar.google.com/citations?user=qjZpKj0AAAAJ&hl=en&oi=ao),
[Anaïs
Baudot](https://scholar.google.com/citations?user=rzoYM1cAAAAJ&hl=en&oi=ao),
[Rita Machado de
Oliveira](https://scholar.google.com/citations?user=b55XP-oAAAAJ&hl=en&oi=ao)

## References

**Pre-print:** Torrejon, E., Sleegers, J., Matthiesen, R., Macedo, M.
P., Baudot, A., & Machado de Oliveira, R. (2026). EV-Net: A
computational framework to model extracellular vesicles-mediated
communication. bioRxiv, 2026-04.

Read it
[here](https://www.biorxiv.org/content/10.64898/2026.04.02.716053v1)

## Funding

The core of this work was developed during the EMBO scientific exchange
grant 10987 carried out by Estefania Torrejón in Anaïs Baudot lab.
Additional work was supported by the Research Unit iNOVA4Health
(UID/4462/2025) and by the Associated Laboratory LS4FUTURE
(LA/P/0087/2020), both financially supported by Fundação para a Ciência
e Tecnologia / Ministério da Educação, Ciência e Inovação, and the EVCA
Twinning Project (Horizon GA n° 101079264) financially supported by the
European Union.

The aims of this study contribute to the ERDERA project (participant:
Anaïs Baudot), which has received funding from the European Union’s
Horizon Europe research and innovation programme under grant agreement
N°101156595. Anaïs Baudot was also supported by France 2030 state
funding managed by the National Research Agency with the reference
“ANR-22-PESN-0013”. Rita Machado de Oliveira was supported by Fundação
para a Ciência e a Tecnologia (2022.05764.PTDC). Maria Paula Macedo was
supported by the European Commission CORDIS Pas Gras Project
(101080329). Estefania Torrejón’s PhD fellowship is funded by the
iNOVA4Health-FCT fellowship UI/BD/154345/2022.

Presentations in conferences were supported by the European Union
Twining Project EVCA (Horizon GA n° 101079264) and International Society
of Computational Biology Student Council (ISCB-SC).

### If you have problems installing dependencies

Some systems may fail to install `ComplexHeatmap` and `Seurat`
automatically when installing EV-Net, because they require additional
repositories or dependencies.

Please install them manually first:

``` r
# Install BiocManager if needed
install.packages("BiocManager") 
# Install ComplexHeatmap from Bioconductor
BiocManager::install("ComplexHeatmap") 

# Install Seurat and SeuratObject from CRAN
install.packages(c("SeuratObject", "Seurat"))
```

After that, install **EV-Net**:

``` r
if(!requireNamespace("devtools", quietly = TRUE)) {
  install.packages("devtools") 
}

devtools::install_github("torrejoNia/EV-Net")
```
