# EV cargo tables used in the EV-Net use cases

These files are installed with EVNet and are read in the use-case vignettes with
`system.file("extdata", "<file>", package = "EVNet")`.

## prediabetic_gut_EV_cargo_Ferreira2022.csv (use case 1)

Proteins more abundant in gut-derived EVs from prediabetic mice than from healthy mice.

- **Source.** Ferreira I, Machado de Oliveira R, Carvalho AS, Teshima A, Beck HC,
  Matthiesen R, et al., Macedo MP (2022). Messages from the small intestine carried by
  extracellular vesicles in prediabetes: a proteomic portrait. *J. Proteome Res.*
  21(4):910–920.
- **How the data were obtained.** EVs were isolated from the small intestine of mice
  fed a high-fat diet (HFD, prediabetic) and of mice fed a normal chow diet (NCD), and
  their proteins were quantified by mass spectrometry. Ferreira et al. compared protein
  abundances (iBAQ values) between HFD and NCD EVs with an empirical Bayes moderated
  t-test (limma; Ritchie et al., 2015), with Benjamini–Hochberg correction for multiple
  testing.
- **Selection.** Of the 3,233 proteins in their differential abundance analysis, the
  548 proteins more abundant in HFD EVs (log fold change > 0) with an adjusted p-value
  < 0.05 are included.
- **Columns.** `gene_symbol` (mouse gene symbol), `logFC` (log fold change, HFD vs
  NCD), `pvalue`, `adj_pvalue` (Benjamini–Hochberg). Proteins not detected in NCD EVs
  have large log fold changes (for example Atp5i).

## MLP29_EV_cargo_TableS3.csv (use case 3)

Transcripts most enriched in EVs released by MLP29 cells (a mouse liver progenitor cell
line), compared with the cells themselves.

- **Source.** Royo F, Schlangen K, Palomo L, Gonzalez E, Conde-Vancells J, Berisa A,
  Aransay AM, Falcon-Perez JM (2013). Transcriptome of extracellular vesicles released
  by hepatocytes. *PLoS One* 8(7):e68693, Table S3 (microarray; Creative Commons
  Attribution License).
- **Processing.** The 49 rows of Table S3 (Ingenuity names), with duplicated rows and
  Ingenuity annotations removed and names converted to mouse gene symbols
  (`FAM40A` renamed `Strip1`, `C1orf115` mapped to its mouse ortholog
  `C130074G19Rik`). ANP32B has no fold change in the original table.
- **Columns.** `table_S3_symbol` (name in Table S3), `name`, `fold_change` (as in Table
  S3), `mouse_symbol`, `in_matrix` (whether the gene is a column of the EV-Net mouse
  matrix), `note`.

## M1_macrophage_EV_cargo_TableS3.csv (use case 4)

Signature proteins of EVs from M1 (LPS-activated) mouse bone marrow-derived
macrophages, compared with EVs from unstimulated (M0) macrophages.

- **Source.** Liu B, Nguyen PL, Yu H, Li X, Wang H, Price J, et al., Yu J (2023). Critical
  contributions of protein cargos to the functions of macrophage-derived extracellular
  vesicles. *J. Nanobiotechnology* 21:352, doi:10.1186/s12951-023-02105-9, Additional
  file 4: Table S3 (CC BY 4.0).
- **How the data were obtained.** EVs were isolated by ultracentrifugation from the
  culture medium of M0, M1 and M2 macrophages (3 biological replicates) and their
  proteins were quantified by mass spectrometry. Signature proteins of M1 EVs are those
  at least 1.5-fold more abundant in M1 EVs than in M0 EVs, with P < 0.05 (73 proteins).
- **Columns.** `accession` (UniProt), `mouse_symbol`, `log2FC_M1EV_vs_M0EV`, `pvalue`,
  `protein` (protein name).
