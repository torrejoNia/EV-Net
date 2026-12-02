# This file is part of EVNet.
#
# Dataset documentation adapted from nichenetr v2.2.0 (R/data.R),
# https://github.com/saeyslab/nichenetr (commit f9906f3, 5 September 2024).
# Copyright (C) 2018-2024 the nichenetr authors (Robin Browaeys, Chananchida Sang-aram et al.).
# Modifications copyright (C) 2024-2026 Estefania Torrejon and the EVNet authors.
# Changes: identifiers renamed from "ligand" to "EV_cargo"; functions not used by EVNet
# removed. See NICHENET_DIFFERENCES.md and inst/COPYRIGHTS.
#
# Distributed under the GNU General Public License version 3 (see LICENSE).

## description of data


#' Data source weights
#'
#' A data.frame/tibble describing weight associated to each data source. These weights will be used for weighted aggregagion of source networks
#'
#' @format A data frame/tibble
#' \describe{
#'   \item{source}{name of data source}
#'   \item{weight}{weight associated to a data source}
#'   }
#'
"source_weights_df"

#' Expression datasets for validation
#'
#' A list
#'
#' @format A list
#' \describe{
#'   \item{diffexp}{}
#'   \describe{
#'     \item{lfc}{Log fold change (treated vs untreated)}
#'     \item{qval}{Fdr corrected p-value}
#'     \item{gene}{Gene symbol}
#'   }
#'   \item{from}{Gene symbol(s) of EV_cargo(s) by which the cells were treated}
#'   \item{name}{Name of the expression validation dataset}
#'   \item{type}{Type of dataset based on response time: "primary", "secondary", "primary + secondary"}
#'   }
#'
"expression_settings_validation"
#' Gene annotation information
#'
#' A data.frame/tibble describing HGNC human gene symbols, their entrez ids and the MGI mouse gene symbols and entrez ids of the one-one orthologs as determined via NCBI's homologene db and biomaRt ensembl db.
#'
#' @format A data frame/tibble
#' \describe{
#'   \item{symbol}{human gene symbol}
#'   \item{entrez}{human gene entrez}
#'   \item{entrez_mouse}{mouse homolog gene entrez}
#'   \item{symbol_mouse}{mouse homolog gene symbol}
#'   }
#'
"geneinfo_human"
#' Gene annotation information: version 2 - january 2022
#'
#' A data.frame/tibble describing HGNC human gene symbols, their entrez ids and the MGI mouse gene symbols and entrez ids of the one-one orthologs as determined via NCBI's homologene db and biomaRt ensembl db.
#'
#' @format A data frame/tibble
#' \describe{
#'   \item{symbol}{human gene symbol}
#'   \item{entrez}{human gene entrez}
#'   \item{entrez_mouse}{mouse homolog gene entrez}
#'   \item{symbol_mouse}{mouse homolog gene symbol}
#'   }
#'
"geneinfo_2022"
#' Gene annotation information: version 2 - january 2022 - suited for alias conversion
#'
#' A data.frame/tibble describing HGNC human gene symbols, their entrez ids and potential aliases.
#'
#' @format A data frame/tibble
#' \describe{
#'   \item{symbol}{human gene symbol}
#'   \item{entrez}{human gene entrez}
#'   \item{alias}{human gene alias}
#'   }
#'
"geneinfo_alias_human"
#' Gene annotation information: version 2 - january 2022 - suited for alias conversion
#'
#' A data.frame/tibble describing MGI mouse gene symbols, their entrez ids and potential aliases.
#'
#' @format A data frame/tibble
#' \describe{
#'   \item{symbol}{mouse gene symbol}
#'   \item{entrez}{mouse gene entrez}
#'   \item{alias}{mouse gene alias}
#'   }
#'
"geneinfo_alias_mouse"
#' Number of citations for genes
#'
#' A data.frame/tibble describing the number of times a particular gene is cited in the pubmed literature (date: 13-03-2018)
#'
#' @format A data frame/tibble
#' \describe{
#'   \item{entrez}{entrez}
#'   \item{ncitations}{ncitations}
#'   \item{symbol}{symbol}
#'   \item{entrez_mouse}{entrez_mouse}
#'   \item{symbol_mouse}{symbol_mouse}
#'   }
#'
"ncitations"
#' Annotation table of all data sources used in the NicheNet model
#'
#' A data.frame/tibble describing for each type of data source the "parent" database and type of interactions it countains.
#'
#' @format A data frame/tibble
#' \describe{
#'   \item{source}{Name of the data source}
#'   \item{database}{Name of the comprehensive database to which the data source belongs}
#'   \item{type_db}{Type of data source}
#'   \item{type_interaction}{Interaction type}
#'   \item{network}{Network layer to which the data source belongs: EV_cargo_receptor, signaling or gene_regulatory}
#'   }
#'
"annotation_data_sources"
#' Optimized data source weights
#'
#' A data.frame/tibble describing weight associated to each data source. These weights will be used for weighted aggregation of source networks and were determined via parameter optimization (see NicheNet paper).
#'
#' @format A data frame/tibble
#' \describe{
#'   \item{source}{name of data source}
#'   \item{avg_weight}{weight associated to a data source, averaged over cross-validation folds}
#'   \item{median_weight}{weight associated to a data source, averaged over cross-validation folds}
#'   }
#'
"optimized_source_weights_df"

#' Role and connectivity of the EV cargo in the NicheNet v2 networks
#'
#' One row per EV cargo (column) of the EV cargo-target matrix: its role in the
#' prior knowledge networks used to build the matrix, its number of links, the
#' evidence behind its gene regulatory links, and its number of PubMed citations.
#' Used by \code{\link{annotate_EV_cargo}}. Built by \code{data-raw/EV_cargo_annotation.R}
#' from the NicheNet v2 networks (Zenodo 7074291).
#'
#' @format A tibble (mouse: 19,790 rows; human: 24,845 rows) with columns:
#' \describe{
#'   \item{EV_cargo}{Gene symbol.}
#'   \item{is_ligand}{Ligand in the NicheNet ligand-receptor network.}
#'   \item{is_receptor}{Receptor in the NicheNet ligand-receptor network.}
#'   \item{is_transcriptional_regulator}{Has outgoing links in the gene regulatory network, i.e. is treated as a regulator of target genes (not necessarily a transcription factor).}
#'   \item{lr_sig_out_degree, lr_sig_in_degree}{Number of outgoing and incoming links in the ligand-signalling network.}
#'   \item{gr_out_degree}{Number of target genes in the gene regulatory network.}
#'   \item{n_regulatory_sources}{Number of data sources supporting its gene regulatory links.}
#'   \item{regulatory_evidence}{Types of these data sources (from \code{annotation_data_sources}), e.g. "ChIP; perturbation".}
#'   \item{main_regulatory_source}{Data source supporting most of its gene regulatory links.}
#'   \item{main_source_fraction}{Fraction of its regulatory target genes supported by the main source.}
#'   \item{ncitations}{Number of PubMed citations of the gene (from \code{ncitations}).}
#' }
#' @source NicheNet v2 networks, \doi{10.5281/zenodo.7074291}.
"EV_cargo_annotation_mouse"

#' @rdname EV_cargo_annotation_mouse
"EV_cargo_annotation_human"
