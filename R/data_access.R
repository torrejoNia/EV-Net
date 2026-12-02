# This file is part of EVNet. Copyright (C) 2026 Estefania Torrejon and the EVNet authors.
# Distributed under the GNU General Public License version 3 (see LICENSE).

# Zenodo files of the EV cargo-target matrices (CC-BY 4.0).
EV_cargo_target_matrix_files <- list(
  mouse = list(
    file = "EV_cargo_target_matrix.rds",
    url  = "https://zenodo.org/records/15019664/files/EV_cargo_target_matrix.rds",
    doi  = "10.5281/zenodo.15019664",
    size = 2616105165,
    md5  = "68ae967bfaba55942c018d1bc1e97593"
  ),
  human = list(
    file = "EV_cargo_target_matrix_human.rds",
    url  = "https://zenodo.org/records/19673145/files/EV_cargo_target_matrix_human.rds",
    doi  = "10.5281/zenodo.19673145",
    size = 4595104468,
    md5  = "0b184542d25afef75e7361e853c8cb98"
  )
)

#' @title Download and load an EV cargo-target matrix
#'
#' @description \code{load_EV_cargo_target_matrix} downloads the mouse or human
#' EV cargo-target matrix from Zenodo (only the first time), checks its MD5
#' checksum, stores it in a local cache folder and loads it.
#'
#' @usage
#' load_EV_cargo_target_matrix(organism = c("mouse", "human"),
#'                             cache_dir = tools::R_user_dir("EVNet", which = "cache"),
#'                             timeout = 14400)
#'
#' @param organism \code{"mouse"} or \code{"human"}.
#' @param cache_dir Folder where the downloaded file is stored. If you already
#' downloaded the file, give the folder that contains it (keeping the original
#' file name) and it will not be downloaded again.
#' @param timeout Maximum time in seconds allowed for the download. Default: 14400 (4 hours); the human file is 4.6 GB.
#'
#' @return A numeric matrix of regulatory potential scores, with target genes in
#' rows and EV cargo in columns.
#'
#' @details The matrices were built with the NicheNet procedure on the NicheNet
#' v2 networks (Zenodo record 7074291), using every node of the ligand-receptor +
#' signalling network and every transcriptional regulator as a seed, with
#' \code{damping_factor = 0.5} and \code{ltf_cutoff = 0.99}. How they were built
#' is documented in the vignettes "Building the EV cargo-target matrix (mouse)"
#' and "(human)".
#'
#' \itemize{
#'   \item Mouse: \code{EV_cargo_target_matrix.rds}, 2.6 GB, 22,521 target genes
#'   x 19,790 EV cargo, \doi{10.5281/zenodo.15019664}.
#'   \item Human: \code{EV_cargo_target_matrix_human.rds}, 4.6 GB, 33,354 target
#'   genes x 24,845 EV cargo, \doi{10.5281/zenodo.19673145}.
#' }
#'
#' \strong{Memory.} The whole matrix is loaded into RAM: about 3.6 GB for mouse
#' and 6.6 GB for human, plus the memory needed by the analysis. We recommend
#' 16 GB of RAM, with a minimum of 8 GB. With 8 GB, filter the matrix after loading to the genes expressed in the
#' recipient cells and to your EV cargo (as shown in the use-case vignettes), and
#' free memory with \code{gc()}.
#'
#' Some columns contain only zeros (106 in each matrix: 0.5\% of the mouse and 0.4\%
#' of the human columns): these seeds never
#' reach a transcriptional regulator in the network, so no target genes can be predicted for
#' them, and they cannot be meaningfully ranked by
#' \code{\link{predict_EV_cargo_activities}}, which gives them \code{NA} scores
#' and lists them in a message when they are among the potential EV cargo.
#'
#' @examples
#' \dontrun{
#' EV_cargo_target_matrix = load_EV_cargo_target_matrix(organism = "mouse")
#' }
#'
#' @export
#'
load_EV_cargo_target_matrix <- function(organism = c("mouse", "human"),
                                        cache_dir = tools::R_user_dir("EVNet", which = "cache"),
                                        timeout = 14400) {
  organism <- match.arg(organism)
  path <- download_EVNet_file(EV_cargo_target_matrix_files[[organism]], "EV cargo-target matrix",
                              organism, cache_dir, timeout)
  EV_cargo_target_matrix <- readRDS(path)
  message("Loaded the ", organism, " EV cargo-target matrix: ", nrow(EV_cargo_target_matrix),
          " target genes x ", ncol(EV_cargo_target_matrix), " EV cargo.")
  EV_cargo_target_matrix
}

# Downloads a Zenodo file into cache_dir (only when missing or incomplete), checks its MD5
# checksum and returns its local path.
download_EVNet_file <- function(info, what, organism, cache_dir, timeout) {
  path <- file.path(cache_dir, info$file)
  if (file.exists(path) && file.size(path) == info$size) return(path)
  if (is.na(info$url))
    stop("The ", organism, " ", what, " is not available for download yet. ",
         "Build it with data-raw/build_EV_cargo_tf_matrix.R and save it as ", file.path(cache_dir, info$file))
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  message("Downloading the ", organism, " ", what, " (", round(info$size / 1e6), " MB) from Zenodo (doi:",
          info$doi, ") to ", cache_dir)
  old_options <- options(timeout = max(timeout, getOption("timeout")))
  on.exit(options(old_options), add = TRUE)
  tmp <- paste0(path, ".part")
  status <- tryCatch(utils::download.file(info$url, tmp, mode = "wb"),
                     error = function(e) { message(conditionMessage(e)); 1L })
  if (status != 0) {
    unlink(tmp)
    stop("The download failed. Try again, or download the file manually from ",
         info$url, " into ", cache_dir)
  }
  if (unname(tools::md5sum(tmp)) != info$md5) {
    unlink(tmp)
    stop("The downloaded file is incomplete or corrupted (MD5 checksum mismatch). Please try again.")
  }
  file.rename(tmp, path)
  path
}

# Zenodo files of the EV cargo-to-regulator matrices (CC-BY 4.0).
EV_cargo_tf_matrix_files <- list(
  mouse = list(
    file = "EV_cargo_tf_matrix.rds",
    url  = "https://zenodo.org/records/24734666/files/EV_cargo_tf_matrix.rds",
    doi  = "10.5281/zenodo.24734666",
    size = 36537840,
    md5  = "ffd9bf4455939887eefbe911aa626659"
  ),
  human = list(
    file = "EV_cargo_tf_matrix_human.rds",
    url  = "https://zenodo.org/records/24734666/files/EV_cargo_tf_matrix_human.rds",
    doi  = "10.5281/zenodo.24734666",
    size = 75428567,
    md5  = "6315ec182b64f4c676606cac77c0b608"
  )
)

#' @title Download and load an EV cargo-to-regulator matrix
#'
#' @description \code{load_EV_cargo_tf_matrix} downloads the mouse or human EV
#' cargo-to-regulator matrix from Zenodo (only the first time), checks its MD5
#' checksum, stores it in a local cache folder and loads it. This is the matrix that
#' \code{\link{get_EV_cargo_signaling_path}} needs to find the transcriptional regulators
#' through which an EV cargo is predicted to act on its target genes.
#'
#' @usage
#' load_EV_cargo_tf_matrix(organism = c("mouse", "human"),
#'                         cache_dir = tools::R_user_dir("EVNet", which = "cache"),
#'                         timeout = 3600)
#'
#' @inheritParams load_EV_cargo_target_matrix
#' @param timeout Maximum time in seconds allowed for the download. Default: 3600.
#'
#' @return A sparse matrix (\code{dgCMatrix}) with genes in rows and EV cargo in
#' columns. Each column contains the personalised PageRank scores of one EV cargo on
#' the ligand-signalling network, after \code{ltf_cutoff} (all but the top 1\% of the
#' scores are set to 0).
#'
#' @details The EV cargo-target matrix is this matrix multiplied by the gene
#' regulatory network, so both have the same EV cargo and settings
#' (\code{damping_factor = 0.5}, \code{ltf_cutoff = 0.99}). The matrices are built
#' with \code{data-raw/build_EV_cargo_tf_matrix.R} and deposited in Zenodo
#' (\doi{10.5281/zenodo.24734666}).
#'
#' \itemize{
#'   \item Mouse: \code{EV_cargo_tf_matrix.rds}, 37 MB, 22,521 genes x 19,790 EV cargo.
#'   \item Human: \code{EV_cargo_tf_matrix_human.rds}, 75 MB, 33,354 genes x 24,845 EV cargo.
#' }
#'
#' @examples
#' \dontrun{
#' EV_cargo_tf_matrix = load_EV_cargo_tf_matrix(organism = "mouse")
#' }
#'
#' @export
#'
load_EV_cargo_tf_matrix <- function(organism = c("mouse", "human"),
                                    cache_dir = tools::R_user_dir("EVNet", which = "cache"),
                                    timeout = 3600) {
  organism <- match.arg(organism)
  path <- download_EVNet_file(EV_cargo_tf_matrix_files[[organism]], "EV cargo-to-regulator matrix",
                              organism, cache_dir, timeout)
  EV_cargo_tf_matrix <- readRDS(path)
  message("Loaded the ", organism, " EV cargo-to-regulator matrix: ", nrow(EV_cargo_tf_matrix),
          " genes x ", ncol(EV_cargo_tf_matrix), " EV cargo.")
  EV_cargo_tf_matrix
}

#' @title Annotate EV cargo with their role and connectivity in the network
#'
#' @description \code{annotate_EV_cargo} Returns, for each EV cargo, its role in the
#' NicheNet v2 prior knowledge networks (ligand, receptor, transcriptional regulator), its number of
#' links, the evidence behind its gene regulatory links and its number of PubMed
#' citations. Use it to see why an EV cargo scores high: for example, an EV cargo
#' annotated as a transcriptional regulator in a single data source can score high through its
#' own regulatory links rather than through signalling.
#'
#' @usage
#' annotate_EV_cargo(EV_cargo, organism = c("mouse", "human"))
#'
#' @param EV_cargo Character vector of EV cargo (gene symbols).
#' @param organism "mouse" or "human".
#'
#' @return A tibble with one row per EV cargo (in the input order) and the columns
#' described in \code{\link{EV_cargo_annotation_mouse}}. EV cargo that are not in the
#' networks get \code{NA}.
#'
#' @examples
#' annotate_EV_cargo(c("Scly", "Mtdh", "Ifi35", "Tnf"), organism = "mouse")
#'
#' @export
#'
annotate_EV_cargo <- function(EV_cargo, organism = c("mouse", "human")) {
  organism <- match.arg(organism)
  annotation <- if (organism == "mouse") EVNet::EV_cargo_annotation_mouse else EVNet::EV_cargo_annotation_human
  out <- annotation[match(EV_cargo, annotation$EV_cargo), ]
  out$EV_cargo <- EV_cargo
  out
}
