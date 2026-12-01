# This file is part of EVNet.
#
# Functions adapted from nichenetr v2.2.0 (R/application_prediction.R),
# https://github.com/saeyslab/nichenetr (commit f9906f3, 5 September 2024).
# Copyright (C) 2018-2024 the nichenetr authors (Robin Browaeys, Chananchida Sang-aram et al.).
# Modifications copyright (C) 2024-2026 Estefania Torrejon and the EVNet authors.
# Changes: identifiers renamed from "ligand" to "EV_cargo"; functions not used by EVNet
# removed; predict_EV_cargo_activities() reports EV cargo without predicted targets,
# warns about low AUROC, can add p-values and network annotation; bootstrap_EV_cargo_activity_analysis() and
# calculate_p_value_bootstrap() and get_expressed_genes() adapted from nichenetr 2.2.0 with
# the changes described in their help pages. See NICHENET_DIFFERENCES.md and inst/COPYRIGHTS.
#
# Distributed under the GNU General Public License version 3 (see LICENSE).

#' @title Predict activities of EV_cargo in regulating expression of a gene set of interest
#'
#' @description \code{predict_EV_cargo_activities} Predict activities of EV_cargo in regulating expression of a gene set of interest. EV_cargo activities are defined as how well they predict the observed transcriptional response (i.e. gene set) according to the NicheNet model.
#'
#' @usage
#' predict_EV_cargo_activities(geneset, background_expressed_genes, EV_cargo_target_matrix, potential_EV_cargo,
#'                             single = TRUE, n_iter = 0, seed = NULL, n_cores = 1,
#'                             annotate = NULL, ...)
#'
#' @param geneset Character vector of the gene symbols of genes of which the expression is potentially affected by EV_cargo from the interacting cell.
#' @param background_expressed_genes Character vector of gene symbols of the background, non-affected, genes (can contain the symbols of the affected genes as well).
#' @param EV_cargo_target_matrix The NicheNet EV_cargo-target matrix denoting regulatory potential scores between EV_cargo and targets (EV_cargo in columns).
#' @param potential_EV_cargo Character vector giving the gene symbols of the potentially active EV_cargo you want to define EV_cargo activities for.
#' @param single TRUE if you want to calculate EV_cargo activity scores by considering every EV_cargo individually (recommended). FALSE if you want to calculate EV_cargo activity scores as variable importances of a multi-EV_cargo classification model.
#' @param n_iter Number of random gene sets used to compute p-values (see \code{\link{bootstrap_EV_cargo_activity_analysis}}). Default: 0, no p-values. Use at least 1000 when p-values are wanted. Only available with \code{single = TRUE}.
#' @param seed Optional integer seed for the random gene sets, to make the p-values reproducible.
#' @param n_cores Number of cores used to compute the p-values (with "mclapply" on Linux and macOS, "parLapply" on Windows). Default: 1.
#' @param annotate \code{NULL} (default), "mouse" or "human". If an organism is given, the annotation columns of \code{\link{annotate_EV_cargo}} (role in the network, number of links, evidence behind gene regulatory links, PubMed citations) are added to the output.
#' @param ... Additional parameters for get_multi_EV_cargo_importances if single = FALSE.
#'
#' @return A tibble giving several EV_cargo activity scores. Following columns in the tibble: $test_EV_cargo, $auroc, $aupr, $aupr_corrected and $pearson. When \code{n_iter > 0}, also $pval (random gene set p-value of $aupr_corrected) and $p_adj (Benjamini-Hochberg adjusted p-value). With \code{annotate}, also the columns of \code{\link{annotate_EV_cargo}}.
#'
#' @details Some EV cargo have no predicted target genes: their column in the
#' EV_cargo-target matrix is all zeros (they never reach a gene regulator in the
#' network), or it is constant across the background genes. Their activity cannot
#' be estimated, so all their scores are \code{NA} and they are placed last when
#' sorting by score. A message lists them.
#'
#' A warning is given when even the highest AUROC among the EV cargo is below 0.6
#' (0.5 means random prediction): the gene set is then poorly explained by any of
#' the EV cargo, and the ranking should be interpreted with caution. The 0.6
#' threshold is a rule of thumb, not a statistical test. \code{n_iter} asks
#' whether an EV cargo explains the gene set better than random gene sets of the
#' same size; with large gene sets, or gene sets rich in well-connected genes, many
#' EV cargo can pass this test.
#'
#' @examples
#' \dontrun{
#' EV_cargo_target_matrix = load_EV_cargo_target_matrix(organism = "human")
#' potential_EV_cargo = c("TNF","BMP2","IL4")
#' geneset = c("SOCS2","SOCS3", "IRF1")
#' background_expressed_genes = c("SOCS2","SOCS3","IRF1","ICAM1","ID1","ID2","ID3")
#' EV_cargo_activities = predict_EV_cargo_activities(geneset = geneset, background_expressed_genes = background_expressed_genes, EV_cargo_target_matrix = EV_cargo_target_matrix, potential_EV_cargo = potential_EV_cargo)
#' # with p-values from 1000 random gene sets
#' EV_cargo_activities = predict_EV_cargo_activities(geneset = geneset, background_expressed_genes = background_expressed_genes, EV_cargo_target_matrix = EV_cargo_target_matrix, potential_EV_cargo = potential_EV_cargo, n_iter = 1000, seed = 1, n_cores = 4)
#' }
#'
#' @import data.table
#' @export
#'
predict_EV_cargo_activities = function(geneset,background_expressed_genes,EV_cargo_target_matrix, potential_EV_cargo, single = TRUE, n_iter = 0, seed = NULL, n_cores = 1, annotate = NULL, ...){
  if (!is.null(annotate))
    annotate = match.arg(annotate, c("mouse", "human"))
  if (!is.numeric(n_iter) || length(n_iter) != 1 || n_iter < 0)
    stop("n_iter should be a single number >= 0")
  if (n_iter > 0 && single == FALSE)
    stop("p-values (n_iter > 0) are only available with single = TRUE")

  # EVNet addition: report EV cargo whose scores are constant across the genes used for
  # scoring (e.g. all-zero columns); they get NA activity scores
  genes_in_matrix = intersect(union(background_expressed_genes, geneset), rownames(EV_cargo_target_matrix))
  EV_cargo_in_matrix = intersect(potential_EV_cargo, colnames(EV_cargo_target_matrix))
  if (length(genes_in_matrix) > 0 & length(EV_cargo_in_matrix) > 0){
    scores = EV_cargo_target_matrix[genes_in_matrix, EV_cargo_in_matrix, drop = FALSE]
    no_targets = EV_cargo_in_matrix[apply(scores, 2, function(x) all(x == x[1]))]
    if (length(no_targets) > 0)
      message(length(no_targets), " EV cargo have no predicted target genes among the background genes, so their activity scores are NA: ",
              paste(no_targets, collapse = ", "))
  }

  EV_cargo_activities = EV_cargo_activity_scores(geneset, background_expressed_genes, EV_cargo_target_matrix, potential_EV_cargo, single = single, ...)

  # EVNet addition: p-values from random gene sets
  if (n_iter > 0){
    bootstrap_results = bootstrap_EV_cargo_activity_analysis(expressed_genes_receiver = background_expressed_genes, geneset_oi = geneset,
                                                             background_expressed_genes = background_expressed_genes,
                                                             EV_cargo_target_matrix = EV_cargo_target_matrix,
                                                             potential_EV_cargo = potential_EV_cargo, n_iter = n_iter, seed = seed,
                                                             n_cores = n_cores,
                                                             parallel_func = ifelse(Sys.info()[["sysname"]] == "Windows", "parLapply", "mclapply"))
    p_values = calculate_p_value_bootstrap(bootstrap_results, EV_cargo_activities, metric = "aupr_corrected")
    EV_cargo_activities = EV_cargo_activities %>% left_join(p_values %>% select(test_EV_cargo, pval, p_adj), by = "test_EV_cargo")
  }

  # EVNet addition: role and connectivity of each EV cargo in the network
  if (!is.null(annotate))
    EV_cargo_activities = EV_cargo_activities %>%
      left_join(annotate_EV_cargo(EV_cargo_activities$test_EV_cargo, organism = annotate), by = c("test_EV_cargo" = "EV_cargo"))

  # EVNet addition: warn when no EV cargo predicts the gene set clearly better than random
  best_auroc = suppressWarnings(max(EV_cargo_activities$auroc, na.rm = TRUE))
  if (is.finite(best_auroc) && best_auroc < 0.6)
    warning("The highest AUROC among the EV cargo is ", round(best_auroc, 3), " (0.5 = random prediction), ",
            "so the ranking may not be much better than chance; interpret it with caution.",
            if (n_iter == 0) " Use n_iter (e.g. 1000) to compare with random gene sets." else "", call. = FALSE)

  return(EV_cargo_activities)
}

# Activity scores as computed by nichenetr's predict_ligand_activities(), without the EVNet
# checks and warnings (also used for every random gene set in the bootstrap).
EV_cargo_activity_scores = function(geneset, background_expressed_genes, EV_cargo_target_matrix, potential_EV_cargo, single = TRUE, ...){
  setting = list(geneset) %>%
    lapply(EVNet:::convert_gene_list_settings_evaluation, name = "gene set", EV_cargo_oi = potential_EV_cargo, background = background_expressed_genes)
  if (single == TRUE){
    settings_EV_cargo_prediction = setting %>%
      convert_settings_EV_cargo_prediction(all_EV_cargo = potential_EV_cargo, validation = FALSE, single = TRUE)
    EV_cargo_importances = settings_EV_cargo_prediction %>% lapply(EVNet:::get_single_EV_cargo_importances,EV_cargo_target_matrix = EV_cargo_target_matrix, known = FALSE) %>% bind_rows()

  } else {
    settings_EV_cargo_prediction = setting %>%
      convert_settings_EV_cargo_prediction(all_EV_cargo = potential_EV_cargo, validation = FALSE, single = FALSE)
    EV_cargo_importances = settings_EV_cargo_prediction %>% lapply(EVNet:::get_multi_EV_cargo_importances,EV_cargo_target_matrix = EV_cargo_target_matrix, known = FALSE, ...) %>% bind_rows()

  }
  return(EV_cargo_importances %>% select(test_EV_cargo,auroc,aupr,aupr_corrected, pearson))
}

#' @title Run EV_cargo activity analysis on random gene sets
#'
#' @description \code{bootstrap_EV_cargo_activity_analysis} Randomly samples gene sets of the same size as the gene set of interest from the genes expressed in the recipient cells, and computes the EV_cargo activity scores for each of them. These random gene sets give the null distribution used by \code{\link{calculate_p_value_bootstrap}}.
#'
#' @usage
#' bootstrap_EV_cargo_activity_analysis(expressed_genes_receiver, geneset_oi, background_expressed_genes,
#'                                      EV_cargo_target_matrix, potential_EV_cargo, n_iter = 1000, seed = NULL,
#'                                      n_cores = 1, parallel_func = "mclapply")
#'
#' @param expressed_genes_receiver Genes expressed in the recipient cells. Random gene sets are drawn from the genes that are also in \code{background_expressed_genes} and in the EV_cargo-target matrix.
#' @param geneset_oi Character vector of the gene symbols of genes of which the expression is potentially affected by EV_cargo. Its size (counting only genes in the EV_cargo-target matrix) sets the size of the random gene sets.
#' @inheritParams predict_EV_cargo_activities
#' @param n_iter Number of random gene sets. Default: 1000. The smallest possible p-value is 1/(n_iter + 1).
#' @param seed Optional integer seed for the random gene sets, to make the results reproducible. The random number state of the session is restored afterwards.
#' @param n_cores Number of cores to use. Default: 1.
#' @param parallel_func Parallelization function: "mclapply" (Linux and macOS) or "parLapply" (all systems, including Windows). Default: "mclapply".
#'
#' @return A list of \code{n_iter} tibbles, each with the output of \code{\link{predict_EV_cargo_activities}} for one random gene set.
#'
#' @details This is a random gene set test: it asks whether an EV cargo explains the
#' gene set of interest better than it explains random sets of expressed genes of the
#' same size. It does not randomize the network.
#'
#' Adapted from \code{nichenetr::bootstrap_ligand_activity_analysis()}. Differences:
#' the default number of iterations is 1000 instead of 10; a \code{seed} argument is
#' added; random gene sets are drawn only from expressed genes that are in the
#' background and in the matrix, with the same number of genes in the matrix as the
#' gene set of interest; and the matrix is restricted to these genes once before the
#' loop, which gives identical scores in less time.
#'
#' @examples
#' \dontrun{
#' EV_cargo_target_matrix = load_EV_cargo_target_matrix(organism = "mouse")
#' bootstrap_results = bootstrap_EV_cargo_activity_analysis(expressed_genes_receiver, geneset_oi, background_expressed_genes,
#'                                      EV_cargo_target_matrix, potential_EV_cargo, n_iter = 1000, seed = 1)
#' EV_cargo_activities = predict_EV_cargo_activities(geneset_oi, background_expressed_genes, EV_cargo_target_matrix, potential_EV_cargo)
#' p_values = calculate_p_value_bootstrap(bootstrap_results, EV_cargo_activities, metric = "aupr_corrected")
#' }
#'
#' @export
#'
bootstrap_EV_cargo_activity_analysis = function(expressed_genes_receiver, geneset_oi, background_expressed_genes,
                                                EV_cargo_target_matrix, potential_EV_cargo, n_iter = 1000, seed = NULL,
                                                n_cores = 1, parallel_func = "mclapply"){
  if (!(parallel_func %in% c("mclapply", "parLapply")))
    stop("parallel_func must be 'mclapply' or 'parLapply'")
  if (!is.numeric(n_iter) || length(n_iter) != 1 || n_iter < 1)
    stop("n_iter should be a single number >= 1")
  if (Sys.info()[["sysname"]] == "Windows" && parallel_func == "mclapply" && n_cores > 1){
    warning("Setting 'n_cores' to 1 as Windows cannot use mclapply. Use parallel_func = 'parLapply' instead.")
    n_cores = 1
  }

  # Genes used for scoring, pool of genes for the random gene sets, and gene set size
  background = intersect(background_expressed_genes, rownames(EV_cargo_target_matrix))
  pool = intersect(expressed_genes_receiver, background)
  size = length(intersect(geneset_oi, rownames(EV_cargo_target_matrix)))
  if (size == 0)
    stop("None of the genes in geneset_oi are in the EV_cargo_target_matrix")
  if (size >= length(pool))
    stop("geneset_oi has as many or more genes than the pool of expressed background genes to sample from")
  EV_cargo = intersect(potential_EV_cargo, colnames(EV_cargo_target_matrix))
  if (length(EV_cargo) == 0)
    stop("None of the potential_EV_cargo are in the EV_cargo_target_matrix")

  # Scores only use the rows of the background genes, so restricting the matrix gives
  # identical results and makes each iteration faster
  EV_cargo_target_matrix = EV_cargo_target_matrix[background, EV_cargo, drop = FALSE]

  # Draw all random gene sets first, so the results do not depend on n_cores
  if (!is.null(seed)){
    if (exists(".Random.seed", envir = globalenv())){
      old_seed = get(".Random.seed", envir = globalenv())
      on.exit(assign(".Random.seed", old_seed, envir = globalenv()), add = TRUE)
    }
    set.seed(seed)
  }
  random_genesets = lapply(seq_len(n_iter), function(i) sample(pool, size = size))

  run_one = function(random_geneset){
    suppressWarnings(EV_cargo_activity_scores(geneset = random_geneset, background_expressed_genes = background,
                                              EV_cargo_target_matrix = EV_cargo_target_matrix, potential_EV_cargo = EV_cargo))
  }

  if (n_cores == 1){
    perms = lapply(random_genesets, run_one)
  } else if (parallel_func == "mclapply"){
    perms = parallel::mclapply(random_genesets, run_one, mc.cores = n_cores)
  } else {
    if (Sys.info()[["sysname"]] == "Windows"){
      clust = parallel::makeCluster(n_cores)
      parallel::clusterEvalQ(clust, {library(EVNet); library(tidyverse)})
    } else {
      clust = parallel::makeCluster(n_cores, type = "FORK")
    }
    on.exit(parallel::stopCluster(clust), add = TRUE)
    perms = parallel::parLapply(clust, random_genesets, run_one)
  }
  return(perms)
}

#' @title Calculate EV_cargo p-values from the random gene set analysis
#'
#' @description \code{calculate_p_value_bootstrap} For each EV_cargo, compares its activity score for the gene set of interest with its scores for the random gene sets of \code{\link{bootstrap_EV_cargo_activity_analysis}}.
#'
#' @usage
#' calculate_p_value_bootstrap(bootstrap_results, EV_cargo_activities, metric = "aupr_corrected")
#'
#' @param bootstrap_results Output of \code{\link{bootstrap_EV_cargo_activity_analysis}}.
#' @param EV_cargo_activities Output of \code{\link{predict_EV_cargo_activities}}.
#' @param metric Activity score to use. Default: "aupr_corrected".
#'
#' @return A tibble with columns $test_EV_cargo; $total, the number of random gene sets with a score equal to or higher than the observed score; $pval, the empirical p-value (total + 1) / (n_iter + 1); and $p_adj, the Benjamini-Hochberg adjusted p-value across EV_cargo. EV_cargo without predicted targets get NA.
#'
#' @details Adapted from \code{nichenetr::calculate_p_value_bootstrap()}, which
#' computes \code{total / n_iter} and counts only strictly higher random scores. That
#' can return p = 0, which is not a valid p-value for a finite number of random gene
#' sets. EV-Net uses the standard empirical p-value (total + 1) / (n_iter + 1), counts
#' ties as at least as extreme, and adds the adjusted p-value.
#'
#' @examples
#' \dontrun{
#' p_values = calculate_p_value_bootstrap(bootstrap_results, EV_cargo_activities, metric = "aupr_corrected")
#' }
#'
#' @export
#'
calculate_p_value_bootstrap = function(bootstrap_results, EV_cargo_activities, metric = "aupr_corrected"){
  n_iter = length(bootstrap_results)
  null = bootstrap_results %>% bind_rows(.id = "round") %>%
    select(round, test_EV_cargo, null_metric = all_of(metric))
  observed = EV_cargo_activities %>% select(test_EV_cargo, observed_metric = all_of(metric))
  p_values = null %>% inner_join(observed, by = "test_EV_cargo") %>%
    group_by(test_EV_cargo) %>%
    summarise(total = sum(null_metric >= observed_metric), .groups = "drop") %>%
    mutate(pval = (total + 1) / (n_iter + 1))
  p_values$p_adj = stats::p.adjust(p_values$pval, method = "BH", n = sum(!is.na(p_values$pval)))
  p_values %>% arrange(pval)
}
#' @title Infer weighted active EV_cargo-target links between a possible EV_cargo and target genes of interest
#'
#' @description \code{get_weighted_EV_cargo_target_links} Infer active EV_cargo target links between possible EV_cargo and genes belonging to a gene set of interest: consider the intersect between the top n targets of a EV_cargo and the gene set.
#'
#' @usage
#' get_weighted_EV_cargo_target_links(EV_cargo, geneset,EV_cargo_target_matrix,n = 250)
#'
#' @param geneset Character vector of the gene symbols of genes of which the expression is potentially affected by EV_cargo from the interacting cell.
#' @param EV_cargo Character vector giving the gene symbols of the potentially active EV_cargo for which you want to find target genes.
#' @param n The top n of targets per EV_cargo that will be considered. Default: 250.
#' @inheritParams predict_EV_cargo_activities
#'
#' @return A tibble with columns EV_cargo, target and weight (i.e. regulatory potential score).
#'
#' @examples
#' \dontrun{
#' EV_cargo_target_matrix = load_EV_cargo_target_matrix(organism = "human")
#' potential_EV_cargo = "TNF"
#' geneset = c("SOCS2","SOCS3", "IRF1")
#' active_EV_cargo_target_links_df = get_weighted_EV_cargo_target_links(EV_cargo = potential_EV_cargo, geneset = geneset, EV_cargo_target_matrix = EV_cargo_target_matrix, n = 250)
#' }
#'
#' @export
#'
get_weighted_EV_cargo_target_links = function(EV_cargo, geneset,EV_cargo_target_matrix,n = 250){
  top_n_score = EV_cargo_target_matrix[,EV_cargo] %>% sort(decreasing = T) %>% head(n) %>% min()
  targets = intersect(EV_cargo_target_matrix[,EV_cargo] %>% .[. >= top_n_score ] %>% names(),geneset)
  if (length(targets) == 0){
    EV_cargo_target_weighted_df = tibble(EV_cargo = EV_cargo, target = NA, weight = NA)
  } else if (length(targets) == 1) {
    EV_cargo_target_weighted_df = tibble(EV_cargo = EV_cargo, target = targets, weight = EV_cargo_target_matrix[targets,EV_cargo])
  } else {
    EV_cargo_target_weighted_df = tibble(EV_cargo = EV_cargo, target = names(EV_cargo_target_matrix[targets,EV_cargo])) %>% inner_join(tibble(target = names(EV_cargo_target_matrix[targets,EV_cargo]), weight = EV_cargo_target_matrix[targets,EV_cargo]), by = "target")
  }
  return(EV_cargo_target_weighted_df)
}
#' @title Prepare heatmap visualization of the EV_cargo-target links starting from a EV_cargo-target tibble.
#'
#' @description \code{prepare_EV_cargo_target_visualization} Prepare heatmap visualization of the EV_cargo-target links starting from a EV_cargo-target tibble. Get regulatory potential scores between all pairs of EV_cargo and targets documented in this tibble. For better visualization, we propose to define a quantile cutoff on the EV_cargo-target scores.
#'
#' @usage
#' prepare_EV_cargo_target_visualization(EV_cargo_target_df, EV_cargo_target_matrix, cutoff = 0.25)
#'
#' @param cutoff Quantile cutoff on the EV_cargo-target scores of the input weighted EV_cargo-target network. Scores under this cutoff will be set to 0.
#' @param EV_cargo_target_df Tibble with columns 'EV_cargo', 'target' and 'weight' to indicate EV_cargo-target regulatory potential scores of interest.
#' @inheritParams predict_EV_cargo_activities
#'
#' @return A matrix giving the EV_cargo-target regulatory potential scores between EV_cargo of interest and their targets genes part of the gene set of interest.
#'
#' @examples
#' \dontrun{
#' EV_cargo_target_matrix = load_EV_cargo_target_matrix(organism = "human")
#' geneset = c("SOCS2","SOCS3", "IRF1")
#' potential_EV_cargo = c("TNF","BMP2","IL4")
#' active_EV_cargo_target_links_df = potential_EV_cargo %>% lapply(get_weighted_EV_cargo_target_links, geneset = geneset, EV_cargo_target_matrix = EV_cargo_target_matrix, n = 250) %>% bind_rows()
#' active_EV_cargo_target_links = prepare_EV_cargo_target_visualization(EV_cargo_target_df = active_EV_cargo_target_links_df, EV_cargo_target_matrix = EV_cargo_target_matrix, cutoff = 0.25)
#' }
#'
#' @export
#'
prepare_EV_cargo_target_visualization = function(EV_cargo_target_df, EV_cargo_target_matrix, cutoff = 0.25){

  # define a cutoff on the EV_cargo-target links
  cutoff_include_all_EV_cargo = EV_cargo_target_df$weight %>% quantile(cutoff)

  # give a score of 0 to EV_cargo-target links not higher than the defined cutoff
  EV_cargo_target_matrix_oi = EV_cargo_target_matrix
  EV_cargo_target_matrix_oi[EV_cargo_target_matrix_oi < cutoff_include_all_EV_cargo] = 0

  # consider only targets belonging to the top250 targets of individual EV_cargo and with at least one EV_cargo-link with score higher than the defined cutoff
  EV_cargo_target_vis = EV_cargo_target_matrix_oi[EV_cargo_target_df$target %>% unique(),EV_cargo_target_df$EV_cargo %>% unique()]
  dim(EV_cargo_target_vis) = c(length(EV_cargo_target_df$target %>% unique()), length(EV_cargo_target_df$EV_cargo %>% unique()))
  all_targets = EV_cargo_target_df$target %>% unique()
  all_EV_cargo = EV_cargo_target_df$EV_cargo %>% unique()
  rownames(EV_cargo_target_vis) = all_targets
  colnames(EV_cargo_target_vis) = all_EV_cargo

  keep_targets = all_targets[EV_cargo_target_vis %>% apply(1,sum) > 0]
  keep_EV_cargo = all_EV_cargo[EV_cargo_target_vis %>% apply(2,sum) > 0]


  EV_cargo_target_vis_filtered = EV_cargo_target_vis[keep_targets,keep_EV_cargo]


  if(is.matrix(EV_cargo_target_vis_filtered)){
    rownames(EV_cargo_target_vis_filtered) = keep_targets
    colnames(EV_cargo_target_vis_filtered) = keep_EV_cargo

  } else {
    dim(EV_cargo_target_vis_filtered) = c(length(keep_targets), length(keep_EV_cargo))
    rownames(EV_cargo_target_vis_filtered) = keep_targets
    colnames(EV_cargo_target_vis_filtered) = keep_EV_cargo
  }

  if(nrow(EV_cargo_target_vis_filtered) > 1 & ncol(EV_cargo_target_vis_filtered) > 1){
    distoi = dist(1-cor(t(EV_cargo_target_vis_filtered)))
    hclust_obj = hclust(distoi, method = "ward.D2")
    order_targets = hclust_obj$labels[hclust_obj$order]

    distoi_targets = dist(1-cor(EV_cargo_target_vis_filtered))
    hclust_obj = hclust(distoi_targets, method = "ward.D2")
    order_EV_cargo = hclust_obj$labels[hclust_obj$order]

  } else {
    order_targets = rownames(EV_cargo_target_vis_filtered)
    order_EV_cargo = colnames(EV_cargo_target_vis_filtered)
  }

  vis_EV_cargo_target_network = EV_cargo_target_vis_filtered[order_targets,order_EV_cargo]
  dim(vis_EV_cargo_target_network) = c(length(order_targets), length(order_EV_cargo))
  rownames(vis_EV_cargo_target_network) = order_targets
  colnames(vis_EV_cargo_target_network) = order_EV_cargo
  return(vis_EV_cargo_target_network)

}

#' @keywords internal
#' 
get_weighted_EV_cargo_receptor_links = function(best_upstream_EV_cargo, expressed_receptors, lr_network, weighted_networks_lr_sig) {

  lr_network <- lr_network %>% distinct(from, to)
  weighted_networks_lr <- inner_join(weighted_networks_lr_sig, lr_network, by = c("from","to"))

  lr_network_top <- lr_network %>% filter(from %in% best_upstream_EV_cargo & to %in% expressed_receptors) %>% distinct(from,to)
  best_upstream_receptors <- lr_network_top %>% pull(to) %>% unique()

  lr_network_top_df_long <- weighted_networks_lr %>% filter(from %in% best_upstream_EV_cargo & to %in% best_upstream_receptors)

  return(lr_network_top_df_long)

}


#' @title Determine the expressed genes of a cell type
#'
#' @description \code{get_expressed_genes} Returns the genes expressed in the given cell type(s), defined as the genes detected (value > 0) in at least a fraction \code{pct} of their cells. Useful to define the background genes and the expressed interactors of the recipient cells.
#'
#' @usage
#' get_expressed_genes(celltype_oi, object, ...)
#'
#' \method{get_expressed_genes}{default}(celltype_oi, object, celltype_annot, pct = 0.1, ...)
#'
#' \method{get_expressed_genes}{Seurat}(celltype_oi, object, pct = 0.1, assay_oi = NULL, ...)
#'
#' @param celltype_oi Character vector of cell type(s) to consider. For a Seurat object, these must be cell identities from \code{Idents(object)}.
#' @param object A matrix (dense or sparse) with genes in rows and cells in columns, or a Seurat object.
#' @param celltype_annot (default method) Vector with the cell type of each column of \code{object}.
#' @param pct Minimum fraction of cells of the cell type(s) in which a gene must be detected. Default: 0.10. A lower fraction (such as 0.10) suits droplet-based data (e.g. 10X); a higher one suits full-length protocols such as Smart-seq2.
#' @param assay_oi (Seurat method) Assay to use. Default: \code{NULL}, the default assay of the object.
#' @param ... (Seurat method) Additional arguments passed to \code{GetAssayData}, e.g. \code{layer = "counts"}. The default layer is "data".
#'
#' @return A character vector with the symbols of the expressed genes.
#'
#' @details Adapted from \code{nichenetr::get_expressed_genes()} (nichenetr 2.2.0).
#' Differences: several cell types can be given to the default method, and cells
#' without annotation (\code{NA}) are ignored (nichenetr compared with \code{==},
#' which fails in both cases); the Seurat method takes
#' the object as \code{object}, as the generic does (nichenetr named it
#' \code{seurat_obj}, so calls by name failed); and the fraction of cells is computed
#' with \code{Matrix::rowSums()} instead of \code{apply()}, which gives the same genes
#' without converting sparse matrices to dense ones.
#'
#' @examples
#' \dontrun{
#' # Seurat object (cell identities set with Idents)
#' expressed_genes_receiver = get_expressed_genes("Kupffer cell", seurat_obj, pct = 0.10)
#' # Matrix and a vector of cell type annotations
#' expressed_genes_receiver = get_expressed_genes("Kupffer cell", counts_matrix,
#'                                                celltype_annot = cell_types, pct = 0.10)
#' }
#'
#' @export
#'
get_expressed_genes = function(celltype_oi, object, ...){
  UseMethod("get_expressed_genes", object)
}

# Genes detected in at least a fraction pct of the columns (cells) of exprs_mat
expressed_in_fraction = function(exprs_mat, pct){
  fraction = Matrix::rowSums(exprs_mat > 0) / ncol(exprs_mat)
  names(fraction)[fraction >= pct]
}

#' @rdname get_expressed_genes
#' @export
#'
get_expressed_genes.default = function(celltype_oi, object, celltype_annot, pct = 0.1, ...){
  if (length(celltype_annot) != ncol(object))
    stop("Length of celltype_annot is not equal to the number of cells (columns of object)")
  if (!all(celltype_oi %in% celltype_annot))
    stop("One or more cell types in celltype_oi are not in celltype_annot")
  expressed_in_fraction(object[, celltype_annot %in% celltype_oi, drop = FALSE], pct)
}

#' @rdname get_expressed_genes
#' @export
#'
get_expressed_genes.Seurat = function(celltype_oi, object, pct = 0.1, assay_oi = NULL, ...){
  requireNamespace("Seurat")
  if (is.null(assay_oi)){
    assay_oi = Seurat::DefaultAssay(object)
  } else if (!assay_oi %in% Seurat::Assays(object)){
    stop("assay_oi not found in the Seurat object")
  }
  if (assay_oi == "Spatial")
    warning("The Spatial assay will be used to define expressed genes. If the spatial data is spot-based (mixtures of cells) rather than single-cell resolution, we recommend against using it directly.")

  identities = Seurat::Idents(object)
  if (!all(celltype_oi %in% unique(identities)))
    stop("One or more cell types in celltype_oi are not among the Idents of the Seurat object")
  cells_oi = names(identities)[identities %in% celltype_oi]
  exprs_mat = Seurat::GetAssayData(object, assay = assay_oi, ...)
  exprs_mat = exprs_mat[, intersect(colnames(exprs_mat), cells_oi), drop = FALSE]
  if (length(cells_oi) != ncol(exprs_mat))
    warning("Not all cells of interest are in the expression matrix.")
  expressed_in_fraction(exprs_mat, pct)
}
