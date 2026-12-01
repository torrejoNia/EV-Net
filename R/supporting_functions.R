# This file is part of EVNet.
#
# Functions adapted from nichenetr v2.2.0 (R/supporting_functions.R),
# https://github.com/saeyslab/nichenetr (commit f9906f3, 5 September 2024).
# Copyright (C) 2018-2024 the nichenetr authors (Robin Browaeys, Chananchida Sang-aram et al.).
# Modifications copyright (C) 2024-2026 Estefania Torrejon and the EVNet authors.
# Changes: identifiers renamed from "ligand" to "EV_cargo"; functions not used by EVNet
# removed; classification_evaluation_continuous_pred() returns NA scores for constant
# predictions; gene symbol conversion functions restored (default ortholog table version 2).
# See NICHENET_DIFFERENCES.md and inst/COPYRIGHTS.
#
# Distributed under the GNU General Public License version 3 (see LICENSE).


evaluate_target_prediction_strict = function(response,prediction,continuous = TRUE, prediction_response_df = FALSE){
  response_df = tibble(gene = names(response), response = response)
  prediction_df = tibble(gene = names(prediction), prediction = prediction)
  combined = inner_join(response_df,prediction_df, by = "gene")
  if (nrow(combined) == 0)
    stop("Gene names in response don't accord to gene names in EV_cargo-target matrix (did you consider differences human-mouse namings?)")
  prediction_vector = combined$prediction
  names(prediction_vector) = combined$gene
  response_vector = combined$response
  names(response_vector) = combined$gene
  if (continuous == TRUE){
    performance = classification_evaluation_continuous_pred(prediction_vector,response_vector)

  } else{
    performance = classification_evaluation_categorical_pred(prediction_vector,response_vector)
  }
  if (prediction_response_df == TRUE){
    output = list(performance = performance, prediction_response_df = combined)
    return(output)
  } else {
    return(performance)
  }

}

classification_evaluation_continuous_pred = function(prediction,response, iregulon = TRUE){

  # EVNet change: nichenetr returns NA only when both vectors are constant. When only the
  # prediction is constant (e.g. an EV cargo whose column is all zeros), the precision-recall
  # curve gets precision = 1 at recall = 0 and the AUPR becomes about 0.5, ranking that EV
  # cargo first. A constant prediction carries no information, so return NA instead.
  if (is.null(prediction) | is.null(response) || sd(response) == 0 || sd(prediction) == 0){ # problems can occur otherwise in these leave-one-in models
    return(dplyr::tibble(auroc = NA,
                         aupr = NA,
                         aupr_corrected = NA,
                         sensitivity_roc = NA,
                         specificity_roc = NA,
                         mean_rank_GST_log_pval = NA,
                         auc_iregulon = NA,
                         auc_iregulon_corrected = NA,
                         pearson = NA,
                         spearman = NA))
  }
  prediction_ROCR = ROCR::prediction(prediction, response)
  performance1 = ROCR::performance(prediction_ROCR, measure="tpr", x.measure="fpr")

  performance2 = ROCR::performance(prediction_ROCR, measure="prec", x.measure="rec")
  performance = tibble(tpr = performance1@y.values[[1]], fpr=performance1@x.values[[1]], precision=performance2@y.values[[1]], recall=performance2@x.values[[1]])

  performance = performance %>% replace_na(list(recall=0, precision=1))

  aupr = caTools::trapz(performance$recall, performance$precision)
  pos_class = sum(response)
  total = length(response)
  aupr_random = pos_class/total


  metrics = get_split_auroc(prediction, response)

  sensitivity = metrics$auroc_sensitivity
  specificity = metrics$auroc_specificity
  auroc = metrics$auroc

  cor_p = cor(prediction, response)
  cor_s = cor(prediction, response, method = "s")

  cor_p_pval = suppressWarnings(cor.test(as.numeric(prediction), as.numeric(response))) %>% .$p.value
  cor_s_pval = suppressWarnings(cor.test(as.numeric(prediction), as.numeric(response), method =  "s")) %>% .$p.value

  # Mean rank GST calculated if limma is installed
  mean_rank_GST = ifelse(rlang::is_installed("limma"), limma::wilcoxGST(response, prediction), NA)

  # Calculate the AUC-iRegulon
  output_iregulon = list()
  if (iregulon){
    output_iregulon = calculate_auc_iregulon(prediction,response)
  }

  tbl_perf = tibble(auroc = auroc,
                    aupr = aupr,
                    aupr_corrected = aupr - aupr_random,
                    sensitivity_roc = sensitivity,
                    specificity_roc = specificity,
                    mean_rank_GST_log_pval = -log(mean_rank_GST),
                    auc_iregulon = output_iregulon$auc_iregulon,
                    auc_iregulon_corrected = output_iregulon$auc_iregulon_corrected,
                    pearson_log_pval = -log10(cor_p_pval),
                    spearman_log_pval = -log10(cor_s_pval),
                    pearson = cor_p,
                    spearman = cor_s)

  # Remove mean_rank_GST if limma is not installed
  if (!rlang::is_installed("limma")) {
    tbl_perf = tbl_perf %>% select(-mean_rank_GST_log_pval)
  }

  return(tbl_perf)
}

classification_evaluation_categorical_pred = function(predictions, response) {
  # print(head(predictions))
  # print(length(predictions))

  if (sd(response) == 0){ # if all response is the same
    return(dplyr::tibble(accuracy = NA,
                         recall = NA,
                         specificity = NA,
                         precision = NA,
                         F1 =  NA,
                         F05 = NA,
                         F2 = NA,
                         mcc = NA,
                         informedness = NA,
                         markedness = NA,
                         fisher_pval_log = NA,
                         fisher_odds = NA))
  }

  num_positives = sum(response)
  num_total = length(response)

  # calculate base statistics
  pos_preds = sum(predictions)

  tp = sum(response[predictions])
  fp = pos_preds - tp

  num_negatives = num_total - num_positives

  tp = tp
  fp = fp
  fn = num_positives - tp
  tn = num_negatives - fp
  npv = tn / (tn + fn)
  if (sd(predictions) == 0){
    fisher = list(p.value = NA, estimate = NA)
  } else {
    fisher = fisher.test(as.factor(response), predictions)
  }

  mcc_S = (tp + fn)/num_total
  mcc_P = (tp + fp)/num_total

  metrics = dplyr::tibble(
    accuracy = (tp + tn) / (num_positives + num_negatives),
    recall = tp / num_positives,
    specificity = tn / num_negatives,
    precision = tp / (tp + fp),
    F1 =  (2 * precision * recall) / (precision + recall),
    F05 = (1.25 * precision * recall) / (0.25 * precision + recall),
    F2 = (5 * precision * recall) / (4 * precision + recall),
    mcc = (tp/num_total - mcc_S * mcc_P)/sqrt(mcc_P * mcc_S * (1-mcc_S) * (1-mcc_P)) ,
    informedness = recall + specificity - 1,
    markedness = precision + npv - 1,
    fisher_pval_log = -log(fisher$p.value),
    fisher_odds = fisher$estimate
  )
  if (sd(predictions) == 0){ # all predictions are the same!
    return(dplyr::tibble(accuracy = metrics$accuracy,
                         recall = metrics$recall,
                         specificity = metrics$specificity,
                         precision = 0,
                         F1 =  0,
                         F05 = 0,
                         F2 = 0,
                         mcc = 0,
                         informedness = 0,
                         markedness = 0,
                         fisher_pval_log = NA,
                         fisher_odds = NA))
  }
  return(metrics)
}

make_new_setting_EV_cargo_prediction_single_validation = function(setting,test_EV_cargo){

  if (length(setting$from) > 1) {
    setting$from = paste0(setting$from,collapse = "-")
  }

  new_setting = list()
  new_setting$name = setting$name
  new_setting$EV_cargo = setting$from
  new_setting$from = test_EV_cargo
  new_setting$response = setting$response
  return(new_setting)
}

filter_genes_EV_cargo_target_matrix = function(EV_cargo_target_matrix, EV_cargo_position = cols){
  if (EV_cargo_position == "cols"){
    target_genes = rownames(EV_cargo_target_matrix)
    sd_genes = apply(EV_cargo_target_matrix,1,sd)
    EV_cargo_target_matrix_ = EV_cargo_target_matrix[sd_genes > quantile(sd_genes,0.5),]
  } else if (EV_cargo_position == "rows") {
    target_genes = colnames(EV_cargo_target_matrix)
    sd_genes = apply(EV_cargo_target_matrix,2,sd)
    EV_cargo_target_matrix_ = EV_cargo_target_matrix[,sd_genes > quantile(sd_genes,0.5)]
  }
  return(EV_cargo_target_matrix_)
}

construct_EV_cargo_signaling_df = function(EV_cargo_all,targets_all,k,weighted_networks,EV_cargo_tf_matrix){
  final_combined_df = bind_rows(expand.grid(EV_cargo_all,targets_all) %>% apply(.,1,EVNet:::wrappper_visualization,k,weighted_networks,EV_cargo_tf_matrix))
}

wrappper_visualization = function(grid,k,weighted_networks,EV_cargo_tf_matrix){
  EV_cargo = grid[1]
  target = grid[2]
  network = get_network_df(EV_cargo,target,k,weighted_networks,EV_cargo_tf_matrix)
}

get_network_df = function(EV_cargo_to_vis,target_to_vis,k,weighted_networks,EV_cargo_tf_matrix){

  ## prepare TFs downstream of EV_cargo

  ## EV_cargo should be in columns

  EV_cargo_tf_matrix_visualization = EV_cargo_tf_matrix[,EV_cargo_to_vis] %>% as.matrix()

  colnames(EV_cargo_tf_matrix_visualization) = "V1"

  EV_cargo_tf_matrix_visualization_df = as_tibble(EV_cargo_tf_matrix_visualization) %>% rename(weight = V1) %>% mutate(TF = rownames(EV_cargo_tf_matrix)) %>% select(TF,weight)
  EV_cargo_tf_matrix_visualization_df_filtered = EV_cargo_tf_matrix_visualization_df %>% filter(weight > 0) %>% mutate(EV_cargo = EV_cargo_to_vis)

  ## prepare TFs upstream of target
  regulatory_network_filtered = weighted_networks$gr %>% filter(to == target_to_vis) %>% rename(TF = from, weight_grn = weight)

  ## combine both
  combined_df = inner_join(EV_cargo_tf_matrix_visualization_df_filtered,regulatory_network_filtered, by = "TF")
  combined_df = combined_df %>% mutate(total_weight = weight*weight_grn)
  final_combined_df = combined_df %>% arrange(-total_weight) %>% .[1:min(k,nrow(combined_df)),]

  return(final_combined_df)
}

make_new_setting_EV_cargo_prediction_single_application = function(setting,test_EV_cargo){
  new_setting = list()
  new_setting$name = setting$name
  new_setting$from = test_EV_cargo
  new_setting$response = setting$response
  return(new_setting)
}

get_split_auroc = function(observed, known) {
  prediction = ROCR::prediction(observed, known)
  performance = ROCR::performance(prediction, measure="spec", x.measure="rec")
  metrics = tibble(tpr = performance@x.values[[1]], spec = performance@y.values[[1]])
  meetingpoint = which(-(1-metrics$spec) + 1 <= metrics$tpr)[[1]] # < or <= ?
  specs = c((1-metrics$spec)[seq_len(meetingpoint)-1],1-metrics$tpr[meetingpoint], 1)
  recs = c(metrics$tpr[seq_len(meetingpoint)], 0)
  auroc_specificity = caTools::trapz(specs, recs)
  auroc = caTools::trapz(1-metrics$spec, metrics$tpr)
  auroc_sensitivity = auroc - auroc_specificity
  tibble(auroc=auroc, auroc_sensitivity=auroc_sensitivity, auroc_specificity=auroc_specificity)
}

calculate_auc_iregulon = function(prior,response){

  genes_prior = names(prior)
  dim(prior) = c(1,length(prior))
  colnames(prior) = genes_prior
  rownames(prior) = "EV_cargo"

  prior_rank = apply(prior,1,EVNet:::rank_desc)
  rankings = tibble(prior=prior_rank[,1], rn = rownames(prior_rank))

  fake_rankings = rankings %>% mutate(rn = sample(rn))
  rankings = data.table::data.table(rankings)
  fake_rankings = data.table::data.table(fake_rankings)

  aucMaxRank = 0.03*nrow(rankings)

  # calculate enrichment over the expression settings

  geneSet = response[response == TRUE] %>% names()
  geneSet = unique(geneSet)
  nGenes = length(geneSet)
  geneSet = geneSet[which(geneSet %in% rankings$rn)]

  missing = nGenes-length(geneSet)

  gSetRanks = subset(rankings, rn %in% geneSet)[,-"rn", with=FALSE] # gene names are no longer needed
  
  aucThreshold = round(aucMaxRank)
  maxAUC = aucThreshold * nrow(gSetRanks)
  
  auc_iregulon = sapply(gSetRanks, EVNet:::.calcAUC, aucThreshold, maxAUC)
  
  gSetRanks_fake = subset(fake_rankings, rn %in% geneSet)[,-"rn", with=FALSE] # gene names are no longer needed
  auc_iregulon_fake = sapply(gSetRanks_fake, EVNet:::.calcAUC, aucThreshold, maxAUC)

  auc_iregulon_corrected = auc_iregulon - auc_iregulon_fake
  return(list(auc_iregulon = auc_iregulon, auc_iregulon_corrected = auc_iregulon_corrected))
}

rank_desc = function(x){rank(desc(x), ties.method = "max")}
# rank_desc = function(x){rank(desc(x), ties.method = "random")}

.calcAUC = function(oneRanking, aucThreshold, maxAUC)
{
  x = unlist(oneRanking)
  x = sort(x[x<aucThreshold])
  y = 1:length(x)
  a = diff(c(x, aucThreshold)) * y
  return(sum(a)/maxAUC)
}

get_shortest_path_signaling = function(EV_cargo_oi, signaling_df, signaling_igraph){
  EV_cargo_signaling = signaling_df %>% filter(EV_cargo == EV_cargo_oi)
  tfs = EV_cargo_signaling$TF %>% unique()
  sp = igraph::shortest_paths(signaling_igraph, from = EV_cargo_oi, to = tfs, mode ="out")
  tf_nodes = unlist(sp$vpath) %>% names() %>% unique() %>% .[. != EV_cargo_oi] # EV_cargo should not belong to tf nodes
}

# ---- Gene symbol conversion (adapted from nichenetr 2.2.0, R/supporting_functions.R) ----

# One-to-one human-mouse orthologs, resolving mouse genes with several human matches
# by keeping the human symbol equal to the upper-case mouse symbol (as in nichenetr)
one_to_one_orthologs = function(version){
  if (!version %in% c(1, 2))
    stop("version should be 1 (geneinfo_human, 2018) or 2 (geneinfo_2022)")
  geneinfo = if (version == 1) geneinfo_human else geneinfo_2022
  geneinfo = tidyr::drop_na(geneinfo)
  n_per_mouse_gene = dplyr::count(dplyr::group_by(geneinfo, symbol_mouse))
  unambiguous = n_per_mouse_gene$symbol_mouse[n_per_mouse_gene$n < 2]
  ambiguous = n_per_mouse_gene$symbol_mouse[n_per_mouse_gene$n >= 2]
  ambiguous_solved = dplyr::filter(geneinfo, symbol_mouse %in% ambiguous, symbol == toupper(symbol_mouse))
  tidyr::drop_na(dplyr::bind_rows(dplyr::filter(geneinfo, symbol_mouse %in% unambiguous), ambiguous_solved))
}

#' @title Convert human gene symbols to their mouse one-to-one orthologs
#'
#' @description \code{convert_human_to_mouse_symbols} Convert human gene symbols to their mouse one-to-one orthologs.
#'
#' @usage
#' convert_human_to_mouse_symbols(symbols, version = 2)
#'
#' @param symbols A character vector of official human gene symbols.
#' @param version Which human-mouse ortholog table to use: 2 (default), the 2022 table (\code{geneinfo_2022}) that matches the NicheNet v2 networks used to build the EV-Net matrices; or 1, the 2018 table (\code{geneinfo_human}). nichenetr uses version 1 by default.
#'
#' @return A character vector of official mouse gene symbols (one-to-one orthologs of the input human gene symbols), named by the input symbols. Symbols without a one-to-one ortholog become \code{NA}.
#'
#' @details Adapted from nichenetr 2.2.0. Differences: the default \code{version} is 2 instead of 1, and the code no longer requires dplyr and tidyr to be attached.
#'
#' @examples
#' human_symbols = c("TNF", "IFNG")
#' mouse_symbols = convert_human_to_mouse_symbols(human_symbols)
#'
#' @export
#'
convert_human_to_mouse_symbols = function(symbols, version = 2){
  if (!is.character(symbols))
    stop("symbols should be a character vector of human gene symbols")
  orthologs = one_to_one_orthologs(version)
  humansymbol2mousesymbol = mapper(orthologs, "symbol_mouse", "symbol")
  humansymbol2mousesymbol[symbols]
}

#' @title Convert mouse gene symbols to their human one-to-one orthologs
#'
#' @description \code{convert_mouse_to_human_symbols} Convert mouse gene symbols to their human one-to-one orthologs.
#'
#' @usage
#' convert_mouse_to_human_symbols(symbols, version = 2)
#'
#' @param symbols A character vector of official mouse gene symbols.
#' @inheritParams convert_human_to_mouse_symbols
#'
#' @return A character vector of official human gene symbols (one-to-one orthologs of the input mouse gene symbols), named by the input symbols. Symbols without a one-to-one ortholog become \code{NA}.
#'
#' @details Adapted from nichenetr 2.2.0. Differences: the default \code{version} is 2 instead of 1, and the code no longer requires dplyr and tidyr to be attached.
#'
#' @examples
#' mouse_symbols = c("Tnf", "Ifng")
#' human_symbols = convert_mouse_to_human_symbols(mouse_symbols)
#'
#' @export
#'
convert_mouse_to_human_symbols = function(symbols, version = 2){
  if (!is.character(symbols))
    stop("symbols should be a character vector of mouse gene symbols")
  orthologs = one_to_one_orthologs(version)
  mousesymbol2humansymbol = mapper(orthologs, "symbol", "symbol_mouse")
  mousesymbol2humansymbol[symbols]
}

#' @title Convert aliases to official gene symbols
#'
#' @description \code{convert_alias_to_symbols} Convert gene aliases (e.g. old or alternative names) to official gene symbols.
#'
#' @usage
#' convert_alias_to_symbols(aliases, organism, verbose = TRUE)
#'
#' @param aliases A character vector of gene symbols or aliases.
#' @param organism "mouse" or "human".
#' @param verbose TRUE or FALSE: report symbols not found in the alias table and the aliases that were converted.
#'
#' @return A character vector of official gene symbols, named by the input. Symbols not found in the alias table are kept unchanged.
#'
#' @details Adapted from nichenetr 2.2.0. Uses the bundled \code{geneinfo_alias_human} and \code{geneinfo_alias_mouse} tables. Difference: the code no longer requires dplyr to be attached.
#'
#' @examples
#' human_symbols = c("TNF", "IFNG", "IL-15")
#' official_symbols = convert_alias_to_symbols(human_symbols, organism = "human")
#'
#' @export
#'
convert_alias_to_symbols = function(aliases, organism, verbose = TRUE){
  if (!is.character(aliases))
    stop("aliases should be a character vector of gene symbols")
  if (!organism %in% c("human", "mouse"))
    stop("organism should be 'human' or 'mouse'")

  geneinfo_alias = if (organism == "human") geneinfo_alias_human else geneinfo_alias_mouse

  orphan_aliases = setdiff(aliases, geneinfo_alias$alias)
  if (length(orphan_aliases) > 0){
    if (verbose == TRUE){
      print("there are provided symbols that are not in the alias annotation table: ")
      print(orphan_aliases)
    }
    orphan_alias_tbl = tibble::tibble(symbol = orphan_aliases, entrez = NA, alias = orphan_aliases)
    geneinfo_alias = dplyr::bind_rows(geneinfo_alias, orphan_alias_tbl)
    if (verbose == TRUE)
      print("they are added to the alias annotation table, so they don't get lost")
  }
  alias2symbol = mapper(geneinfo_alias, "symbol", "alias")
  converted_symbols = alias2symbol[aliases]
  changed_aliases = setdiff(aliases, converted_symbols)
  if (verbose == TRUE){
    if (length(changed_aliases) == 0){
      print("all input symbols were official symbols")
    } else {
      print("following are the official gene symbols of input aliases: ")
      print(data.frame(geneinfo_alias[geneinfo_alias$alias %in% changed_aliases, c("symbol", "alias")]))
    }
  }
  return(converted_symbols)
}
