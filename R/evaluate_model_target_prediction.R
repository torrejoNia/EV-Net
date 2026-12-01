# This file is part of EVNet.
#
# Functions adapted from nichenetr v2.2.0 (R/evaluate_model_target_prediction.R),
# https://github.com/saeyslab/nichenetr (commit f9906f3, 5 September 2024).
# Copyright (C) 2018-2024 the nichenetr authors (Robin Browaeys, Chananchida Sang-aram et al.).
# Modifications copyright (C) 2024-2026 Estefania Torrejon and the EVNet authors.
# Changes: identifiers renamed from "ligand" to "EV_cargo"; functions not used by EVNet
# removed. See NICHENET_DIFFERENCES.md and inst/COPYRIGHTS.
#
# Distributed under the GNU General Public License version 3 (see LICENSE).

#' @keywords internal
#'
evaluate_target_prediction = function(setting,EV_cargo_target_matrix, EV_cargo_position = "cols"){
  ## still make evaluation multiple EV_cargo possible
  # input check
  if (!is.list(setting))
    stop("setting must be a list")
  if(!is.character(setting$from) | !is.character(setting$name))
    stop("setting$from and setting$name should be character vectors")
  if(!is.logical(setting$response) | is.null(names(setting$response)))
    stop("setting$response should be named logical vector containing class labels of the response that needs to be predicted ")
  if(!is.matrix(EV_cargo_target_matrix))
    stop("EV_cargo_target_matrix should be a matrix")
  if(!is.double(EV_cargo_target_matrix) & !is.logical(EV_cargo_target_matrix))
    stop("EV_cargo_target matrix should be of type double if it contains numeric probabilities as predictions; or of type logical when it contains categorical target predictions (TRUE or FALSE)")
  if (EV_cargo_position != "cols" & EV_cargo_position != "rows")
    stop("EV_cargo_position must be 'cols' or 'rows'")

  requireNamespace("dplyr")

  if (length(setting$from) == 1){
    EV_cargo_oi = setting$from
  } else {
    EV_cargo_oi = paste0(setting$from,collapse = "-")
  }
  if (EV_cargo_position == "cols"){
    if((EV_cargo_oi %in% colnames(EV_cargo_target_matrix)) == FALSE)
      stop("EV_cargo should be in EV_cargo_target_matrix")
    prediction_vector = EV_cargo_target_matrix[,EV_cargo_oi]
    names(prediction_vector) = rownames(EV_cargo_target_matrix)
  } else if (EV_cargo_position == "rows") {
    if((EV_cargo_oi %in% rownames(EV_cargo_target_matrix)) == FALSE)
      stop("EV_cargo should be in EV_cargo_target_matrix")
    prediction_vector = EV_cargo_target_matrix[EV_cargo_oi,]
    names(prediction_vector) = colnames(EV_cargo_target_matrix)
  }
  response_vector = setting$response

  if(sd(prediction_vector) == 0)
    warning("all target gene probability score predictions have same value")
  if(sd(response_vector) == 0)
    stop("all genes have same response")
  performance = evaluate_target_prediction_strict(response_vector,prediction_vector,is.double(prediction_vector))
  output = bind_cols(tibble(setting = setting$name, EV_cargo = EV_cargo_oi), performance)

  return(output)
}


#' @keywords internal
#'
convert_gene_list_settings_evaluation = function(gene_list, name, EV_cargo_oi, background) {
  # input check
  if(!is.character(gene_list))
    stop("gene_list should be character vector")
  if(!is.character(name) | length(name) > 1)
    stop("name should be character vector of length 1")
  if(!is.character(EV_cargo_oi))
    stop("EV_cargo_oi should be character vector")
  if(!is.character(background))
    stop("background should be character vector")

  requireNamespace("dplyr")

  background = background[(background %in% gene_list) == FALSE]

  background_logical = rep(FALSE,times = length(background))
  names(background_logical) = background
  gene_list_logical = rep(TRUE,times = length(gene_list))
  names(gene_list_logical) = gene_list
  response = c(background_logical,gene_list_logical)

  return(list(name = name, from = EV_cargo_oi, response = response))
}


