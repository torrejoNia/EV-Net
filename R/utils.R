# This file is part of EVNet.
#
# Functions adapted from nichenetr v2.2.0 (R/utils.R),
# https://github.com/saeyslab/nichenetr (commit f9906f3, 5 September 2024).
# Copyright (C) 2018-2024 the nichenetr authors (Robin Browaeys, Chananchida Sang-aram et al.).
# Modifications copyright (C) 2024-2026 Estefania Torrejon and the EVNet authors.
# Changes: identifiers renamed from "ligand" to "EV_cargo"; functions not used by EVNet
# removed. See NICHENET_DIFFERENCES.md and inst/COPYRIGHTS.
#
# Distributed under the GNU General Public License version 3 (see LICENSE).

#' @keywords internal
#'
scaling_zscore = function(x){
  if (typeof(x) == "double"){

    if(length(x) == 1){ ## in case the vector has length 1 -- return 0
      return(0)
    }
    if(sd(x, na.rm = TRUE) > 0){
      return((x - mean(x, na.rm = TRUE))/sd(x, na.rm = TRUE))
    } else{
      return((x - mean(x, na.rm = TRUE)))
    }
  } else {return(x)}
}
#' @keywords internal
#'
scaling_modified_zscore = function (x) {
  if (typeof(x) == "double") {
    if (mad(x, na.rm = TRUE) != 0) {
      return(0.6745 * (x - median(x))/mad(x))
    }
    else {
      return(0.6745 * (x - median(x)))
    }
  }
  else {
    return(x)
  }
}

mapper = function(df, value_col, name_col) setNames(df[[value_col]], df[[name_col]])
