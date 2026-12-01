#' @keywords internal
"_PACKAGE"

## usethis namespace: start
#' @importFrom magrittr %>%
#' @importFrom dplyr all_of arrange bind_cols bind_rows desc distinct filter group_by inner_join
#' @importFrom dplyr left_join mutate pull rename select summarise ungroup across everything
#' @importFrom tibble as_tibble tibble rownames_to_column
#' @importFrom tidyr gather replace_na
#' @importFrom ggplot2 aes element_blank element_line element_text geom_tile ggplot labs
#' @importFrom ggplot2 scale_fill_gradient scale_x_discrete theme theme_minimal xlab ylab
#' @importFrom stats cor cor.test dist fisher.test hclust mad median quantile sd setNames
#' @importFrom utils head
#' @importFrom data.table data.table
#' @importFrom Seurat FindMarkers
## usethis namespace: end
NULL


# Column names used inside dplyr/ggplot2 calls and lazy-loaded datasets
# (declared so that R CMD check does not report them as undefined variables)
utils::globalVariables(c(
    ".", "aupr", "aupr_corrected", "auroc", "EV_cargo", "from", "geneinfo_2022",
    "geneinfo_alias_human", "geneinfo_alias_mouse", "geneinfo_human",
    "mean_rank_GST_log_pval", "null_metric", "observed_metric", "p_adj", "pearson",
    "precision", "pval", "recall", "rn", "score", "specificity", "symbol",
    "symbol_mouse", "test_EV_cargo", "TF", "to", "total", "total_weight", "V1", "weight",
    "weight_grn", "x", "y"
))
