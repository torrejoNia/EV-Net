# Small toy EV cargo-target matrix: 3000 genes x 8 EV cargo; "c1" explains the gene set,
# "c3" has no predicted targets (all zeros).
toy_data <- function() {
  set.seed(42)
  m <- matrix(rexp(3000 * 8)^3, 3000, 8, dimnames = list(paste0("g", 1:3000), paste0("c", 1:8)))
  m[, "c3"] <- 0
  geneset <- paste0("g", 1:60)
  m[geneset, "c1"] <- m[geneset, "c1"] + 5
  list(matrix = m, geneset = geneset, background = paste0("g", 1:2500), cargo = colnames(m))
}
