suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
})

read_matrix <- function(path) {
  df <- fread(path, sep = "\t", data.table = FALSE, check.names = FALSE)
  mat <- as.matrix(df[, -1])
  rownames(mat) <- sub("\\.[0-9]+$", "", df[[1]])
  mat <- mat[!duplicated(rownames(mat)) & rownames(mat) != "", , drop = FALSE]
  mode(mat) <- "double"
  mat
}

load_inputs <- function(bulk_tsv, sc_counts_rds, sc_meta_rds, cell_type_col, batch_col = NULL) {
  bulk <- read_matrix(bulk_tsv)
  sc <- as.matrix(readRDS(sc_counts_rds))
  meta <- readRDS(sc_meta_rds)
  stopifnot(identical(meta$cell_id, colnames(sc)))

  genes <- intersect(rownames(bulk), rownames(sc))
  message(ncol(bulk), " bulk samples, ", ncol(sc), " cells, ", length(genes), " shared genes")
  list(
    bulk = bulk[genes, , drop = FALSE],
    sc = sc[genes, , drop = FALSE],
    cell_types = meta[[cell_type_col]],
    batch_ids = if (!is.null(batch_col)) meta[[batch_col]]
  )
}

write_props <- function(props, out_tsv) {
  write.table(props, out_tsv, sep = "\t", quote = FALSE, col.names = NA)
  message("Saved ", nrow(props), " samples x ", ncol(props), " cell types: ", out_tsv)
}
