# Shared input/output helpers for the *_deconv.R scripts.
suppressPackageStartupMessages(library(data.table))

# Genes x samples matrix; Ensembl version suffix stripped, duplicated genes dropped.
read_matrix <- function(path) {
  df <- fread(path, sep = "\t", data.table = FALSE, check.names = FALSE)
  mat <- as.matrix(df[, -1])
  rownames(mat) <- sub("\\.[0-9]+$", "", df[[1]])
  mat <- mat[!duplicated(rownames(mat)) & rownames(mat) != "", , drop = FALSE]
  mode(mat) <- "double"
  mat
}

# Bulk and SC matrices on shared genes, plus per-cell labels.
load_inputs <- function(bulk_tsv, sc_counts_tsv, sc_meta_tsv, cell_type_col, batch_col = NULL) {
  bulk <- read_matrix(bulk_tsv)
  sc <- read_matrix(sc_counts_tsv)
  meta <- read.delim(sc_meta_tsv, check.names = FALSE)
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
