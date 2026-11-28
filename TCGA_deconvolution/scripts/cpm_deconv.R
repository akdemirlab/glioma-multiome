#!/usr/bin/env Rscript
# CPM (scBio): bulk counts, SC counts, Seurat PCA as the cell space.
# Usage: Rscript cpm_deconv.R <bulk_counts> <sc_counts> <sc_meta> <out_tsv> <cell_type_col>
script_dir <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(script_dir, "utils.R"))
suppressPackageStartupMessages({
  library(Seurat)
  library(scBio)
})

N_GENES <- 2000
CELLS_PER_TYPE <- 200

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 5)
x <- load_inputs(args[1], args[2], args[3], cell_type_col = args[5])

# Top variable genes (log1p counts) and up to 200 cells per type; radix sort keeps the order locale-independent.
genes <- head(names(sort(apply(log1p(x$sc), 1, var), decreasing = TRUE)), N_GENES)
set.seed(1)
type_factor <- factor(x$cell_types, levels = sort(unique(x$cell_types), method = "radix"))
cells <- unlist(lapply(split(seq_along(type_factor), type_factor), function(i) {
  if (length(i) <= CELLS_PER_TYPE) i else sort(sample(i, CELLS_PER_TYPE))
}), use.names = FALSE)
sc <- x$sc[genes, cells]
bulk <- x$bulk[genes, ]

so <- CreateSeuratObject(counts = sc)
so <- NormalizeData(so, verbose = FALSE)
so <- FindVariableFeatures(so, verbose = FALSE)
so <- ScaleData(so, features = rownames(so), verbose = FALSE)
so <- RunPCA(so, features = VariableFeatures(so), npcs = 10, verbose = FALSE)
cell_space <- Embeddings(so, "pca")[colnames(sc), 1:2]

res <- CPM(
  sc, x$cell_types[cells], bulk, cell_space,
  no_cores = 1, neighborhoodSize = 10, modelSize = 50, minSelection = 2,
  quantifyTypes = TRUE, typeTransformation = TRUE, calculateCI = FALSE
)
props <- as.matrix(res$cellTypePredictions)
rownames(props) <- colnames(bulk)
write_props(props, args[4])
