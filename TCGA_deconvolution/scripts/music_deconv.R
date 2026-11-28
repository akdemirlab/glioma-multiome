#!/usr/bin/env Rscript
# Usage: Rscript music_deconv.R <bulk_tpm> <sc_counts_rds> <sc_meta_rds> <out_tsv> <cell_type_col> <batch_col>
script_dir <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(script_dir, "utils.R"))
suppressPackageStartupMessages({
  library(MuSiC)
  library(SingleCellExperiment)
})

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 6)
x <- load_inputs(args[1], args[2], args[3], cell_type_col = args[5], batch_col = args[6])

sce <- SingleCellExperiment(
  assays = list(counts = x$sc),
  colData = data.frame(cell_type = x$cell_types, donor = x$batch_ids, row.names = colnames(x$sc))
)
res <- music_prop(bulk.mtx = x$bulk, sc.sce = sce, clusters = "cell_type", samples = "donor")
write_props(res$Est.prop.weighted, args[4])
