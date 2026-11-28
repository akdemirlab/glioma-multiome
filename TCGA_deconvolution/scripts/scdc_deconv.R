#!/usr/bin/env Rscript
# SCDC: bulk TPM, SC counts (settings as in omnideconv::deconvolute_scdc).
# Usage: Rscript scdc_deconv.R <bulk_tpm> <sc_counts> <sc_meta> <out_tsv> <cell_type_col> <batch_col>
script_dir <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(script_dir, "utils.R"))
suppressPackageStartupMessages({
  library(Biobase)
  library(SCDC)
})

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 6)
x <- load_inputs(args[1], args[2], args[3], cell_type_col = args[5], batch_col = args[6])

pheno <- data.frame(cell_type = x$cell_types, donor = x$batch_ids, row.names = colnames(x$sc))
sc_eset <- ExpressionSet(assayData = x$sc, phenoData = AnnotatedDataFrame(pheno))
bulk_eset <- ExpressionSet(assayData = x$bulk)

res <- SCDC_prop(
  bulk_eset, sc_eset, ct.varname = "cell_type", sample = "donor", ct.sub = unique(x$cell_types),
  iter.max = 1000, nu = 1e-04, epsilon = 0.01, weight.basis = TRUE
)
write_props(res$prop.est.mvw, args[4])
