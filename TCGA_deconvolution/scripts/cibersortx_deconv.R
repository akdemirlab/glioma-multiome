#!/usr/bin/env Rscript
# CIBERSORT.jar: bulk TPM, signature from 100 random cells per type (SC CPM). Needs Java and Rserve.
# Usage: Rscript cibersortx_deconv.R <bulk_tpm> <sc_counts> <sc_meta> <out_tsv> <cell_type_col>
script_dir <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(script_dir, "utils.R"))
suppressPackageStartupMessages(library(Rserve))

CIBERSORT_ZIP <- file.path(script_dir, "external", "CIBERSORT_package.zip")
CELLS_PER_TYPE <- 100

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 5)
x <- load_inputs(args[1], args[2], args[3], cell_type_col = args[5])

# Sample cells per type; radix sort keeps the order locale-independent.
set.seed(42)
cell_types <- sort(unique(x$cell_types), method = "radix")
cells <- unlist(lapply(cell_types, function(ct) {
  i <- which(x$cell_types == ct)
  sample(i, min(CELLS_PER_TYPE, length(i)))
}))
sc <- x$sc[, cells]
sc <- t(t(sc) / colSums(sc) * 1e6)
labels <- x$cell_types[cells]

# CIBERSORT inputs: reference cells, class membership (1 = type, 2 = other), bulk mixture.
work_dir <- tempfile("cibersort_")
dir.create(work_dir)
jar_files <- grep("^(CIBERSORT\\.jar|lib/.+)$", unzip(CIBERSORT_ZIP, list = TRUE)$Name, value = TRUE)
unzip(CIBERSORT_ZIP, files = jar_files, exdir = work_dir)

write_tsv <- function(mat, file) {
  write.table(data.frame(gene_symbol = rownames(mat), mat, check.names = FALSE),
              file.path(work_dir, file), sep = "\t", quote = FALSE, row.names = FALSE)
}
write_tsv(sc, "reference.txt")
write_tsv(x$bulk, "mixture.txt")
classes <- vapply(cell_types, function(ct) paste(c(ct, ifelse(labels == ct, 1, 2)), collapse = "\t"), "")
writeLines(classes, file.path(work_dir, "classes.txt"))

# Run the jar against a temporary Rserve; stop Rserve afterwards or it keeps the log pipe open.
pid_file <- file.path(work_dir, "rserve.pid")
Rserve(args = c("--no-save", "--RS-pidfile", pid_file))
Sys.sleep(3)
old_wd <- setwd(work_dir)
system("java -Xmx4g -Xms2g -jar CIBERSORT.jar -P reference.txt -c classes.txt -M mixture.txt -n 0 > out.txt 2>&1")
setwd(old_wd)
tools::pskill(as.integer(readLines(pid_file)))

# Result table: header "Column\t<types>..." then one numeric row per bulk sample.
out <- readLines(file.path(work_dir, "out.txt"))
header <- grep("^Column\t", out)
stopifnot(length(header) == 1)
rows <- grep("^[0-9]", out[-seq_len(header)], value = TRUE)
res <- read.table(text = c(sub("\t+$", "", out[header]), rows), header = TRUE, sep = "\t", check.names = FALSE)
stopifnot(nrow(res) == ncol(x$bulk))
props <- as.matrix(res[, cell_types])
rownames(props) <- colnames(x$bulk)

write_props(props, args[4])
unlink(work_dir, recursive = TRUE)
