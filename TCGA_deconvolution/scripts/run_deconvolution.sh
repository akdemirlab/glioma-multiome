#!/usr/bin/env bash
# TCGA-GBM (purity >= 0.6) deconvolution with the catalyst snRNA-seq reference.
set -euo pipefail
cd "$(dirname "$0")/.."

RSCRIPT=${RSCRIPT:-Rscript}
PYTHON=${PYTHON:-python3}

BULK_TPM=data/tcga_purity06/tcga_purity06_tpm.tsv
BULK_COUNTS=data/tcga_purity06/tcga_purity06_counts.tsv
SC_COUNTS=data/reference/catalyst_nop66_nocap_noT_sc_counts.tsv
SC_META=data/reference/catalyst_nop66_nocap_noT_sc_metadata.tsv
CELL_TYPE_COL=cell_type2
BATCH_COL=sample
OUT=results

# deconv <method> <bulk> [batch_col]
deconv() {
    local method=$1 bulk=$2
    shift 2
    "$RSCRIPT" "scripts/${method}_deconv.R" "$bulk" "$SC_COUNTS" "$SC_META" "$OUT/${method}_proportions.tsv" \
        "$CELL_TYPE_COL" "$@" 2>&1 | tee "$OUT/logs/${method}.log"
}

mkdir -p "$OUT/logs"
"$PYTHON" scripts/prepare_tcga_bulk.py

deconv music "$BULK_TPM" "$BATCH_COL"
deconv scdc "$BULK_TPM" "$BATCH_COL"
deconv cibersortx "$BULK_TPM"
deconv cpm "$BULK_COUNTS"
