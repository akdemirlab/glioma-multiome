#!/usr/bin/env python3
"""Subset TCGA-GBM STAR TPM/counts to linearAmp/ecDNA aliquots with ABSOLUTE purity >= 0.6."""
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
TCGA_DIR = ROOT / "data" / "tcga"
OUT_DIR = ROOT / "data" / "tcga_purity06"
PURITY_MIN = 0.6

samples = pd.read_csv(TCGA_DIR / "final_sample_list_linearAmp_ecEGFR.tsv", sep="\t")
samples = samples[samples["Source"] == "TCGA"]

meta = pd.read_csv(TCGA_DIR / "TCGA_GBM_metadata.csv", low_memory=False)
purity = meta[["patient", "paper_ABSOLUTE.purity"]].dropna().drop_duplicates()
assert not purity["patient"].duplicated().any()
purity = purity.set_index("patient")["paper_ABSOLUTE.purity"]

samples = samples.assign(purity=samples["patient_name"].map(purity))
samples = samples[samples["purity"] >= PURITY_MIN]

OUT_DIR.mkdir(parents=True, exist_ok=True)
for name, fname in [("tpm", "TCGA_GBM_star_counts_tpm.tsv"), ("counts", "TCGA_GBM_star_counts_unstranded.tsv")]:
    df = pd.read_csv(TCGA_DIR / fname, sep="\t", index_col=0).drop(columns="gene_name")
    df.index = df.index.str.replace(r"\.\d+$", "", regex=True)
    df = df[~df.index.duplicated(keep="first")][samples["sample_name"]]
    df.index.name = "gene_id"
    df.to_csv(OUT_DIR / f"tcga_purity06_{name}.tsv", sep="\t")

samples.to_csv(OUT_DIR / "tcga_purity06_samples.tsv", sep="\t", index=False)
print(f"{len(samples)} aliquots, {samples['patient_name'].nunique()} patients:",
      samples.groupby("group")["patient_name"].nunique().to_dict())
