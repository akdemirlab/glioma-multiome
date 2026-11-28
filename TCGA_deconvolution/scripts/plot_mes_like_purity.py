#!/usr/bin/env python3
"""MES-like proportion, linearAmp vs ecDNA: raw, divided by purity, and purity-regressed (ANCOVA)."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
import statsmodels.formula.api as smf
from scipy.stats import mannwhitneyu
from statannotations.Annotator import Annotator

matplotlib.rcParams.update({"font.family": "Arial", "pdf.fonttype": 42, "ps.fonttype": 42})

ROOT = Path(__file__).resolve().parent.parent
SAMPLES_TSV = ROOT / "data" / "tcga_purity06" / "tcga_purity06_samples.tsv"
RESULTS_DIR = ROOT / "results"
OUT_DIR = RESULTS_DIR / "plots"

METHODS = ["CPM", "CIBERSORTx", "MuSiC", "SCDC"]
GROUPS = ["linearAmp", "ecDNA"]
COLORS = {"linearAmp": "#E598AD", "ecDNA": "#A484F3"}
MEASURES = {  # column: (y label, file suffix)
    "mes_raw": ("MES-like proportion", "raw"),
    "mes_div_purity": ("MES-like proportion / purity", "div_purity"),
    "mes_regressed": ("MES-like proportion (purity-regressed)", "regressed"),
}


def load_patient_mes(method, samples):
    """Patient-level MES-like proportion (aliquots averaged)."""
    props = pd.read_csv(RESULTS_DIR / f"{method.lower()}_proportions.tsv", sep="\t", index_col=0)
    df = samples.join(props["MES-like"], on="sample_name")
    assert df["MES-like"].notna().all()
    df = df.groupby(["patient_name", "group"], as_index=False)[["purity", "MES-like"]].mean()
    return df.rename(columns={"MES-like": "mes_raw"})


def regress_purity(df):
    """ANCOVA asin(sqrt(MES)) ~ purity + group; values shifted to mean purity and back-transformed."""
    y = np.arcsin(np.sqrt(df["mes_raw"].clip(0, 1)))
    d = df.assign(y=y, ecdna=(df["group"] == "ecDNA").astype(int))
    fit = smf.ols("y ~ purity + ecdna", data=d).fit()
    interaction = smf.ols("y ~ purity * ecdna", data=d).fit()
    y_adj = y - fit.params["purity"] * (d["purity"] - d["purity"].mean())
    stats = {
        "n": len(d),
        "purity_slope": fit.params["purity"],
        "purity_p": fit.pvalues["purity"],
        "group_coef": fit.params["ecdna"],
        "group_p": fit.pvalues["ecdna"],
        "interaction_p": interaction.pvalues["purity:ecdna"],
    }
    return np.sin(y_adj.clip(0, np.pi / 2)) ** 2, stats


def mann_whitney_p(df, col):
    return mannwhitneyu(*(df.loc[df["group"] == g, col] for g in GROUPS)).pvalue


def draw_box_strip(ax, df, y_col):
    lw = 1.5
    sns.boxplot(data=df, x="group", y=y_col, order=GROUPS, showfliers=False, fill=False, color="black",
                linewidth=lw, ax=ax)
    sns.stripplot(data=df, x="group", y=y_col, hue="group", order=GROUPS, hue_order=GROUPS, palette=COLORS,
                  legend=False, alpha=0.8, size=6, ax=ax)
    annotator = Annotator(ax, pairs=[tuple(GROUPS)], data=df, x="group", y=y_col, order=GROUPS)
    annotator.configure(test="Mann-Whitney", text_format="star", line_width=lw, loc="inside", fontsize=16, verbose=0)
    annotator.apply_and_annotate()
    sns.despine(ax=ax)
    for spine in ax.spines.values():
        spine.set_linewidth(lw)
    ax.tick_params(axis="x", labelsize=14)
    ax.tick_params(axis="y", labelsize=12)
    ax.set_xlabel("")


samples = pd.read_csv(SAMPLES_TSV, sep="\t")
frames, ancova = [], {}
for method in METHODS:
    df = load_patient_mes(method, samples)
    df["mes_div_purity"] = df["mes_raw"] / df["purity"]
    df["mes_regressed"], ancova[method] = regress_purity(df)
    frames.append(df.assign(method=method))
mes = pd.concat(frames, ignore_index=True)
ancova = pd.DataFrame(ancova).T.rename_axis("method")
mann_whitney = pd.DataFrame(
    {col: [mann_whitney_p(mes[mes["method"] == m], col) for m in METHODS] for col in MEASURES}, index=METHODS
).rename_axis("method")

OUT_DIR.mkdir(parents=True, exist_ok=True)
mes.to_csv(OUT_DIR / "tcga_mes_like_purity_adjust_values.csv", index=False)
ancova.to_csv(OUT_DIR / "tcga_mes_like_purity_ancova_stats.csv")
mann_whitney.to_csv(OUT_DIR / "tcga_mes_like_mannwhitney_p.csv")

for y_col, (ylabel, suffix) in MEASURES.items():
    fig, axes = plt.subplots(2, 2, figsize=(8.4, 10))
    for i, (ax, method) in enumerate(zip(axes.flat, METHODS)):
        draw_box_strip(ax, mes[mes["method"] == method], y_col)
        ax.set_title(method, fontsize=18, fontweight="bold", pad=16)
        ax.set_ylabel(ylabel if i % 2 == 0 else "", fontsize=14)
        if y_col == "mes_regressed":
            ax.set_xlabel(f"ANCOVA p = {ancova.loc[method, 'group_p']:.3g}", fontsize=12)
    fig.suptitle(f"TCGA (purity >= 0.6): {ylabel}", fontsize=18, fontweight="bold")
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(OUT_DIR / f"tcga_mes_like_{suffix}_all_methods.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)

print("Mann-Whitney p:\n", mann_whitney.map("{:.3g}".format).to_string())
print("ANCOVA:\n", ancova[["group_coef", "group_p", "purity_p", "interaction_p"]].map("{:.3g}".format).to_string())
