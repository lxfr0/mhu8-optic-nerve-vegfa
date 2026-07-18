"""
Quantitative validation table comparing re-derived (tximport/DESeq2)
statistics against GeneLab's own deposited differential-expression values,
for the uG-vs-Ground contrast, both tissues, full 95-gene-tissue candidate
panel -- external review correctly noted the manuscript claimed a
"four decimal places" reproduction without actually showing the
comparison anywhere.

Run:
    python src/genelab_validation_table.py
Outputs (results/tables/):
    genelab_validation_uGvGround.csv
"""
from pathlib import Path

import numpy as np
import pandas as pd

TABLES_DIR = Path("results/tables")

TISSUE_FILES = {
    "optic_nerve": ("deseq_panel_screen_optic_nerve.csv",
                     "data/raw/OSD-759/GLDS-665_rna_seq_differential_expression_GLbulkRNAseq.csv"),
    "retina": ("deseq_panel_screen_retina.csv",
               "data/raw/OSD-758/GLDS-664_rna_seq_differential_expression_GLbulkRNAseq.csv"),
}

GENELAB_LFC_COL = "Log2fc_(Space Flight & uG)v(Ground Control & 1G on Earth)"
GENELAB_P_COL = "P.value_(Space Flight & uG)v(Ground Control & 1G on Earth)"


def main():
    rows = []
    for tissue, (panel_file, de_file) in TISSUE_FILES.items():
        panel = pd.read_csv(TABLES_DIR / panel_file)
        panel = panel[panel["contrast"] == "uG_vs_Ground"].copy()
        de = pd.read_csv(de_file, usecols=["ENSEMBL", GENELAB_LFC_COL, GENELAB_P_COL], low_memory=False)
        merged = panel.merge(de, on="ENSEMBL", how="left")
        merged["tissue"] = tissue
        merged["lfc_diff"] = (merged["log2FoldChange"] - merged[GENELAB_LFC_COL]).abs()
        merged["p_diff"] = (merged["pvalue"] - merged[GENELAB_P_COL]).abs()
        rows.append(merged[["tissue", "SYMBOL", "log2FoldChange", GENELAB_LFC_COL, "lfc_diff",
                             "pvalue", GENELAB_P_COL, "p_diff"]])

    out = pd.concat(rows, ignore_index=True)
    out.columns = ["tissue", "SYMBOL", "redrived_log2FC", "genelab_log2FC", "abs_lfc_diff",
                   "redrived_pvalue", "genelab_pvalue", "abs_p_diff"]
    out.to_csv(TABLES_DIR / "genelab_validation_uGvGround.csv", index=False)

    valid = out.dropna(subset=["genelab_log2FC", "genelab_pvalue"])
    lfc_corr = np.corrcoef(valid["redrived_log2FC"], valid["genelab_log2FC"])[0, 1]
    p_corr = np.corrcoef(valid["redrived_pvalue"], valid["genelab_pvalue"])[0, 1]
    print(f"n genes compared: {len(valid)} of {len(out)}")
    print(f"log2FC correlation: {lfc_corr:.6f}")
    print(f"log2FC max abs diff: {valid['abs_lfc_diff'].max():.6f}")
    print(f"log2FC mean abs diff: {valid['abs_lfc_diff'].mean():.8f}")
    print(f"pvalue correlation: {p_corr:.6f}")
    print(f"pvalue max abs diff: {valid['abs_p_diff'].max():.6f}")
    print(f"pvalue mean abs diff: {valid['abs_p_diff'].mean():.8f}")
    n_4dp = (valid["abs_lfc_diff"] < 0.00005).sum()
    print(f"genes matching to 4 decimal places (log2FC): {n_4dp} of {len(valid)}")


if __name__ == "__main__":
    main()
