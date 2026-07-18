"""
Consolidates Phase 2 QC outputs into a single sensitivity-comparison table
for the optic-nerve uG-vs-Ground panel screen: all-samples (n=35) vs
QC-filtered (n=32, dropping the 3 samples with RINe<5 or missing --
FLT02, FLT06, FLT21, identified from ISA metadata, not just cited from the
primary paper's text).

Retina has zero low-RIN samples (checked directly against its ISA
metadata), so its all-samples result already equals its QC-filtered
result -- not duplicated here.

Run (after deseq2_qc.R, deseq2_qc_filtered.R, and deseq_panel_screen.py):
    ./.venv/Scripts/python.exe src/qc_sensitivity_summary.py
Outputs (results/tables/):
    qc_sensitivity_optic_nerve_uGvGround.csv
"""
from pathlib import Path

import pandas as pd
from statsmodels.stats.multitest import multipletests

import sys
sys.path.insert(0, str(Path(__file__).parent))
from sans_markers import SANS_MARKERS  # noqa: E402

TABLES_DIR = Path("results/tables")
DE_FILE = "data/raw/OSD-759/GLDS-665_rna_seq_differential_expression_GLbulkRNAseq.csv"


def main() -> None:
    sym = pd.read_csv(DE_FILE, usecols=["ENSEMBL", "SYMBOL"], low_memory=False).set_index("ENSEMBL")["SYMBOL"]

    qc = pd.read_csv(TABLES_DIR / "deseq2_genelab_replicate_optic_nerve_QCFILTERED_contrasts.csv")
    qc["SYMBOL"] = sym.reindex(qc["ENSEMBL"]).values
    qc["SYMBOL_upper"] = qc["SYMBOL"].astype(str).str.upper()
    ug_qc = qc[(qc["contrast"] == "uG_vs_Ground") & (qc["SYMBOL_upper"].isin(SANS_MARKERS))].dropna(subset=["pvalue"]).copy()
    _, q, _, _ = multipletests(ug_qc["pvalue"], method="fdr_bh")
    ug_qc["panel_q_BH"] = q
    ug_qc["significant_panel_FDR05"] = ug_qc["panel_q_BH"] < 0.05

    all_samples = pd.read_csv(TABLES_DIR / "deseq_panel_screen_optic_nerve.csv")
    all_ug = all_samples[all_samples["contrast"] == "uG_vs_Ground"].copy()

    merged = ug_qc[["SYMBOL", "log2FoldChange", "pvalue", "panel_q_BH", "significant_panel_FDR05"]].merge(
        all_ug[["SYMBOL", "log2FoldChange", "pvalue", "panel_q_BH", "significant_panel_FDR05"]],
        on="SYMBOL", how="outer", suffixes=("_QCfiltered_n32", "_allsamples_n35"),
    )
    merged = merged.sort_values("pvalue_QCfiltered_n32")
    merged.to_csv(TABLES_DIR / "qc_sensitivity_optic_nerve_uGvGround.csv", index=False)

    print("Optic nerve, uG vs Ground: all-samples (n=35) vs QC-filtered (n=32, dropped FLT02/FLT06/FLT21 for RINe<5)")
    print(merged.head(10).to_string(index=False))

    flipped = merged[merged["significant_panel_FDR05_allsamples_n35"] != merged["significant_panel_FDR05_QCfiltered_n32"]]
    print(f"\n{len(flipped)} gene(s) change significance status between all-samples and QC-filtered:")
    print(flipped[["SYMBOL", "significant_panel_FDR05_allsamples_n35", "significant_panel_FDR05_QCfiltered_n32"]].to_string(index=False))


if __name__ == "__main__":
    main()
