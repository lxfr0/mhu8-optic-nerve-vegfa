"""
Panel-level FDR screen using the R/tximport/DESeq2 replication
(src/deseq2_genelab_replicate.R), which was validated to reproduce
GeneLab's own precomputed numbers almost exactly (log2FC and p-value
matches to ~4 decimal places for VEGFA and CBS in both tissues -- see
README "Technical correction: closing the tximport gap").

Unlike GeneLab's own LRT.p.value (already BH-adjusted, see
sans_pipeline.py), the R replication's `results()` output gives genuine
raw p-values per contrast, so a legitimate panel-level BH-FDR correction
across the 49-gene SANS panel can finally be computed for every
prespecified contrast, not just uG-vs-Ground.

Run (after src/deseq2_genelab_replicate.R has been run):
    ./.venv/Scripts/python.exe src/deseq_panel_screen.py
Outputs (results/tables/):
    deseq_panel_screen_{retina,optic_nerve}.csv   (49-gene panel, all 7
        contrasts, raw p-value, panel-level BH-FDR q-value per contrast)
    deseq_panel_screen_combined.csv
"""
from pathlib import Path

import pandas as pd
from statsmodels.stats.multitest import multipletests

import sys
sys.path.insert(0, str(Path(__file__).parent))
from sans_markers import SANS_MARKERS  # noqa: E402

TABLES_DIR = Path("results/tables")

TISSUES = {
    "retina": "data/raw/OSD-758/GLDS-664_rna_seq_differential_expression_GLbulkRNAseq.csv",
    "optic_nerve": "data/raw/OSD-759/GLDS-665_rna_seq_differential_expression_GLbulkRNAseq.csv",
}


def ensembl_to_symbol(de_file: str) -> pd.Series:
    de = pd.read_csv(de_file, usecols=["ENSEMBL", "SYMBOL"], low_memory=False)
    return de.set_index("ENSEMBL")["SYMBOL"]


def screen_tissue(tissue: str) -> pd.DataFrame:
    sym = ensembl_to_symbol(TISSUES[tissue])
    r_res = pd.read_csv(TABLES_DIR / f"deseq2_genelab_replicate_{tissue}_contrasts.csv")
    r_res["SYMBOL"] = sym.reindex(r_res["ENSEMBL"]).values
    r_res["SYMBOL_upper"] = r_res["SYMBOL"].astype(str).str.upper()

    panel = r_res[r_res["SYMBOL_upper"].isin(SANS_MARKERS)].copy()
    panel["Role"] = panel["SYMBOL_upper"].map(SANS_MARKERS)
    panel["tissue"] = tissue

    rows = []
    for contrast, grp in panel.groupby("contrast"):
        grp = grp.dropna(subset=["pvalue"]).copy()
        _, q, _, _ = multipletests(grp["pvalue"], method="fdr_bh")
        grp["panel_q_BH"] = q
        grp["significant_panel_FDR05"] = grp["panel_q_BH"] < 0.05
        rows.append(grp)
    return pd.concat(rows, ignore_index=True)


def main() -> None:
    all_tissues = []
    for tissue in TISSUES:
        res = screen_tissue(tissue)
        res.to_csv(TABLES_DIR / f"deseq_panel_screen_{tissue}.csv", index=False)
        all_tissues.append(res)

        ug_ground = res[res["contrast"] == "uG_vs_Ground"].sort_values("pvalue")
        n_sig = int(ug_ground["significant_panel_FDR05"].sum())
        print(f"\n{tissue}: uG vs Ground, {n_sig} of {len(ug_ground)} panel genes "
              f"survive panel BH-FDR q<0.05 (genuine raw-p correction, tximport-matched)")
        print(ug_ground.head(10)[["SYMBOL", "log2FoldChange", "pvalue", "panel_q_BH",
                                   "significant_panel_FDR05"]].to_string(index=False))

    combined = pd.concat(all_tissues, ignore_index=True)
    combined.to_csv(TABLES_DIR / "deseq_panel_screen_combined.csv", index=False)

    print("\n=== uG vs Ground hits (panel BH-FDR q<0.05), both tissues ===")
    ug = combined[(combined["contrast"] == "uG_vs_Ground") & combined["significant_panel_FDR05"]]
    ug = ug.sort_values(["tissue", "pvalue"])
    print(ug[["tissue", "SYMBOL", "Role", "log2FoldChange", "pvalue", "padj", "panel_q_BH"]].to_string(index=False))

    both = set(ug.loc[ug["tissue"] == "retina", "SYMBOL"]) & set(ug.loc[ug["tissue"] == "optic_nerve", "SYMBOL"])
    print(f"\nGenes significant (uG vs Ground) in BOTH tissues: {sorted(both) if both else 'none'}")


if __name__ == "__main__":
    main()
