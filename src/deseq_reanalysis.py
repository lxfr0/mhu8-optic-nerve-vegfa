"""
Re-derive primary differential-expression inference from raw RSEM counts
using pydeseq2, instead of relying solely on GeneLab's precomputed table.

Why this exists: GeneLab's own `LRT.p.value` column is already BH-adjusted
(see sans_pipeline.py docstring) -- there is no raw p-value available for
the omnibus 5-group test in GeneLab's output, so a legitimate panel-level
FDR correction for "does this gene differ across any group" cannot be
built from their table alone. This script re-fits the model from counts to
get genuine raw p-values for the PAIRWISE contrasts (pydeseq2 0.5.4 does
not implement a 5-group LRT/omnibus test -- checked directly against the
installed package source, no `test="LRT"` option exists -- so this covers
prespecified pairwise contrasts only, not a re-derived omnibus test).

Prespecified contrasts (fixed here, before looking at results):
  - uG vs Ground            (the core flight-effect question)
  - 0.33G vs Ground, 0.67G vs Ground, 1G(AG) vs Ground
  - 0.33G vs uG, 0.67G vs uG, 1G(AG) vs uG  (AG dose vs no AG)

MUST run under this project's isolated venv (.venv), not the global Python
interpreter -- pydeseq2 requires numpy>=2, which conflicts with the pinned
numpy==1.26.4 used by the sibling NASAProject repo and by this project's
other scripts. Installing pydeseq2 globally previously upgraded numpy
system-wide and broke that pin; this was caught and reverted, and pydeseq2
now lives only in .venv. Run as:
    ./.venv/Scripts/python.exe src/deseq_reanalysis.py

Run directly:
    ./.venv/Scripts/python.exe src/deseq_reanalysis.py
Outputs (results/tables/):
    deseq_recount_{retina,optic_nerve}_contrasts.csv   (all 7 contrasts, all genes)
    deseq_recount_{retina,optic_nerve}_panel_ugvground.csv  (49-gene panel,
        genuine BH-FDR across the panel on RAW p-values -- valid, unlike a
        second correction on GeneLab's already-adjusted column)
    deseq_recount_validation.csv   (VEGFA/CBS re-derived vs GeneLab's own
        numbers, sanity check that the re-implementation is in the right
        ballpark)
"""
from pathlib import Path

import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from statsmodels.stats.multitest import multipletests

import sys
sys.path.insert(0, str(Path(__file__).parent))
from sans_markers import SANS_MARKERS  # noqa: E402

TABLES_DIR = Path("results/tables")

TISSUES = {
    "retina": {
        "raw_dir": Path("data/raw/OSD-758"),
        "counts_file": "GLDS-664_rna_seq_RSEM_Unnormalized_Counts_GLbulkRNAseq.csv",
        "sampletable_file": "GLDS-664_rna_seq_SampleTable_GLbulkRNAseq.csv",
        "de_file": "GLDS-664_rna_seq_differential_expression_GLbulkRNAseq.csv",
    },
    "optic_nerve": {
        "raw_dir": Path("data/raw/OSD-759"),
        "counts_file": "GLDS-665_rna_seq_RSEM_Unnormalized_Counts_GLbulkRNAseq.csv",
        "sampletable_file": "GLDS-665_rna_seq_SampleTable_GLbulkRNAseq.csv",
        "de_file": "GLDS-665_rna_seq_differential_expression_GLbulkRNAseq.csv",
    },
}

CONDITION_TO_LABEL = {
    "Ground.Control...1G.on.Earth": "Ground",
    "Space.Flight...uG": "uG",
    "Space.Flight...0.33G.by.centrifugation": "0.33G",
    "Space.Flight...0.66G.by.centrifugation": "0.67G",  # OSDR label vs paper's actual "0.67G" setting -- see sans_pipeline.py
    "Space.Flight...1G.by.centrifugation": "1G_AG",
}

# (contrast_name, level, reference) -- all prespecified before inspecting results.
CONTRASTS = [
    ("uG_vs_Ground", "uG", "Ground"),
    ("0.33G_vs_Ground", "0.33G", "Ground"),
    ("0.67G_vs_Ground", "0.67G", "Ground"),
    ("1G_AG_vs_Ground", "1G_AG", "Ground"),
    ("0.33G_vs_uG", "0.33G", "uG"),
    ("0.67G_vs_uG", "0.67G", "uG"),
    ("1G_AG_vs_uG", "1G_AG", "uG"),
]


def load_counts_and_metadata(tissue: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    cfg = TISSUES[tissue]
    counts = pd.read_csv(cfg["raw_dir"] / cfg["counts_file"], index_col=0)
    counts = counts.round(0).astype(int).T  # pydeseq2 wants samples x genes, integer counts

    st = pd.read_csv(cfg["raw_dir"] / cfg["sampletable_file"], index_col=0)
    meta = pd.DataFrame({"condition": st["condition"].map(CONDITION_TO_LABEL)})
    meta = meta.loc[counts.index]  # align order, drop any pool/QC rows not in the count matrix
    return counts, meta


def ensembl_to_symbol(tissue: str) -> pd.Series:
    """Reuse GeneLab's own ENSEMBL->SYMBOL mapping from the DE table instead
    of a separate annotation download."""
    cfg = TISSUES[tissue]
    de = pd.read_csv(cfg["raw_dir"] / cfg["de_file"], usecols=["ENSEMBL", "SYMBOL"], low_memory=False)
    return de.set_index("ENSEMBL")["SYMBOL"]


def run_tissue(tissue: str) -> pd.DataFrame:
    print(f"\n=== {tissue} ===")
    counts, meta = load_counts_and_metadata(tissue)
    print(f"counts: {counts.shape[0]} samples x {counts.shape[1]} genes")
    print(meta["condition"].value_counts().to_string())

    # Drop genes with essentially no counts before fitting -- standard practice,
    # keeps the model numerically stable; does not affect which genes we later
    # report on since the 49-gene panel is all well-expressed neural tissue genes.
    keep = counts.sum(axis=0) >= 10
    counts = counts.loc[:, keep]
    print(f"kept {counts.shape[1]} genes with >=10 total counts")

    dds = DeseqDataSet(counts=counts, metadata=meta, design="~condition",
                        ref_level=["condition", "Ground"], quiet=True)
    dds.deseq2()

    sym = ensembl_to_symbol(tissue)

    rows = []
    for name, level, ref in CONTRASTS:
        stat = DeseqStats(dds, contrast=["condition", level, ref], quiet=True)
        stat.summary()
        res = stat.results_df.copy()
        res["contrast"] = name
        res["SYMBOL"] = sym.reindex(res.index)
        rows.append(res.reset_index().rename(columns={"index": "ENSEMBL"}))

    all_contrasts = pd.concat(rows, ignore_index=True)
    all_contrasts["tissue"] = tissue
    return all_contrasts


def panel_screen(all_contrasts: pd.DataFrame, tissue: str) -> pd.DataFrame:
    """Genuine panel-level BH-FDR on the RAW pvalue for the core uG-vs-Ground
    contrast, across the 49-gene SANS panel -- valid because these are raw
    p-values computed from scratch here, unlike GeneLab's LRT.p.value."""
    sub = all_contrasts[all_contrasts["contrast"] == "uG_vs_Ground"].copy()
    sub["SYMBOL_upper"] = sub["SYMBOL"].astype(str).str.upper()
    panel = sub[sub["SYMBOL_upper"].isin(SANS_MARKERS)].copy()
    panel["Role"] = panel["SYMBOL_upper"].map(SANS_MARKERS)

    panel = panel.dropna(subset=["pvalue"])
    _, q, _, _ = multipletests(panel["pvalue"], method="fdr_bh")
    panel["panel_q_BH"] = q
    panel["significant_panel_FDR05"] = panel["panel_q_BH"] < 0.05
    cols = ["tissue", "SYMBOL", "Role", "baseMean", "log2FoldChange", "lfcSE",
            "pvalue", "padj", "panel_q_BH", "significant_panel_FDR05"]
    return panel[cols].sort_values("pvalue").reset_index(drop=True)


def validate_against_genelab(all_contrasts: pd.DataFrame, tissue: str) -> pd.DataFrame:
    """Sanity check: compare re-derived uG-vs-Ground log2FC/p for VEGFA and
    CBS against GeneLab's own precomputed numbers. Should be in the same
    ballpark (not identical -- different software defaults) if the
    re-implementation is sound."""
    cfg = TISSUES[tissue]
    de = pd.read_csv(cfg["raw_dir"] / cfg["de_file"], low_memory=False)
    de["SYMBOL_upper"] = de["SYMBOL"].astype(str).str.upper()

    sub = all_contrasts[all_contrasts["contrast"] == "uG_vs_Ground"].copy()
    sub["SYMBOL_upper"] = sub["SYMBOL"].astype(str).str.upper()

    rows = []
    for gene in ["VEGFA", "CBS"]:
        mine = sub[sub["SYMBOL_upper"] == gene]
        theirs = de[de["SYMBOL_upper"] == gene]
        if mine.empty or theirs.empty:
            continue
        m, t = mine.iloc[0], theirs.iloc[0]
        rows.append({
            "tissue": tissue, "gene": gene,
            "mine_log2FC": m["log2FoldChange"], "mine_p": m["pvalue"], "mine_padj": m["padj"],
            "genelab_log2FC": t["Log2fc_(Space Flight & uG)v(Ground Control & 1G on Earth)"],
            "genelab_p": t["P.value_(Space Flight & uG)v(Ground Control & 1G on Earth)"],
        })
    return pd.DataFrame(rows)


def main() -> None:
    TABLES_DIR.mkdir(parents=True, exist_ok=True)

    validation_rows = []
    for tissue in TISSUES:
        all_contrasts = run_tissue(tissue)
        all_contrasts.to_csv(TABLES_DIR / f"deseq_recount_{tissue}_contrasts.csv", index=False)

        panel = panel_screen(all_contrasts, tissue)
        panel.to_csv(TABLES_DIR / f"deseq_recount_{tissue}_panel_ugvground.csv", index=False)
        n_sig = int(panel["significant_panel_FDR05"].sum())
        print(f"\n{tissue}: {n_sig} of {len(panel)} panel genes survive "
              f"uG-vs-Ground panel BH-FDR q<0.05 (re-derived from raw counts)")
        print(panel.head(10)[["SYMBOL", "log2FoldChange", "pvalue", "panel_q_BH",
                               "significant_panel_FDR05"]].to_string(index=False))

        validation_rows.append(validate_against_genelab(all_contrasts, tissue))

    validation = pd.concat(validation_rows, ignore_index=True)
    validation.to_csv(TABLES_DIR / "deseq_recount_validation.csv", index=False)
    print("\n=== Validation: re-derived vs GeneLab's own uG-vs-Ground numbers ===")
    print(validation.to_string(index=False))


if __name__ == "__main__":
    main()
