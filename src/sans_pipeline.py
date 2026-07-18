"""
SUPERSEDED for manuscript purposes: this script's output
(sans_marker_screen_*.csv) is an early-phase screen using GeneLab's
precomputed LRT statistic and is NOT what the manuscript cites. The
authoritative candidate-panel screen is deseq_panel_screen.py (which reads
the validated from-scratch tximport/DESeq2 replication in
deseq2_genelab_replicate.R), used throughout Table 1, Figure 2, and
Supplementary Table S1B. This file is kept for its still-useful
dose-response Spearman correlation (not replicated elsewhere) and as a
record of the LRT.p.value double-adjustment bug fix documented below, not
as a source of manuscript-reported statistics.

OSD-758 (retina) / OSD-759 (optic nerve) SANS marker screen.

JAXA MHU-8 mission, mouse retina and optic nerve bulk RNA-seq, with an
artificial-gravity (AG) dose-response design: Ground Control (1G on Earth,
n=12) plus four Space Flight arms (uG, 0.33G, 0.67G [OSDR's own condition
strings say "0.66G", but the published primary paper -- Kremsky et al.
2024, IJMS, PMC11593819 -- uses "0.67G"; that's the true centrifuge setting,
kept as "0.66G" internally only because that's the literal OSDR label, see
README], 1G-by-centrifugation, n=5-6). Uses GeneLab's own precomputed
DESeq2 per-gene statistics (LRT across all 5 groups; pairwise contrasts)
rather than re-deriving them from raw counts.

IMPORTANT: GeneLab's own RNA-seq pipeline (GL-DPPD-7101, step 9f) assigns
`res_lrt@listData$padj` -- the BH-adjusted p-value -- to the column named
"LRT.p.value". Despite the name, it is NOT a raw p-value already
BH-corrected across the whole transcriptome, not per-panel. Do NOT run
BH-FDR on top of it again (an earlier version of this script did exactly
that, which is doubly conservative and invalid to report as a "panel-level
FDR" result -- verified against GeneLab's actual pipeline source before
this fix). Screening below reports GeneLab's own transcriptome-wide
LRT q<0.05 directly, with no second correction layer.

Two per-candidate-gene results per tissue (src/sans_markers.py, 49 genes):

  1. PRIMARY (omnibus): GeneLab's own transcriptome-wide-adjusted LRT test
     across all 5 groups (already an FDR q-value, see above -- used as-is).
  2. DOSE-RESPONSE (novel, computed here from raw per-sample values):
     Spearman correlation between expression and AG level (0, 0.33, 0.67,
     1.0) across the Space Flight animals only (Ground Control excluded --
     it isn't on the AG dose axis, see README). This IS a raw p-value
     computed from scratch, so panel-level BH-FDR across the 49-gene panel
     is legitimate here (unlike for LRT_q_genelab above).

Also reports the Space Flight (uG) vs Ground Control pairwise contrast
(log2FC, p, GeneLab's own pairwise-adjusted q) for descriptive comparison.

NOVELTY NOTE: the primary MHU-8 paper already established that AG
attenuates the optic-nerve/retina transcriptomic response to spaceflight in
a dose-dependent manner, at the pathway level (FoxO, PI3K-Akt, p53, PPAR)
and via 206/285 gene-level DEGs plus a glaucoma/ON-crush overlap analysis.
Neither VEGFA nor CBS/MTRR/MTHFR appear in their reported results, but this
screen's job is to find a specific, mechanism-focused mouse-gene story
layered on top of that paper -- not to re-claim "AG attenuates the
transcriptome," which is already published.

Run directly:
    python src/sans_pipeline.py
Outputs (results/tables/):
    sans_marker_screen_retina.csv
    sans_marker_screen_optic_nerve.csv
    sans_marker_screen_combined.csv   (both tissues, long format)
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

from sans_markers import SANS_MARKERS

TABLES_DIR = Path("results/tables")

TISSUES = {
    "retina": {
        "raw_dir": Path("data/raw/OSD-758"),
        "de_file": "GLDS-664_rna_seq_differential_expression_GLbulkRNAseq.csv",
        "sampletable_file": "GLDS-664_rna_seq_SampleTable_GLbulkRNAseq.csv",
    },
    "optic_nerve": {
        "raw_dir": Path("data/raw/OSD-759"),
        "de_file": "GLDS-665_rna_seq_differential_expression_GLbulkRNAseq.csv",
        "sampletable_file": "GLDS-665_rna_seq_SampleTable_GLbulkRNAseq.csv",
    },
}

# Sample-table condition strings -> AG level (None = Ground Control, not on
# the AG dose axis -- see README "Known limitation" / dose-response rationale).
CONDITION_TO_AG_LEVEL = {
    "Ground.Control...1G.on.Earth": None,
    "Space.Flight...uG": 0.0,
    "Space.Flight...0.33G.by.centrifugation": 0.33,
    "Space.Flight...0.66G.by.centrifugation": 0.66,
    "Space.Flight...1G.by.centrifugation": 1.0,
}

# NOTE: verified empirically against Group.Mean columns before use -- in
# this contrast naming, "(A)v(B)" means log2(A) - log2(B), i.e. positive =
# higher in A. Using the (Flight)v(Ground) direction here so the sign is
# the intuitive one: positive = UP in flight, negative = DOWN in flight.
UG_VS_GROUND_CONTRAST = "(Space Flight & uG)v(Ground Control & 1G on Earth)"


def load_sample_conditions(tissue: str) -> pd.Series:
    cfg = TISSUES[tissue]
    st = pd.read_csv(cfg["raw_dir"] / cfg["sampletable_file"], index_col=0)
    return st["condition"].map(CONDITION_TO_AG_LEVEL)


def load_de_table(tissue: str) -> pd.DataFrame:
    cfg = TISSUES[tissue]
    df = pd.read_csv(cfg["raw_dir"] / cfg["de_file"], low_memory=False)
    df = df.assign(SYMBOL_upper=df["SYMBOL"].astype(str).str.upper())
    return df


def _bh_fdr_with_nan(pvals: pd.Series) -> pd.Series:
    """BH-FDR correction that tolerates NaN p-values (e.g. genes GeneLab's
    own independent filtering excluded for low counts) by correcting only
    over the non-NaN subset and leaving NaN in place elsewhere --
    statsmodels.multipletests propagates NaN across the *entire* output
    array if any input p-value is NaN, which would otherwise silently
    blank out every gene's q-value instead of just the affected ones."""
    q = pd.Series(np.nan, index=pvals.index)
    mask = pvals.notna()
    if mask.any():
        _, q_valid, _, _ = multipletests(pvals[mask], method="fdr_bh")
        q[mask] = q_valid
    return q


def screen_tissue(tissue: str) -> pd.DataFrame:
    df = load_de_table(tissue)
    ag_level = load_sample_conditions(tissue)
    flight_samples = ag_level[ag_level.notna()]
    sample_cols = [c for c in flight_samples.index if c in df.columns]
    ag_values = flight_samples.loc[sample_cols].astype(float).values

    sub = df[df["SYMBOL_upper"].isin(SANS_MARKERS)].copy()
    sub["Role"] = sub["SYMBOL_upper"].map(SANS_MARKERS)

    rows = []
    for _, r in sub.iterrows():
        expr = r[sample_cols].astype(float).values
        rho, p_trend = stats.spearmanr(ag_values, expr)
        rows.append({
            "tissue": tissue,
            "Gene": r["SYMBOL"],
            "Role": r["Role"],
            "LRT_q_genelab": r["LRT.p.value"],
            "uGvsGround_log2FC": r[f"Log2fc_{UG_VS_GROUND_CONTRAST}"],
            "uGvsGround_p": r[f"P.value_{UG_VS_GROUND_CONTRAST}"],
            "dose_response_spearman_rho": rho,
            "dose_response_spearman_p": p_trend,
        })
    out = pd.DataFrame(rows)

    # LRT_q_genelab is GeneLab's own transcriptome-wide BH-adjusted q-value
    # already (see module docstring) -- use directly, do NOT re-run BH on it.
    out["significant_LRT_FDR05"] = out["LRT_q_genelab"] < 0.05

    # dose_response_spearman_p IS a raw p-value computed here from scratch,
    # so panel-level BH-FDR across the 49-gene panel is valid.
    out["dose_response_q_BH"] = _bh_fdr_with_nan(out["dose_response_spearman_p"])
    out["significant_dose_response_FDR05"] = out["dose_response_q_BH"] < 0.05

    return out.sort_values("LRT_q_genelab").reset_index(drop=True)


def main() -> None:
    TABLES_DIR.mkdir(parents=True, exist_ok=True)

    results = {}
    for tissue in TISSUES:
        print(f"Screening {tissue}...")
        res = screen_tissue(tissue)
        results[tissue] = res
        out_name = f"sans_marker_screen_{tissue}.csv"
        res.to_csv(TABLES_DIR / out_name, index=False)

        n_present = len(res)
        n_lrt_sig = int(res["significant_LRT_FDR05"].sum())
        n_dr_sig = int(res["significant_dose_response_FDR05"].sum())
        print(f"  {n_present} of {len(SANS_MARKERS)} panel genes present")
        print(f"  {n_lrt_sig} pass GeneLab's own transcriptome-wide LRT q<0.05 (no second correction applied)")
        print(f"  {n_dr_sig} survive dose-response Spearman panel-level BH-FDR q<0.05")

    combined = pd.concat(results.values(), ignore_index=True)
    combined.to_csv(TABLES_DIR / "sans_marker_screen_combined.csv", index=False)

    print("\nGenes significant in at least one test, in at least one tissue:")
    hits = combined[combined["significant_LRT_FDR05"] | combined["significant_dose_response_FDR05"]]
    hits = hits.sort_values(["tissue", "LRT_q_genelab"])
    print(hits[["tissue", "Gene", "Role", "LRT_q_genelab", "dose_response_spearman_rho",
                "dose_response_q_BH", "uGvsGround_log2FC"]].to_string(index=False))

    both_tissues = set(hits.loc[hits["tissue"] == "retina", "Gene"]) & \
        set(hits.loc[hits["tissue"] == "optic_nerve", "Gene"])
    if both_tissues:
        print(f"\nHits in BOTH tissues: {sorted(both_tissues)}")
    else:
        print("\nNo single gene is a hit in both tissues.")


if __name__ == "__main__":
    main()
