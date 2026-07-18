"""
TOST equivalence test for the "artificial gravity restores VEGFA to ground
levels" claim (Phase 1/2 deep dive), replacing the earlier non-significance-
based language ("g=-0.43, 95% CI [-1.38, 0.51], NOT proof of equivalence").

Uses GeneLab's own per-sample normalized-count columns for VEGFA in optic
nerve (same source as gene_deepdive.py, unaffected by the tximport issue),
log2-transformed to match the log2FC scale the equivalence margins below
are defined on.

Margins are prespecified here, from outside the data being tested, and
reported explicitly -- the equivalence conclusion is a direct function of
this choice, not a data-derived fact:
  - CONVENTIONAL margin: log2FC = +/-0.5 (a ~41% change), roughly half of
    the common "meaningful fold change" threshold (|log2FC|>1) used
    throughout RNA-seq DE analysis, following Lakens (2017)'s "half the
    smallest effect size of interest" default when no other prior exists.
  - DATA-DRIVEN margin: 25% of the magnitude of the original, already-
    validated uG-vs-Ground effect (log2FC=-1.1645, from the R/tximport
    replication) -- a stricter bound tied to this project's own known
    effect size rather than a generic convention.

Also runs the SAME test on uG vs Ground (known, confirmed different) as a
negative control: TOST should correctly FAIL to declare equivalence there,
which validates that the margins chosen aren't so loose as to call
anything "equivalent."

Run:
    ./.venv/Scripts/python.exe src/equivalence_test.py
Outputs (results/tables/):
    equivalence_test_vegfa_optic_nerve.csv
"""
from pathlib import Path

import numpy as np
import pandas as pd

import sys
sys.path.insert(0, str(Path(__file__).parent))
from effect_size import tost_equivalence  # noqa: E402

RAW_DIR = Path("data/raw/OSD-759")
DE_FILE = "GLDS-665_rna_seq_differential_expression_GLbulkRNAseq.csv"
SAMPLETABLE_FILE = "GLDS-665_rna_seq_SampleTable_GLbulkRNAseq.csv"
TABLES_DIR = Path("results/tables")

CONDITION_TO_LABEL = {
    "Ground.Control...1G.on.Earth": "Ground",
    "Space.Flight...uG": "uG",
    "Space.Flight...0.33G.by.centrifugation": "0.33G",
    "Space.Flight...0.66G.by.centrifugation": "0.67G",
    "Space.Flight...1G.by.centrifugation": "1G_AG",
}

UG_VS_GROUND_LOG2FC = -1.1645  # validated R/tximport replication value, see README

MARGINS = {
    "conventional_0.5": 0.5,
    "data_driven_25pct_of_uG_effect": 0.25 * abs(UG_VS_GROUND_LOG2FC),
}


def per_sample_log2_values(gene: str) -> dict:
    de = pd.read_csv(RAW_DIR / DE_FILE, low_memory=False)
    row = de[de["SYMBOL"].astype(str).str.upper() == gene.upper()].iloc[0]
    st = pd.read_csv(RAW_DIR / SAMPLETABLE_FILE, index_col=0)
    label = st["condition"].map(CONDITION_TO_LABEL)

    out = {}
    for grp in set(CONDITION_TO_LABEL.values()):
        samples = [s for s in label.index[label == grp] if s in de.columns]
        vals = row[samples].astype(float).values
        out[grp] = np.log2(vals)
    return out


def main() -> None:
    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    by_group = per_sample_log2_values("VEGFA")

    rows = []
    for margin_name, margin in MARGINS.items():
        for label, a_grp, b_grp in [
            ("1G(AG) vs Ground -- the restoration claim", "1G_AG", "Ground"),
            ("uG vs Ground -- negative control, known different", "uG", "Ground"),
        ]:
            r = tost_equivalence(by_group[a_grp], by_group[b_grp], -margin, margin)
            r.update({"comparison": label, "margin_name": margin_name, "margin": margin})
            rows.append(r)

    out = pd.DataFrame(rows)
    cols = ["margin_name", "margin", "comparison", "n1", "n2", "mean_diff", "se",
            "ci90_lo", "ci90_hi", "margin_low", "margin_high", "p1", "p2", "p_tost",
            "equivalent_at_alpha05"]
    out = out[cols]
    out.to_csv(TABLES_DIR / "equivalence_test_vegfa_optic_nerve.csv", index=False)

    pd.set_option("display.width", 160)
    print(out.to_string(index=False))
    print()
    for margin_name in MARGINS:
        sub = out[out["margin_name"] == margin_name]
        restore = sub[sub["comparison"].str.contains("restoration")].iloc[0]
        control = sub[sub["comparison"].str.contains("negative control")].iloc[0]
        print(f"Margin '{margin_name}' (+/-{MARGINS[margin_name]:.3f} log2FC):")
        print(f"  1G(AG) vs Ground: {'EQUIVALENT' if restore['equivalent_at_alpha05'] else 'NOT equivalent'} "
              f"(p_tost={restore['p_tost']:.4f}, mean_diff={restore['mean_diff']:.3f})")
        print(f"  uG vs Ground (control): {'EQUIVALENT' if control['equivalent_at_alpha05'] else 'NOT equivalent'} "
              f"(p_tost={control['p_tost']:.4f}, mean_diff={control['mean_diff']:.3f}) "
              f"-- {'as expected (sanity check passes)' if not control['equivalent_at_alpha05'] else 'UNEXPECTED, margin may be too loose'}")
        print()


if __name__ == "__main__":
    main()
