"""
Frozen vascular/barrier module test (external-review priority #4), rather
than relying on VEGFA alone.

Module (14 genes, frozen as part of the original panel design in
sans_markers.py -- not selected post hoc for this test): VEGFA, KDR, FLT1,
ANGPT1, ANGPT2, TEK, HIF1A, NOS3, EDN1 (vascular/angiogenic) + OCLN, CLDN5,
TJP1, CDH5, PECAM1 (blood-retinal/blood-brain barrier).

Test: is this gene set, as a whole, more differentially expressed (in
magnitude) for the uG-vs-Ground contrast than a random gene set of the same
size drawn from the full testable transcriptome? Self-contained/competitive
hybrid permutation test on mean(|Wald statistic|) -- deliberately does NOT
assume a single a priori direction for every module gene (unlike VEGFA
alone, we don't have a specific predicted sign for every gene in this
broader set), so this tests coherent magnitude of response, not a specific
direction.

Run:
    ./.venv/Scripts/python.exe src/vascular_module_test.py
Outputs (results/tables/):
    vascular_module_test.csv
"""
from pathlib import Path

import numpy as np
import pandas as pd

from module_test_utils import expression_matched_null_test

TABLES_DIR = Path("results/tables")

VASCULAR_ANGIOGENIC = ["VEGFA", "KDR", "FLT1", "ANGPT1", "ANGPT2", "TEK", "HIF1A", "NOS3", "EDN1"]
BARRIER = ["OCLN", "CLDN5", "TJP1", "CDH5", "PECAM1"]
MODULE = VASCULAR_ANGIOGENIC + BARRIER

N_PERM = 10000
SEED = 20260717

TISSUE_FILES = {
    "optic_nerve": ("deseq2_genelab_replicate_optic_nerve_contrasts.csv",
                     "data/raw/OSD-759/GLDS-665_rna_seq_differential_expression_GLbulkRNAseq.csv"),
    "retina": ("deseq2_genelab_replicate_retina_contrasts.csv",
               "data/raw/OSD-758/GLDS-664_rna_seq_differential_expression_GLbulkRNAseq.csv"),
}


def module_test(tissue: str, contrasts_file: str, de_file: str) -> dict:
    df = pd.read_csv(TABLES_DIR / contrasts_file)
    sym = pd.read_csv(de_file, usecols=["ENSEMBL", "SYMBOL"], low_memory=False).set_index("ENSEMBL")["SYMBOL"]
    df["SYMBOL"] = sym.reindex(df["ENSEMBL"]).values
    sub = df[df["contrast"] == "uG_vs_Ground"].dropna(subset=["stat"]).copy()
    sub["SYMBOL_upper"] = sub["SYMBOL"].astype(str).str.upper()

    module_rows = sub[sub["SYMBOL_upper"].isin(MODULE)]
    module_genes_found = sorted(module_rows["SYMBOL_upper"].unique())
    missing = sorted(set(MODULE) - set(module_genes_found))
    n_module = len(module_rows)

    rng = np.random.default_rng(SEED)
    all_stats = sub["stat"].values
    obs_score = np.mean(np.abs(module_rows["stat"].values))

    null_scores = np.empty(N_PERM)
    n_total = len(all_stats)
    for i in range(N_PERM):
        idx = rng.choice(n_total, size=n_module, replace=False)
        null_scores[i] = np.mean(np.abs(all_stats[idx]))
    p_perm = float(np.mean(null_scores >= obs_score))

    matched = expression_matched_null_test(sub, module_rows, N_PERM, SEED)

    return {
        "tissue": tissue,
        "n_module_genes_defined": len(MODULE),
        "n_module_genes_testable": n_module,
        "missing_genes": ", ".join(missing) if missing else "none",
        "observed_mean_abs_stat": obs_score,
        "null_mean_abs_stat": float(null_scores.mean()),
        "n_permutations": N_PERM,
        "permutation_p": p_perm,
        "matched_null_mean_abs_stat": matched["matched_null_mean_abs_stat"],
        "matched_null_permutation_p": matched["matched_null_permutation_p"],
        "module_gene_details": module_rows[["SYMBOL", "log2FoldChange", "stat", "pvalue", "padj"]]
            .sort_values("pvalue").to_dict("records"),
    }


def main():
    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    summary_rows = []
    for tissue, (fname, de_file) in TISSUE_FILES.items():
        result = module_test(tissue, fname, de_file)
        details = result.pop("module_gene_details")
        summary_rows.append(result)
        print(f"\n=== {tissue}: vascular/barrier module (n={result['n_module_genes_testable']} testable of {result['n_module_genes_defined']}) ===")
        print(f"Missing from panel: {result['missing_genes']}")
        print(f"Observed mean|stat|={result['observed_mean_abs_stat']:.3f} vs null mean={result['null_mean_abs_stat']:.3f}")
        print(f"Permutation p (10,000 random same-size gene sets): {result['permutation_p']:.4f}")
        print(f"Expression-matched null mean={result['matched_null_mean_abs_stat']:.3f}, "
              f"matched permutation p: {result['matched_null_permutation_p']:.4f}")
        print("\nPer-gene detail:")
        detail_df = pd.DataFrame(details)
        print(detail_df.to_string(index=False))
        detail_df.to_csv(TABLES_DIR / f"vascular_module_genes_{tissue}.csv", index=False)

    pd.DataFrame(summary_rows).to_csv(TABLES_DIR / "vascular_module_test.csv", index=False)


if __name__ == "__main__":
    main()
