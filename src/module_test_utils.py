"""
Shared expression-matched permutation-null helper for the module tests
(vascular/barrier, one-carbon) -- external review correctly noted the
original null (genes drawn uniformly at random from the full testable
transcriptome) is not matched for expression level, and since more highly
expressed genes tend to yield more stable Wald statistics, an unmatched
null could bias the comparison in either direction depending on whether
the module happens to be higher- or lower-expressed than a typical gene.

Matched-null design: bin all testable genes into 20 quantile bins by
log10(baseMean+1). For each permutation, replace each module gene with one
gene drawn uniformly from THAT SAME module gene's expression bin (not a
single same-size draw from the whole transcriptome) -- so the null set has
the same per-gene expression-level composition as the module, gene for
gene, in every permutation draw.

Reported alongside the original uniform-random null, not in place of it,
since the manuscript already cites the uniform-null p-values and both are
informative (uniform null: is the module unusual among ALL genes;
matched null: is the module unusual among genes of SIMILAR expression).
"""
import numpy as np
import pandas as pd

N_BINS = 20


def expression_matched_null_test(sub: pd.DataFrame, module_rows: pd.DataFrame,
                                  n_perm: int, seed: int) -> dict:
    """sub: full testable-transcriptome contrast table (needs 'baseMean',
    'stat' columns). module_rows: the module's rows (subset of sub)."""
    sub = sub.copy()
    sub["log_base_mean"] = np.log10(sub["baseMean"].clip(lower=0) + 1)
    bin_edges = np.quantile(sub["log_base_mean"], np.linspace(0, 1, N_BINS + 1))
    bin_edges[0] -= 1e-9
    bin_edges[-1] += 1e-9
    sub["expr_bin"] = pd.cut(sub["log_base_mean"], bins=bin_edges, labels=False)

    module_ens = set(module_rows["ENSEMBL"])
    module_bins = sub.loc[sub["ENSEMBL"].isin(module_ens), "expr_bin"].values
    module_stats = sub.loc[sub["ENSEMBL"].isin(module_ens), "stat"].values
    obs_score = np.mean(np.abs(module_stats))

    # Pool of candidate genes per bin, excluding the module genes themselves
    non_module = sub[~sub["ENSEMBL"].isin(module_ens)]
    bin_pools = {b: non_module.loc[non_module["expr_bin"] == b, "stat"].values
                 for b in range(N_BINS)}

    rng = np.random.default_rng(seed)
    null_scores = np.empty(n_perm)
    for i in range(n_perm):
        draw = np.array([rng.choice(bin_pools[b]) for b in module_bins])
        null_scores[i] = np.mean(np.abs(draw))
    p_perm = float(np.mean(null_scores >= obs_score))

    return {
        "matched_null_mean_abs_stat": float(null_scores.mean()),
        "matched_null_permutation_p": p_perm,
    }
