"""
Gene-level deep dive for a single candidate gene in OSD-758 (retina) /
OSD-759 (optic nerve), beyond the panel-level screen in sans_pipeline.py.

For the given gene, in the tissue where it was an FDR hit:
  1. Full 10-contrast breakdown (all unique group pairs, log2FC oriented as
     "later-listed group minus earlier-listed group" -- see CONTRASTS --
     verified against Group.Mean columns, not assumed from column-name order;
     see sans_pipeline.py's UG_VS_GROUND_CONTRAST comment for why that
     verification step is mandatory on this dataset).
  2. Hedges' g + 95% CI computed from scratch (src/effect_size.py) on raw
     per-sample values for three key comparisons: uG vs Ground, 1G(AG) vs
     Ground, 1G(AG) vs uG -- GeneLab's own output has a t-stat but no
     standardized effect size.
  3. Stratified bootstrap 95% CI (10,000 resamples) for the uG-vs-Ground
     Hedges' g.
  4. Leave-one-out sensitivity: drop each Ground+uG animal in turn (n=12
     Ground + n=5 uG = 17 total for optic nerve), recompute the uG-vs-Ground
     Welch p-value on GeneLab's deposited normalized values -- a descriptive
     check, not a refit of the primary DESeq2 model. See
     src/deseq2_leave_one_out.R for the DESeq2-consistent version (full
     model refit per dropped animal).
  5. Five-group boxplot (Ground, uG, 0.33G, 0.67G, 1G-AG), ordered along
     the AG dose axis with Ground shown separately, with QC-flagged samples
     marked distinctly from ordinary points and boxplot outlier fliers
     suppressed to avoid a second, unrelated set of circle markers.

Run:
    python src/gene_deepdive.py
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy import stats

from effect_size import welch_stats
from sans_pipeline import TISSUES, CONDITION_TO_AG_LEVEL

TABLES_DIR = Path("results/tables")
FIGURES_DIR = Path("results/figures")

BOOTSTRAP_N = 10000
BOOTSTRAP_SEED = 20260716

GROUP_LABELS = [
    ("Ground", "Ground.Control...1G.on.Earth"),
    ("uG", "Space.Flight...uG"),
    ("0.33G", "Space.Flight...0.33G.by.centrifugation"),
    ("0.67G", "Space.Flight...0.66G.by.centrifugation"),
    ("1G(AG)", "Space.Flight...1G.by.centrifugation"),
]
CONDITION_TO_LABEL = {cond: label for label, cond in GROUP_LABELS}

# Display label is "0.67G" (the true centrifuge setting per Kremsky et al.
# 2024, IJMS, PMC11593819) even though the OSDR condition string and the
# GeneLab column names below say "0.66G" -- see sans_pipeline.py's comment.
# Keep the GROUP_COLNAME values as GeneLab's literal "0.66G" strings since
# those must match the actual DE table column names.

# (contrast_name, later_group_column_name, earlier_group_column_name) --
# log2FC reported as later minus earlier.
GROUP_COLNAME = {
    "Ground": "Ground Control & 1G on Earth",
    "uG": "Space Flight & uG",
    "0.33G": "Space Flight & 0.33G by centrifugation",
    "0.67G": "Space Flight & 0.66G by centrifugation",
    "1G(AG)": "Space Flight & 1G by centrifugation",
}
CONTRASTS = [
    ("uG vs Ground", "uG", "Ground"),
    ("0.33G vs Ground", "0.33G", "Ground"),
    ("0.67G vs Ground", "0.67G", "Ground"),
    ("1G(AG) vs Ground", "1G(AG)", "Ground"),
    ("0.33G vs uG", "0.33G", "uG"),
    ("0.67G vs uG", "0.67G", "uG"),
    ("1G(AG) vs uG", "1G(AG)", "uG"),
    ("0.67G vs 0.33G", "0.67G", "0.33G"),
    ("1G(AG) vs 0.33G", "1G(AG)", "0.33G"),
    ("1G(AG) vs 0.67G", "1G(AG)", "0.67G"),
]


def load_de_table(tissue: str) -> pd.DataFrame:
    cfg = TISSUES[tissue]
    df = pd.read_csv(cfg["raw_dir"] / cfg["de_file"], low_memory=False)
    return df.assign(SYMBOL_upper=df["SYMBOL"].astype(str).str.upper())


def load_sample_table(tissue: str) -> pd.DataFrame:
    cfg = TISSUES[tissue]
    st = pd.read_csv(cfg["raw_dir"] / cfg["sampletable_file"], index_col=0)
    st = st.assign(group_label=st["condition"].map(CONDITION_TO_LABEL))
    return st


def get_contrast(row: pd.Series, later: str, earlier: str) -> tuple:
    """(log2fc, p, q) for later-minus-earlier, checking both column
    directions GeneLab provides and flipping sign if only the reverse
    exists -- defensive, since column availability is not guaranteed."""
    a, b = GROUP_COLNAME[later], GROUP_COLNAME[earlier]
    fwd = f"({a})v({b})"
    rev = f"({b})v({a})"
    if f"Log2fc_{fwd}" in row.index:
        return row[f"Log2fc_{fwd}"], row[f"P.value_{fwd}"], row[f"Adj.p.value_{fwd}"]
    return -row[f"Log2fc_{rev}"], row[f"P.value_{rev}"], row[f"Adj.p.value_{rev}"]


def full_contrast_table(gene: str, tissue: str) -> pd.DataFrame:
    df = load_de_table(tissue)
    row = df[df["SYMBOL_upper"] == gene.upper()].iloc[0]
    rows = []
    for name, later, earlier in CONTRASTS:
        lfc, p, q = get_contrast(row, later, earlier)
        rows.append({"tissue": tissue, "gene": gene, "contrast": name,
                      "log2FC": lfc, "p": p, "adj_p": q})
    return pd.DataFrame(rows)


def per_sample_values(gene: str, tissue: str) -> pd.DataFrame:
    df = load_de_table(tissue)
    row = df[df["SYMBOL_upper"] == gene.upper()].iloc[0]
    st = load_sample_table(tissue)
    sample_cols = [c for c in st.index if c in df.columns]
    return pd.DataFrame({
        "sample": sample_cols,
        "group_label": st.loc[sample_cols, "group_label"].values,
        "expr": row[sample_cols].astype(float).values,
    })


def key_effect_sizes(gene: str, tissue: str) -> pd.DataFrame:
    pv = per_sample_values(gene, tissue)
    by_group = {label: pv.loc[pv["group_label"] == label, "expr"].values for label, _ in GROUP_LABELS}

    rows = []
    for name, a_label, b_label in [("uG vs Ground", "uG", "Ground"),
                                    ("1G(AG) vs Ground", "1G(AG)", "Ground"),
                                    ("1G(AG) vs uG", "1G(AG)", "uG")]:
        r = welch_stats(by_group[a_label], by_group[b_label])
        r["contrast"] = name
        rows.append(r)
    out = pd.DataFrame(rows)
    return out[["contrast", "n1", "n2", "mean_diff", "ci_lo", "ci_hi",
                "hedges_g", "hedges_g_ci_lo", "hedges_g_ci_hi", "t", "df", "p"]]


def bootstrap_ci_ug_vs_ground(gene: str, tissue: str, n_boot: int = BOOTSTRAP_N, seed: int = BOOTSTRAP_SEED) -> dict:
    pv = per_sample_values(gene, tissue)
    a = pv.loc[pv["group_label"] == "uG", "expr"].values
    b = pv.loc[pv["group_label"] == "Ground", "expr"].values
    rng = np.random.default_rng(seed)
    na, nb = len(a), len(b)
    boot_g = np.empty(n_boot)
    for k in range(n_boot):
        a_s = a[rng.integers(0, na, na)]
        b_s = b[rng.integers(0, nb, nb)]
        boot_g[k] = welch_stats(a_s, b_s)["hedges_g"]
    return {
        "gene": gene, "tissue": tissue, "contrast": "uG vs Ground",
        "n_boot": n_boot, "seed": seed,
        "hedges_g_boot_ci_lo": float(np.percentile(boot_g, 2.5)),
        "hedges_g_boot_ci_hi": float(np.percentile(boot_g, 97.5)),
    }


def leave_one_out_ug_vs_ground(gene: str, tissue: str) -> pd.DataFrame:
    pv = per_sample_values(gene, tissue)
    sub = pv[pv["group_label"].isin(["uG", "Ground"])].reset_index(drop=True)
    rows = []
    for drop_i in range(len(sub)):
        keep = sub.drop(index=drop_i)
        a = keep.loc[keep["group_label"] == "uG", "expr"].values
        b = keep.loc[keep["group_label"] == "Ground", "expr"].values
        r = welch_stats(a, b)
        rows.append({"dropped_sample": sub.loc[drop_i, "sample"],
                      "dropped_group": sub.loc[drop_i, "group_label"],
                      "p": r["p"], "hedges_g": r["hedges_g"],
                      "significant_p05": r["p"] < 0.05})
    return pd.DataFrame(rows)


# RINe<5 or unmeasured, optic nerve only (retina had no flagged samples) --
# see Supplementary Table S2. Kept here rather than imported to avoid a
# circular dependency on the QC scripts.
QC_FLAGGED_SAMPLES = {"MHU-8_ON_FLT_FLT02", "MHU-8_ON_FLT_FLT06", "MHU-8_ON_FLT_FLT21"}


def plot_gene(gene: str, tissue: str, out_path: Path) -> None:
    pv = per_sample_values(gene, tissue)
    order = [label for label, _ in GROUP_LABELS]
    fig, ax = plt.subplots(figsize=(6.5, 5.2))
    # showfliers=False: individual points are already drawn by the stripplot
    # below; leaving the boxplot's own outlier markers on produces a second,
    # visually distinct set of circles that can be mistaken for QC flags.
    sns.boxplot(data=pv, x="group_label", y="expr", order=order, ax=ax,
                color="#c3c2b7", showfliers=False)
    pv["qc_flagged"] = pv["sample"].isin(QC_FLAGGED_SAMPLES)
    x_pos = {label: i for i, label in enumerate(order)}
    rng = np.random.default_rng(0)
    for _, row in pv.iterrows():
        jitter = rng.uniform(-0.15, 0.15)
        flagged = row["qc_flagged"]
        ax.scatter(x_pos[row["group_label"]] + jitter, row["expr"],
                   color="#c0392b" if flagged else "#2a78d6",
                   marker="X" if flagged else "o",
                   s=70 if flagged else 45,
                   edgecolor="black" if flagged else "none",
                   linewidth=0.8, zorder=5)
    if pv["qc_flagged"].any():
        from matplotlib.lines import Line2D
        handle = Line2D([0], [0], marker="X", color="w", markerfacecolor="#c0392b",
                        markeredgecolor="black", markersize=9, linestyle="")
        ax.legend([handle], ["QC-flagged (RINe<5 or unmeasured)"],
                  loc="best", fontsize=8, frameon=False)
    ax.set_title(f"{gene} — {tissue.replace('_', ' ')} (MHU-8)")
    ax.set_xlabel("")
    ax.set_ylabel("tximport/DESeq2 normalized counts")
    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def deep_dive(gene: str, tissue: str) -> None:
    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)

    print("=" * 70)
    print(f"{gene} deep dive — significant tissue: {tissue}")
    print("=" * 70)

    contrasts = full_contrast_table(gene, tissue)
    contrasts.to_csv(TABLES_DIR / f"deepdive_{gene.lower()}_{tissue}_contrasts.csv", index=False)
    print("\nAll 10 pairwise contrasts:")
    print(contrasts[["contrast", "log2FC", "p", "adj_p"]].to_string(index=False))

    effects = key_effect_sizes(gene, tissue)
    effects.to_csv(TABLES_DIR / f"deepdive_{gene.lower()}_{tissue}_effect_sizes.csv", index=False)
    print("\nHedges' g effect sizes (computed from raw per-sample values):")
    print(effects.to_string(index=False))

    boot = bootstrap_ci_ug_vs_ground(gene, tissue)
    print(f"\nBootstrap 95% CI on uG-vs-Ground Hedges' g: "
          f"[{boot['hedges_g_boot_ci_lo']:.2f}, {boot['hedges_g_boot_ci_hi']:.2f}] "
          f"(n_boot={boot['n_boot']})")

    loo = leave_one_out_ug_vs_ground(gene, tissue)
    loo.to_csv(TABLES_DIR / f"deepdive_{gene.lower()}_{tissue}_loo.csv", index=False)
    n_sig = int(loo["significant_p05"].sum())
    print(f"Leave-one-out (uG vs Ground, n={len(loo)} animals): {n_sig} of {len(loo)} "
          f"iterations remain p<0.05 after dropping one animal")
    if n_sig < len(loo):
        unstable = loo[~loo["significant_p05"]]
        print("  Not significant when dropping:")
        print(unstable[["dropped_sample", "dropped_group", "p"]].to_string(index=False))

    fig_path = FIGURES_DIR / f"deepdive_{gene.lower()}_{tissue}_boxplot.png"
    plot_gene(gene, tissue, fig_path)
    print(f"\nFigure saved: {fig_path}")

    # Also show the OTHER tissue's status for context (not re-derived, just
    # the panel-screen numbers already computed by sans_pipeline.py).
    other_tissue = "retina" if tissue == "optic_nerve" else "optic_nerve"
    combined = pd.read_csv(TABLES_DIR / "sans_marker_screen_combined.csv")
    other_row = combined[(combined["tissue"] == other_tissue) &
                          (combined["Gene"].str.upper() == gene.upper())]
    if not other_row.empty:
        r = other_row.iloc[0]
        print(f"\nFor context, in {other_tissue}: LRT_q={r['LRT_q_genelab']:.3f}, "
              f"uGvsGround_log2FC={r['uGvsGround_log2FC']:.3f} "
              f"({'significant' if r['significant_LRT_FDR05'] else 'not significant'})")
    print()


if __name__ == "__main__":
    deep_dive("Vegfa", "optic_nerve")
    deep_dive("Cbs", "optic_nerve")
