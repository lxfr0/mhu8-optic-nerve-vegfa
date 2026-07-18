"""
Generates the 5 manuscript figures referenced in manuscript/gsr/
build_manuscript.py's Figure Legends, from already-computed, validated
project results (Phases 1-4). Does not recompute any statistic -- reads
the same results/tables/*.csv files the manuscript text cites.

Run:
    python src/export_figures_gsr.py
Outputs (results/figures/):
    gsr_fig1_workflow.png            (sample-flow diagram)
    gsr_fig2_panel_screen.png        (forest plot, top genes by tissue)
    gsr_fig3_vegfa_boxplot.png       (copy of deepdive_vegfa_optic_nerve_boxplot.png)
    gsr_fig4_qc_sensitivity.png      (forest plot, all-samples vs QC-filtered)
    gsr_fig5_paired_interaction.png  (Vegfa only; primary+secondary model p-values)
    gsr_figS1_cbs_paired_interaction.png  (Cbs, supplementary)
    gsr_figS2_pca.png                (sample-level PCA, both tissues, QC-flagged marked)
    gsr_figS3_ag_contrasts.png       (all 5 AG contrasts, Vegfa, with equivalence bands)
"""
import shutil
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

TABLES_DIR = Path("results/tables")
FIGURES_DIR = Path("results/figures")

ACCENT = "#2a78d6"
NEUTRAL = "#c3c2b7"
BG = "#fcfcfb"


def fig1_workflow():
    """Sample-flow diagram: mission animals -> analyzed RNA-seq subset ->
    condition arms -> analysis stages (renamed from a pure workflow diagram
    per external review, since the caption claims animal/sample counts that
    a workflow-only diagram did not actually show)."""
    fig, ax = plt.subplots(figsize=(9.5, 6.5), facecolor=BG)
    ax.set_facecolor(BG)
    ax.set_xlim(0, 10)
    ax.set_ylim(-0.3, 10)
    ax.axis("off")

    def box(x, y, w, h, label, edge=ACCENT, face="white", fontsize=8.5, style="normal"):
        b = FancyBboxPatch((x - w / 2, y - h / 2), w, h,
                            boxstyle="round,pad=0.04,rounding_size=0.07",
                            linewidth=1.2, edgecolor=edge, facecolor=face, zorder=3)
        ax.add_patch(b)
        ax.text(x, y, label, ha="center", va="center", fontsize=fontsize, zorder=4, style=style)

    def arrow(x0, y0, x1, y1, color=ACCENT, style="solid"):
        arr = FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=12,
                               color=color, linewidth=1.3, zorder=2,
                               linestyle=(0, (3, 3)) if style == "dashed" else "solid")
        ax.add_patch(arr)

    # Row 1: mission animals
    box(5.0, 9.2, 3.4, 0.8, "MHU-8 mission: 36 mice\n(male C57BL/6J, 30-day flight)", fontsize=9)

    # Row 2: flight vs ground split
    box(2.6, 7.7, 2.6, 0.8, "Flight: 24 mice\n(uG, 0.33G, 0.67G, 1G by centrifugation)")
    box(7.4, 7.7, 2.6, 0.8, "Habitat ground\ncontrol: 12 mice")
    arrow(4.0, 8.8, 3.0, 8.1)
    arrow(6.0, 8.8, 7.0, 8.1)

    # Row 3: RNA-seq subset actually analyzed
    box(5.0, 6.0, 4.4, 0.9,
        "Paired retina + optic-nerve RNA-seq subset\nanalyzed here: 35 mice (1 uG flight profile missing)")
    arrow(2.6, 7.3, 4.3, 6.45)
    arrow(7.4, 7.3, 5.7, 6.45)

    # Row 4: five condition arms with n
    arms = [("Ground\nn=12", "#c3c2b7"), ("uG\nn=5", ACCENT), ("0.33G\nn=6", "#8fb3e0"),
            ("0.67G\nn=6", "#8fb3e0"), ("1G(AG)\nn=6", "#8fb3e0")]
    xs = np.linspace(1.4, 8.6, len(arms))
    for x, (label, color) in zip(xs, arms):
        box(x, 4.5, 1.5, 0.75, label, edge=color, face="white", fontsize=8.5)
        arrow(5.0, 5.55, x, 4.9, color="#898781")

    # Row 5: analysis stages
    box(5.0, 3.1, 6.6, 0.7,
        "Primary: panel screen + joint tissue-interaction model (Ground vs uG)", fontsize=8.5)
    box(5.0, 2.1, 6.6, 0.7,
        "Secondary: QC sensitivity, cell-composition check, DESeq2 leave-one-out", fontsize=8.5)
    box(5.0, 1.1, 6.6, 0.7,
        "AG sensitivity: equivalence test, 1G-vs-uG contrast (all 5 arms)", fontsize=8.5)
    for y0, y1 in [(4.15, 3.45), (2.75, 2.45), (1.75, 1.45)]:
        arrow(5.0, y0, 5.0, y1, color="#898781")

    box(5.0, 0.1, 3.2, 0.5, "Future validation: protein and\nmatched ocular phenotype",
        edge="#898781", face="#f2f1ec", fontsize=8, style="italic")
    arrow(5.0, 0.75, 5.0, 0.35, color="#898781", style="dashed")

    ax.set_title("Study design and sample flow", fontsize=12, loc="left", pad=8)
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "gsr_fig1_workflow.png", dpi=300, facecolor=BG, bbox_inches="tight")
    plt.close(fig)


def fig2_panel_screen(top_n=15):
    """Forest plot (log2FC + 95% CI) of the top genes per tissue by raw
    p-value, colored by panel-FDR significance. Replaces the earlier
    -log10(p) ranked-bar version per external review: p-value bars
    emphasize significance, not the size of the estimated effect, and the
    full 48/47-gene ranking is dense enough to belong in the supplement
    rather than the main text."""
    fig, axes = plt.subplots(1, 2, figsize=(10, 6.5), facecolor=BG)
    for ax, tissue, title in zip(axes, ["optic_nerve", "retina"], ["Optic nerve", "Retina"]):
        df = pd.read_csv(TABLES_DIR / f"deseq_panel_screen_{tissue}.csv")
        sub = df[df["contrast"] == "uG_vs_Ground"].dropna(subset=["pvalue", "lfcSE"]).copy()
        sub = sub.sort_values("pvalue").head(top_n)
        sub["ci_lo"] = sub["log2FoldChange"] - 1.96 * sub["lfcSE"]
        sub["ci_hi"] = sub["log2FoldChange"] + 1.96 * sub["lfcSE"]
        sub = sub.sort_values("log2FoldChange")

        ax.set_facecolor(BG)
        y = np.arange(len(sub))
        colors = [ACCENT if sig else NEUTRAL for sig in sub["significant_panel_FDR05"]]
        ax.hlines(y, sub["ci_lo"], sub["ci_hi"], color=colors, linewidth=1.6, zorder=3)
        ax.scatter(sub["log2FoldChange"], y, color=colors, s=32, zorder=4)
        ax.axvline(0, color="#898781", linewidth=0.8, linestyle=(0, (3, 3)), zorder=2)
        ax.set_yticks(y)
        ax.set_yticklabels(sub["SYMBOL"], fontsize=9, style="italic")
        ax.set_xlabel("log2FC (microgravity vs Ground), 95% CI", fontsize=9)
        n_sig = int((df[df["contrast"] == "uG_vs_Ground"]["significant_panel_FDR05"]).sum())
        n_total = int(df[df["contrast"] == "uG_vs_Ground"]["pvalue"].notna().sum())
        ax.set_title(f"{title}: top {len(sub)} of {n_total} testable genes by p\n"
                     f"({n_sig} panel-FDR-significant of {n_total}; full ranking in Supplementary Table S1)",
                     fontsize=9, loc="left")
        ax.grid(axis="x", color="#e1e0d9", linewidth=0.7, zorder=0)
        ax.set_axisbelow(True)
        for spine in ["top", "right", "left"]:
            ax.spines[spine].set_visible(False)

    fig.suptitle("Candidate panel screen, both tissues", fontsize=11, y=1.02)
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "gsr_fig2_panel_screen.png", dpi=300, facecolor=BG, bbox_inches="tight")
    plt.close(fig)


def fig4_qc_sensitivity():
    """Forest plot (log2FC + 95% CI) comparing the all-samples and
    QC-filtered (RINe<5/unmeasured samples dropped) DESeq2 fits, replacing
    the earlier -log10(p) bar version. The bar version showed the QC-filtered
    Vegfa p-value dropping (looks like a stronger result) even though its
    log2FC is slightly smaller in magnitude than the all-samples estimate
    (precision improved, effect size did not increase) -- a forest plot
    with both effect estimates and CIs avoids that misreading."""
    genes = ["Vegfa", "Ocln", "Nqo1"]
    all_df = pd.read_csv(TABLES_DIR / "deseq2_genelab_replicate_optic_nerve_contrasts.csv")
    qc_df = pd.read_csv(TABLES_DIR / "deseq2_genelab_replicate_optic_nerve_QCFILTERED_contrasts.csv")
    sym = pd.read_csv(
        "data/raw/OSD-759/GLDS-665_rna_seq_differential_expression_GLbulkRNAseq.csv",
        usecols=["ENSEMBL", "SYMBOL"], low_memory=False)
    sens = pd.read_csv(TABLES_DIR / "qc_sensitivity_optic_nerve_uGvGround.csv").set_index("SYMBOL")

    def get_row(df, gene):
        d = df[df["contrast"] == "uG_vs_Ground"].merge(sym, on="ENSEMBL", how="left")
        return d[d["SYMBOL"] == gene].iloc[0]

    fig, ax = plt.subplots(figsize=(7, 4.5), facecolor=BG)
    ax.set_facecolor(BG)
    y_base = np.arange(len(genes))
    for offset, df, color, label in [(0.15, all_df, NEUTRAL, "All samples (n=35)"),
                                      (-0.15, qc_df, ACCENT, "QC-filtered (n=32)")]:
        for i, gene in enumerate(genes):
            row = get_row(df, gene)
            lfc, se = row["log2FoldChange"], row["lfcSE"]
            ci_lo, ci_hi = lfc - 1.96 * se, lfc + 1.96 * se
            y = y_base[i] + offset
            ax.hlines(y, ci_lo, ci_hi, color=color, linewidth=1.8, zorder=3)
            ax.scatter(lfc, y, color=color, s=45, zorder=4, label=label if i == 0 else None)
            panel_q = sens.loc[gene, "panel_q_BH_allsamples_n35" if offset == 0.15
                                else "panel_q_BH_QCfiltered_n32"]
            ax.text(ci_hi + 0.08, y, f"q={panel_q:.3g}", va="center", fontsize=7.5, color=color)

    ax.axvline(0, color="#898781", linewidth=0.8, linestyle=(0, (3, 3)), zorder=2)
    ax.set_yticks(y_base)
    ax.set_yticklabels(genes, fontsize=10, style="italic")
    ax.set_xlabel("log2FC (microgravity vs Ground), 95% CI", fontsize=9)
    ax.set_title("Quality-control sensitivity (optic nerve): effect estimate,\n"
                 "not just significance, before vs. after excluding RINe<5/unmeasured samples",
                 fontsize=9.5, loc="left")
    ax.legend(frameon=False, fontsize=9, loc="lower right")
    ax.grid(axis="x", color="#e1e0d9", linewidth=0.7, zorder=0)
    ax.set_axisbelow(True)
    for spine in ["top", "right", "left"]:
        ax.spines[spine].set_visible(False)
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "gsr_fig4_qc_sensitivity.png", dpi=300, facecolor=BG, bbox_inches="tight")
    plt.close(fig)


def _plot_paired_tissue(gene, title, out_name):
    """The RFID-verified pairing in this dataset is WITHIN MOUSE ACROSS
    TISSUE (each mouse contributes one retina + one optic-nerve sample);
    condition (Ground/uG) is a BETWEEN-mouse grouping -- no mouse has both
    a Ground and a uG measurement. The earlier version of this figure
    pivoted on condition and tried to connect each mouse's Ground/uG
    values, which do not both exist for any mouse; matplotlib silently
    drops those all-NaN line segments, so no individual-mouse lines were
    ever actually drawn (external review correctly caught the resulting
    figure/caption mismatch, though for a different reason than initially
    described). Correct version: x-axis is tissue, one line per mouse
    connecting its retina and optic-nerve values, colored by condition."""
    df = pd.read_csv(TABLES_DIR / "paired_mixed_model_data.csv")
    sub = df[df["gene"] == gene]
    fig, ax = plt.subplots(figsize=(6, 5.5), facecolor=BG)
    ax.set_facecolor(BG)
    colors = {"Ground": "#c3c2b7", "uG": ACCENT}
    for condition, color in colors.items():
        csub = sub[sub["condition"] == condition]
        piv = csub.pivot(index="mouse", columns="tissue", values="expr")
        piv = piv[["retina", "optic_nerve"]]
        for _, row in piv.iterrows():
            ax.plot([0, 1], [row["retina"], row["optic_nerve"]], color=color,
                    alpha=0.5, linewidth=1.3, zorder=2)
        means = piv.mean()
        ax.plot([0, 1], [means["retina"], means["optic_nerve"]], color=color, linewidth=3.5,
                marker="o", markersize=8, label=f"{condition} (group mean, n={len(piv)})",
                markeredgecolor="black", markeredgewidth=0.6, zorder=4)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["Retina", "Optic nerve"])
    ax.set_xlim(-0.15, 1.15)
    ax.set_ylabel("VST expression")
    ax.set_title(title, fontsize=9.5, loc="left")
    ax.grid(axis="y", color="#e1e0d9", linewidth=0.7, zorder=0)
    ax.set_axisbelow(True)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    ax.legend(frameon=False, fontsize=9, loc="best")
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / out_name, dpi=300, facecolor=BG, bbox_inches="tight")
    plt.close(fig)


def fig5_paired_interaction():
    """Shows only Vegfa (Cbs moved to a supplementary figure per external
    review, since a nonsignificant interaction beside the central result
    dilutes the main story). Each thin line is one mouse's retina-to-optic-
    nerve pair; a steeper line-fan divergence between the two condition
    colors is what a tissue-by-condition interaction looks like."""
    _plot_paired_tissue(
        "Vegfa",
        "Vegfa expression in paired retina and optic nerve",
        "gsr_fig5_paired_interaction.png",
    )
    _plot_paired_tissue(
        "Cbs",
        "Cbs expression in paired retina and optic nerve",
        "gsr_figS1_cbs_paired_interaction.png",
    )


QC_FLAGGED_ON = {"MHU-8_ON_FLT_FLT02", "MHU-8_ON_FLT_FLT06", "MHU-8_ON_FLT_FLT21"}
CONDITION_COLORS = {
    "Ground": "#c3c2b7", "uG": ACCENT, "0.33G": "#8fb3e0",
    "0.67G": "#5590cf", "1G_AG": "#1c4f8a",
}
CONDITION_ORDER = ["Ground", "uG", "0.33G", "0.67G", "1G_AG"]


def figS2_pca():
    """Supplementary PCA figure -- external review noted the QC argument
    currently relies mostly on RINe/Cook's-distance summaries (Figure 3,
    Supplementary Table S2) without a PCA visualization, even though PCA
    was already computed in Phase 2 (results/tables/qc_*_pca.csv) and used
    to identify the three most extreme 0.33G optic-nerve outliers cited in
    the manuscript's QC discussion. Colored by condition; optic-nerve panel
    marks the three RINe<5/unmeasured QC-flagged samples."""
    fig, axes = plt.subplots(1, 2, figsize=(11, 5), facecolor=BG)
    for ax, tissue, fname in [(axes[0], "Optic nerve", "qc_optic_nerve_pca.csv"),
                               (axes[1], "Retina", "qc_retina_pca.csv")]:
        df = pd.read_csv(TABLES_DIR / fname)
        ax.set_facecolor(BG)
        for cond in CONDITION_ORDER:
            sub = df[df["condition"] == cond]
            flagged = sub["sample"].isin(QC_FLAGGED_ON) if tissue == "Optic nerve" else pd.Series(False, index=sub.index)
            ax.scatter(sub.loc[~flagged, "PC1"], sub.loc[~flagged, "PC2"],
                       color=CONDITION_COLORS[cond], s=55, label=cond,
                       edgecolor="black", linewidth=0.4, zorder=3)
            if flagged.any():
                ax.scatter(sub.loc[flagged, "PC1"], sub.loc[flagged, "PC2"],
                           color=CONDITION_COLORS[cond], s=90, marker="X",
                           edgecolor="#c0392b", linewidth=1.5, zorder=4)
        ax.set_xlabel("PC1")
        ax.set_ylabel("PC2")
        ax.set_title(tissue, fontsize=10, loc="left")
        ax.grid(color="#e1e0d9", linewidth=0.7, zorder=0)
        ax.set_axisbelow(True)
        for spine in ["top", "right"]:
            ax.spines[spine].set_visible(False)
    from matplotlib.lines import Line2D
    handles, labels = axes[0].get_legend_handles_labels()
    flag_handle = Line2D([0], [0], marker="X", color="w", markerfacecolor="grey",
                         markeredgecolor="#c0392b", markersize=9, linestyle="")
    axes[0].legend(handles=handles + [flag_handle],
                   labels=labels + ["QC-flagged (RINe<5/unmeasured)"],
                   frameon=False, fontsize=7.5, loc="best")
    fig.suptitle("Sample-level PCA, both tissues, all five conditions", fontsize=11, y=1.02)
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "gsr_figS2_pca.png", dpi=300, facecolor=BG, bbox_inches="tight")
    plt.close(fig)


def figS3_ag_contrasts():
    """Dedicated inferential artificial-gravity contrast figure -- external
    review noted the manuscript lacked one, with the AG-restoration story
    scattered across TOST tables and prose numbers. Vegfa, optic nerve,
    all five contrasts from deseq_panel_screen_optic_nerve.csv (each
    contrast's own panel-level BH correction, per the multiplicity
    disclosure in main-text Limitations), with the two TOST equivalence
    margins shown as shaded bands around the 1G-vs-Ground contrast --
    the one contrast an equivalence claim is actually about."""
    df = pd.read_csv(TABLES_DIR / "deseq_panel_screen_optic_nerve.csv")
    row = df[df["SYMBOL"] == "Vegfa"].set_index("contrast")

    contrasts = [
        ("uG_vs_Ground", "uG vs Ground"),
        ("0.33G_vs_uG", "0.33G vs uG"),
        ("0.67G_vs_uG", "0.67G vs uG"),
        ("1G_AG_vs_uG", "1G vs uG"),
        ("1G_AG_vs_Ground", "1G vs Ground"),
    ]
    fig, ax = plt.subplots(figsize=(7.5, 4.8), facecolor=BG)
    ax.set_facecolor(BG)
    ylo, yhi = -0.7, len(contrasts) - 0.3
    ax.set_ylim(ylo, yhi)

    # Equivalence bands, centered on log2FC=0, confined to the 1G-vs-Ground
    # row (y=0) only -- ymin/ymax below are axes-fraction coords computed
    # from the explicit ylim set above so the band lines up with that row.
    band_ymin = (-0.5 - ylo) / (yhi - ylo)
    band_ymax = (0.5 - ylo) / (yhi - ylo)
    margin_conventional, margin_data_driven = 0.5, 0.25 * abs(-1.1645)
    ax.axvspan(-margin_conventional, margin_conventional, ymin=band_ymin, ymax=band_ymax,
               color="#f2d492", alpha=0.35, zorder=1,
               label=f"Exploratory equivalence margin (±{margin_conventional:.2g})")
    ax.axvspan(-margin_data_driven, margin_data_driven, ymin=band_ymin, ymax=band_ymax,
               color="#f2a65a", alpha=0.45, zorder=1,
               label=f"Exploratory equivalence margin (±{margin_data_driven:.2g}, data-driven)")

    y = np.arange(len(contrasts))[::-1]
    for yi, (key, label) in zip(y, contrasts):
        r = row.loc[key]
        lfc, se, q = r["log2FoldChange"], r["lfcSE"], r["panel_q_BH"]
        ci_lo, ci_hi = lfc - 1.96 * se, lfc + 1.96 * se
        color = ACCENT if q < 0.05 else NEUTRAL
        ax.hlines(yi, ci_lo, ci_hi, color=color, linewidth=2, zorder=3)
        ax.scatter(lfc, yi, color=color, s=60, zorder=4, edgecolor="black", linewidth=0.5)
        ax.text(ci_hi + 0.12, yi, f"q={q:.3g}", va="center", fontsize=8, color=color)

    ax.axvline(0, color="#898781", linewidth=0.8, linestyle=(0, (3, 3)), zorder=2)
    ax.set_yticks(y)
    ax.set_yticklabels([label for _, label in contrasts], fontsize=10)
    ax.set_xlabel("Vegfa log2FC, optic nerve, 95% CI", fontsize=9)
    ax.set_title("Optic-nerve Vegfa contrasts\n"
                 "Shaded bands: exploratory equivalence margins around log2FC=0, shown "
                 "at the 1G-vs-Ground row",
                 fontsize=9.5, loc="left")
    ax.legend(frameon=False, fontsize=7.5, loc="upper left", bbox_to_anchor=(0, -0.15))
    ax.grid(axis="x", color="#e1e0d9", linewidth=0.7, zorder=0)
    ax.set_axisbelow(True)
    for spine in ["top", "right", "left"]:
        ax.spines[spine].set_visible(False)
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "gsr_figS3_ag_contrasts.png", dpi=300, facecolor=BG, bbox_inches="tight")
    plt.close(fig)


def main():
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    fig1_workflow()
    print("wrote gsr_fig1_workflow.png")
    fig2_panel_screen()
    print("wrote gsr_fig2_panel_screen.png")
    src = FIGURES_DIR / "deepdive_vegfa_optic_nerve_boxplot.png"
    dst = FIGURES_DIR / "gsr_fig3_vegfa_boxplot.png"
    if src.exists():
        shutil.copy(src, dst)
        print("wrote gsr_fig3_vegfa_boxplot.png (copied from deep dive)")
    fig4_qc_sensitivity()
    print("wrote gsr_fig4_qc_sensitivity.png")
    fig5_paired_interaction()
    print("wrote gsr_fig5_paired_interaction.png")
    figS2_pca()
    print("wrote gsr_figS2_pca.png")
    figS3_ag_contrasts()
    print("wrote gsr_figS3_ag_contrasts.png")


if __name__ == "__main__":
    main()
