#!/usr/bin/env python3
"""
IPF All-Tile Molecular Validation Plots
========================================
Generates enrichment plots for ALL tiles predicted by models
(annotated + unannotated/novel regions combined) to confirm
the model finds correct regions for all 4 tissue classes.

Uses the same methodology as generate_convergence_figures.py
but focuses on class-marker enrichment with clear annotated vs novel
breakdowns.

Input:  outputs/IPF_GSE250346/molecular_validation/ipf_tiles_marker_counts.csv
Output: outputs/IPF_GSE250346/molecular_validation/plots/
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd
from pathlib import Path
from scipy import stats

# ── Paths ──────────────────────────────────────────────────────────────────
ROOT = Path(__file__).resolve().parent.parent
VALIDATION_DIR = ROOT / "outputs" / "IPF_GSE250346" / "molecular_validation"
TX_CSV = VALIDATION_DIR / "ipf_tiles_marker_counts.csv"
OUT_DIR = VALIDATION_DIR / "plots"
OUT_DIR.mkdir(parents=True, exist_ok=True)

# ── Constants ──────────────────────────────────────────────────────────────
CLASS_NAMES = {
    "airway_epithelial_remodeling": "AER",
    "fibrotic_remodeling": "FR",
    "preserved_alveoli": "PA",
    "normal_airway": "NA",
}
CLASS_COLORS = {
    "AER": "#d62728",
    "FR": "#17becf",
    "PA": "#bcbd22",
    "NA": "#8c564b",
}
CLASS_ORDER = ["PA", "FR", "AER", "NA"]

MARKER_GROUPS: dict[str, list[str]] = {
    "PA":  ["AGER", "SFTPC"],
    "FR":  ["COL1A1", "COL1A2", "COL3A1", "POSTN", "CTHRC1", "FAP", "ACTA2"],
    "AER": ["KRT5", "KRT17", "KRT14", "TP63", "MMP7"],
    "NA":  ["FOXJ1", "SCGB1A1", "SCGB3A2", "MUC5B"],
}
ALL_MARKERS = [g for grp in ["PA", "FR", "AER", "NA"] for g in MARKER_GROUPS[grp]]


def load_data() -> pd.DataFrame:
    """Load tile marker counts, filter to tiles with transcripts."""
    df = pd.read_csv(TX_CSV)
    df = df[
        (df["transcript_overlap_status"] == "has_transcripts")
        & (df["total_qv20_transcripts"] > 0)
    ].copy()
    df["Class"] = df["pred_class"].map(CLASS_NAMES)
    return df


def compute_enrichment(df: pd.DataFrame) -> pd.DataFrame:
    """Compute enrichment ratio (class mean / other mean) for every gene × class."""
    rows = []
    for cls_full, cls_short in CLASS_NAMES.items():
        own = df[df["pred_class"] == cls_full]
        other = df[df["pred_class"] != cls_full]
        for gene in ALL_MARKERS:
            if gene not in df.columns:
                continue
            own_mean = own[gene].mean()
            other_mean = other[gene].mean()
            ratio = own_mean / max(other_mean, 0.001)
            expected_cls = None
            for k, v in MARKER_GROUPS.items():
                if gene in v:
                    expected_cls = k
            rows.append({
                "gene": gene,
                "class": cls_short,
                "class_full": cls_full,
                "mean_in_class": own_mean,
                "mean_other": other_mean,
                "enrichment_ratio": ratio,
                "n_in_class": len(own),
                "expected_class": expected_cls,
                "is_own_marker": cls_short == expected_cls,
            })
    return pd.DataFrame(rows)


# ═══════════════════════════════════════════════════════════════════════════
# PLOT 1: Gene × Class Enrichment Heatmap (all tiles, annotated + novel)
# ═══════════════════════════════════════════════════════════════════════════
def plot_enrichment_heatmap(df: pd.DataFrame, enr: pd.DataFrame, suffix: str = "", title_extra: str = ""):
    """Heatmap of enrichment ratio for all markers × all classes."""
    genes = [g for g in ALL_MARKERS if g in df.columns]

    matrix = np.zeros((len(genes), len(CLASS_ORDER)))
    for i, gene in enumerate(genes):
        for j, cls in enumerate(CLASS_ORDER):
            row = enr[(enr["gene"] == gene) & (enr["class"] == cls)]
            if len(row) > 0:
                matrix[i, j] = row["enrichment_ratio"].values[0]

    fig, ax = plt.subplots(figsize=(8, max(8, len(genes) * 0.5)))
    im = ax.imshow(matrix, cmap="RdYlGn", aspect="auto", vmin=0.0, vmax=min(5.0, matrix.max() * 1.1))
    ax.set_xticks(range(len(CLASS_ORDER)))
    ax.set_xticklabels(CLASS_ORDER, fontsize=12, fontweight="bold")
    ax.set_yticks(range(len(genes)))
    ax.set_yticklabels(genes, fontsize=10)

    for i in range(len(genes)):
        for j in range(len(CLASS_ORDER)):
            val = matrix[i, j]
            color = "white" if val > 3.0 or val < 0.5 else "black"
            ax.text(j, i, f"{val:.2f}", ha="center", va="center",
                    fontsize=9, color=color, fontweight="bold")

    # Border the expected marker
    for j, cls in enumerate(CLASS_ORDER):
        own_genes = MARKER_GROUPS.get(cls, [])
        for i, gene in enumerate(genes):
            if gene in own_genes:
                rect = plt.Rectangle((j - 0.45, i - 0.45), 0.9, 0.9, linewidth=2.5,
                                      edgecolor=CLASS_COLORS[cls], facecolor="none")
                ax.add_patch(rect)

    plt.colorbar(im, ax=ax, label="Enrichment Ratio (class / other)", shrink=0.6)

    n = len(df)
    ax.set_title(
        f"IPF: Marker Gene Enrichment by Predicted Class{title_extra}\n"
        f"ALL Concordant Tiles (n={n}, annotated + novel)\n"
        f"(bordered = expected marker for that class)",
        fontsize=12, fontweight="bold"
    )
    plt.tight_layout()
    fname = f"all_tiles_enrichment_heatmap{suffix}.png"
    plt.savefig(OUT_DIR / fname, dpi=150)
    plt.close()
    print(f"  → {fname}")


# ═══════════════════════════════════════════════════════════════════════════
# PLOT 2: Per-Class Boxplots (annotated + novel, shown separately)
# ═══════════════════════════════════════════════════════════════════════════
def plot_per_class_boxplots_by_region(df: pd.DataFrame):
    """4-panel: each class's markers, with annotated vs novel shown."""
    fig, axes = plt.subplots(2, 2, figsize=(18, 14))

    for idx, cls in enumerate(CLASS_ORDER):
        ax = axes[idx // 2, idx % 2]
        cls_full = [k for k, v in CLASS_NAMES.items() if v == cls][0]
        markers = [m for m in MARKER_GROUPS.get(cls, []) if m in df.columns]
        if not markers:
            ax.set_title(f"{cls}: No markers")
            continue

        # Compute density for each gene
        for g in markers:
            dcol = f"{g}_density"
            if dcol not in df.columns:
                df[dcol] = (df[g] / df["total_qv20_transcripts"]) * 1000.0

        # Build grouped data: for each gene, show boxplots for each class
        positions = []
        data_groups = []
        colors_groups = []
        labels = []
        pos = 0

        for gene in markers:
            dcol = f"{gene}_density"
            for c in CLASS_ORDER:
                c_full = [k for k, v in CLASS_NAMES.items() if v == c][0]
                vals = df.loc[df["pred_class"] == c_full, dcol].dropna().values
                data_groups.append(vals)
                colors_groups.append(CLASS_COLORS[c])
                positions.append(pos)
                pos += 1
            pos += 0.5  # gap between genes

        bp = ax.boxplot(data_groups, positions=positions, widths=0.7,
                        patch_artist=True, showfliers=False,
                        medianprops=dict(color="black", linewidth=2))

        for patch, color in zip(bp["boxes"], colors_groups):
            patch.set_facecolor(color)
            patch.set_alpha(0.7)

        # Gene labels
        gene_centers = []
        for i, gene in enumerate(markers):
            center = i * (len(CLASS_ORDER) + 0.5) + (len(CLASS_ORDER) - 1) / 2
            gene_centers.append(center)

        ax.set_xticks(gene_centers)
        ax.set_xticklabels(markers, fontsize=11, fontweight="bold")
        ax.set_ylabel("Density (per 1k Tx)", fontsize=11)
        ax.set_title(f"{cls} Signature Markers", fontsize=13, fontweight="bold",
                     color=CLASS_COLORS[cls])

        # Legend
        handles = [mpatches.Patch(color=CLASS_COLORS[c], label=c) for c in CLASS_ORDER]
        ax.legend(handles=handles, fontsize=9, loc="upper right", ncol=2)

    plt.suptitle(
        "IPF: Per-Class Marker Gene Expression — ALL Tiles (Annotated + Novel)\n"
        "(each gene grouped by AI-predicted class; own markers should be highest in their class)",
        fontsize=14, fontweight="bold", y=1.01
    )
    plt.tight_layout()
    plt.savefig(OUT_DIR / "all_tiles_per_class_boxplots.png", dpi=150, bbox_inches="tight")
    plt.close()
    print("  → all_tiles_per_class_boxplots.png")


# ═══════════════════════════════════════════════════════════════════════════
# PLOT 3: Annotated vs Novel Enrichment Comparison
# ═══════════════════════════════════════════════════════════════════════════
def plot_annotated_vs_novel(df: pd.DataFrame):
    """Side-by-side enrichment ratios: annotated vs novel."""
    if "annotation_status" not in df.columns:
        print("  ⚠️ No annotation_status column, skipping")
        return

    annotated = df[df["annotation_status"] == "pathologist_overlap"]
    novel = df[df["annotation_status"] == "novel"]

    enr_ann = compute_enrichment(annotated)
    enr_nov = compute_enrichment(novel)

    # Only own markers
    own_ann = enr_ann[enr_ann["is_own_marker"]].copy()
    own_nov = enr_nov[enr_nov["is_own_marker"]].copy()

    merged = own_ann.merge(own_nov, on=["gene", "class"], suffixes=("_ann", "_nov"))

    fig, ax = plt.subplots(figsize=(12, 6))

    x = np.arange(len(merged))
    width = 0.35
    bars1 = ax.bar(x - width / 2, merged["enrichment_ratio_ann"], width,
                   label=f"Annotated (n={len(annotated)})", color="#3498db", edgecolor="white")
    bars2 = ax.bar(x + width / 2, merged["enrichment_ratio_nov"], width,
                   label=f"Novel (n={len(novel)})", color="#e74c3c", edgecolor="white")

    ax.axhline(y=1.0, color="black", linestyle="--", linewidth=1, alpha=0.5)

    labels = [f"{r['gene']} ({r['class']})" for _, r in merged.iterrows()]
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=10)
    ax.set_ylabel("Enrichment Ratio", fontsize=12)
    ax.set_title("IPF: Annotated vs Novel Region Enrichment\n"
                 "(each marker tested in its expected class — novel should match annotated)",
                 fontsize=13, fontweight="bold")
    ax.legend(fontsize=11)

    for i, (_, r) in enumerate(merged.iterrows()):
        ax.text(i - width / 2, r["enrichment_ratio_ann"] + 0.1,
                f"{r['enrichment_ratio_ann']:.1f}×", ha="center", fontsize=8, fontweight="bold")
        ax.text(i + width / 2, r["enrichment_ratio_nov"] + 0.1,
                f"{r['enrichment_ratio_nov']:.1f}×", ha="center", fontsize=8, fontweight="bold",
                color="#e74c3c")

    plt.tight_layout()
    plt.savefig(OUT_DIR / "all_tiles_annotated_vs_novel.png", dpi=150)
    plt.close()
    print("  → all_tiles_annotated_vs_novel.png")


# ═══════════════════════════════════════════════════════════════════════════
# PLOT 4: Statistical Significance (Mann-Whitney U for all markers)
# ═══════════════════════════════════════════════════════════════════════════
def plot_statistical_significance(df: pd.DataFrame):
    """Horizontal bar: -log10(p-value) for each marker in its expected class."""
    results = []
    for cls, markers in MARKER_GROUPS.items():
        cls_full = [k for k, v in CLASS_NAMES.items() if v == cls][0]
        for gene in markers:
            if gene not in df.columns:
                continue
            own = df.loc[df["pred_class"] == cls_full, gene].dropna()
            other = df.loc[df["pred_class"] != cls_full, gene].dropna()
            if len(own) > 5 and len(other) > 5:
                stat, pval = stats.mannwhitneyu(own, other, alternative="greater")
                results.append({
                    "gene": gene, "class": cls,
                    "p_value": pval,
                    "neg_log10_p": -np.log10(max(pval, 1e-300)),
                    "median_own": own.median(),
                    "median_other": other.median(),
                })

    sig_df = pd.DataFrame(results).sort_values("neg_log10_p", ascending=True)

    fig, ax = plt.subplots(figsize=(10, max(6, len(sig_df) * 0.4)))
    colors = [CLASS_COLORS[r["class"]] for _, r in sig_df.iterrows()]
    ax.barh(range(len(sig_df)), sig_df["neg_log10_p"], color=colors, edgecolor="white")
    ax.set_yticks(range(len(sig_df)))
    ax.set_yticklabels([f"{r['gene']} ({r['class']})" for _, r in sig_df.iterrows()], fontsize=10)
    ax.axvline(x=-np.log10(0.05), color="red", linestyle="--", linewidth=1.5, label="p=0.05")
    ax.axvline(x=-np.log10(0.001), color="darkred", linestyle=":", linewidth=1.5, label="p=0.001")
    ax.set_xlabel("-log10(p-value)", fontsize=12)
    ax.set_title("IPF: Mann-Whitney U — All Tiles (Annotated + Novel)\n"
                 "(each marker tested: class vs rest)", fontsize=13, fontweight="bold")
    ax.legend(fontsize=10)
    plt.tight_layout()
    plt.savefig(OUT_DIR / "all_tiles_statistical_significance.png", dpi=150)
    plt.close()
    print("  → all_tiles_statistical_significance.png")


# ═══════════════════════════════════════════════════════════════════════════
# PLOT 5: Fold Enrichment Bar Chart (all markers, all classes)
# ═══════════════════════════════════════════════════════════════════════════
def plot_fold_enrichment(enr: pd.DataFrame):
    """Bar chart: fold enrichment for each marker in its expected class."""
    own = enr[enr["is_own_marker"]].copy()
    own = own.sort_values("enrichment_ratio", ascending=True)

    fig, ax = plt.subplots(figsize=(14, 6))
    colors = [CLASS_COLORS[r["class"]] for _, r in own.iterrows()]
    bars = ax.barh(range(len(own)), own["enrichment_ratio"], color=colors, edgecolor="white")
    ax.axvline(x=1.0, color="black", linestyle="--", linewidth=1, alpha=0.5, label="No enrichment")
    ax.axvline(x=1.5, color="green", linestyle=":", linewidth=1, alpha=0.5, label="1.5× threshold")

    labels = [f"{r['gene']} ({r['class']})" for _, r in own.iterrows()]
    ax.set_yticks(range(len(own)))
    ax.set_yticklabels(labels, fontsize=10)
    ax.set_xlabel("Fold Enrichment (class mean / other mean)", fontsize=12)
    ax.set_title("IPF: Marker Gene Fold Enrichment — All Tiles\n"
                 "(each gene tested in its expected class)", fontsize=13, fontweight="bold")
    ax.legend(fontsize=10)

    for i, (_, r) in enumerate(own.iterrows()):
        ax.text(r["enrichment_ratio"] + 0.1, i, f"{r['enrichment_ratio']:.1f}×",
                va="center", fontsize=9, fontweight="bold")

    plt.tight_layout()
    plt.savefig(OUT_DIR / "all_tiles_fold_enrichment.png", dpi=150)
    plt.close()
    print("  → all_tiles_fold_enrichment.png")


# ═══════════════════════════════════════════════════════════════════════════
# PLOT 6: Radar Chart (all classes)
# ═══════════════════════════════════════════════════════════════════════════
def plot_radar(df: pd.DataFrame, enr: pd.DataFrame):
    """Spider chart for selected markers across all classes."""
    selected = ["KRT5", "KRT17", "MMP7", "COL1A1", "POSTN", "CTHRC1",
                "SFTPC", "AGER", "FOXJ1", "SCGB1A1"]
    genes = [g for g in selected if g in df.columns]

    angles = np.linspace(0, 2 * np.pi, len(genes), endpoint=False).tolist()
    angles += angles[:1]

    fig, ax = plt.subplots(figsize=(10, 10), subplot_kw=dict(polar=True))
    for cls in CLASS_ORDER:
        values = []
        for gene in genes:
            row = enr[(enr["gene"] == gene) & (enr["class"] == cls)]
            values.append(row["enrichment_ratio"].values[0] if len(row) > 0 else 1.0)
        values += values[:1]
        ax.plot(angles, values, "o-", linewidth=2, label=cls,
                color=CLASS_COLORS[cls], alpha=0.8)
        ax.fill(angles, values, alpha=0.08, color=CLASS_COLORS[cls])

    ax.set_xticks(angles[:-1])
    ax.set_xticklabels(genes, fontsize=10, fontweight="bold")
    ax.set_title("IPF: All-Class Enrichment Radar — All Tiles\n"
                 "(each class should peak on its own markers)",
                 fontsize=13, fontweight="bold", pad=20)
    ax.legend(loc="upper right", bbox_to_anchor=(1.3, 1.1), fontsize=10)
    plt.tight_layout()
    plt.savefig(OUT_DIR / "all_tiles_radar.png", dpi=150, bbox_inches="tight")
    plt.close()
    print("  → all_tiles_radar.png")


# ═══════════════════════════════════════════════════════════════════════════
def main():
    print("=" * 60)
    print("IPF ALL-TILE ENRICHMENT PLOTS")
    print("(annotated + novel regions combined)")
    print("=" * 60)

    if not TX_CSV.exists():
        print(f"❌ Missing: {TX_CSV}")
        return

    df = load_data()
    print(f"\nLoaded {len(df)} tiles with transcripts")
    print(f"  Annotated: {len(df[df['annotation_status']=='pathologist_overlap'])}")
    print(f"  Novel:     {len(df[df['annotation_status']=='novel'])}")
    print(f"  Classes:   {df['Class'].value_counts().to_dict()}\n")

    enr = compute_enrichment(df)

    # Scorecard first
    print("=== ENRICHMENT SCORECARD ===")
    own = enr[enr["is_own_marker"]].copy()
    correct = 0
    total = 0
    for _, r in own.iterrows():
        # Find peak class for this gene
        gene_rows = enr[enr["gene"] == r["gene"]]
        peak = gene_rows.sort_values("enrichment_ratio", ascending=False).iloc[0]
        is_correct = peak["class"] == r["class"]
        if is_correct:
            correct += 1
        total += 1
        mark = "✅" if is_correct else "❌"
        print(f"  {r['gene']:>10} in {r['class']:>4}: {r['enrichment_ratio']:.2f}×  "
              f"(peaks in {peak['class']}: {peak['enrichment_ratio']:.2f}×) {mark}")
    print(f"\nScorecard: {correct}/{total} markers peak in expected class\n")

    # Generate all plots
    plot_enrichment_heatmap(df, enr)
    plot_per_class_boxplots_by_region(df)
    plot_annotated_vs_novel(df)
    plot_statistical_significance(df)
    plot_fold_enrichment(enr)
    plot_radar(df, enr)

    print(f"\n{'=' * 60}")
    print(f"All plots saved to: {OUT_DIR}")
    print(f"{'=' * 60}")


if __name__ == "__main__":
    main()
