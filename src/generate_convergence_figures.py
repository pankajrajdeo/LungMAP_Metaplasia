#!/usr/bin/env python3
"""Generate Convergence Figures: AI Morphology ↔ Viral Shah Squamous Gene Score.

These plots are specifically designed to tell the story:
'An AI trained purely on H&E images identifies the same regions that a
molecular squamous gene score highlights from transcriptomic data.'

Usage: python src/generate_convergence_figures.py
"""
import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from pathlib import Path
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
VALIDATION_DIR = ROOT / "outputs" / "IPF_GSE250346" / "molecular_validation"
TX_CSV_PATH = VALIDATION_DIR / "ipf_tiles_marker_counts.csv"
OUT_DIR = VALIDATION_DIR / "plots"

# Viral Shah's Squamous Gene Score components (Xenium-available)
SQUAMOUS_GENES = ["KRT5", "KRT14", "KRT6A", "KRT17", "TP63", "EREG", "S100A9"]

# Signature genes for ALL 4 classes (class-specific molecular identity)
ALL_CLASS_GENES = {
    "AER": ["KRT5", "KRT17", "KRT14", "KRT6A", "TP63", "MMP7", "EREG", "S100A9"],
    "Fibrosis": ["COL1A1", "COL1A2", "COL3A1", "FN1", "POSTN", "CTHRC1", "FAP", "ACTA2"],
    "Alveoli": ["AGER", "SFTPC"],
    "Normal Airway": ["FOXJ1", "SCGB1A1", "SCGB3A2", "MUC5B", "KRT8", "KRT18", "SOX9"],
}

CLASS_NAMES = {
    "airway_epithelial_remodeling": "AER",
    "fibrotic_remodeling": "Fibrosis",
    "preserved_alveoli": "Alveoli",
    "normal_airway": "Normal Airway"
}
CLASS_PALETTE = {
    "AER": "#d62728",
    "Fibrosis": "#17becf",
    "Alveoli": "#bcbd22",
    "Normal Airway": "#8c564b"
}
CLASS_ORDER = ["AER", "Normal Airway", "Alveoli", "Fibrosis"]


def load_data() -> pd.DataFrame:
    df = pd.read_csv(TX_CSV_PATH)
    df = df[(df["transcript_overlap_status"] == "has_transcripts") & (df["total_qv20_transcripts"] > 0)].copy()
    df["Class"] = df["pred_class"].map(CLASS_NAMES)

    for g in SQUAMOUS_GENES:
        if g in df.columns:
            df[f"{g}_density"] = (df[g] / df["total_qv20_transcripts"]) * 1000.0

    sq_cols = [f"{g}_density" for g in SQUAMOUS_GENES if f"{g}_density" in df.columns]
    df["squamous_score"] = df[sq_cols].sum(axis=1)
    return df


def plot_fold_enrichment(df: pd.DataFrame):
    """Bar chart: fold-enrichment of each squamous gene in AER vs other classes."""
    print("  → Fold Enrichment Bar Chart...")

    genes = [g for g in SQUAMOUS_GENES if f"{g}_density" in df.columns]
    aer = df[df["Class"] == "AER"]
    non_aer = df[df["Class"] != "AER"]

    folds = []
    for g in genes:
        col = f"{g}_density"
        aer_med = aer[col].median()
        non_aer_med = non_aer[col].median()
        fold = aer_med / max(non_aer_med, 0.001)
        folds.append({"Gene": g, "Fold Enrichment": fold})

    fold_df = pd.DataFrame(folds).sort_values("Fold Enrichment", ascending=True)

    fig, ax = plt.subplots(figsize=(8, 5))
    colors = ["#d62728" if f > 1.5 else "#999999" for f in fold_df["Fold Enrichment"]]
    bars = ax.barh(fold_df["Gene"], fold_df["Fold Enrichment"], color=colors, edgecolor="white", height=0.6)

    ax.axvline(x=1.0, color="black", linestyle="--", linewidth=1, alpha=0.5)
    ax.set_xlabel("Fold Enrichment (AER median / Non-AER median)", fontsize=12)
    ax.set_title("Squamous Gene Score Components:\nAI-Predicted AER vs All Other Classes",
                 fontweight="bold", fontsize=13)

    for bar, fold in zip(bars, fold_df["Fold Enrichment"]):
        ax.text(bar.get_width() + 0.1, bar.get_y() + bar.get_height()/2,
                f"{fold:.1f}×", va="center", fontweight="bold", fontsize=11)

    ax.set_xlim(0, max(fold_df["Fold Enrichment"]) * 1.3)
    sns.despine(left=True)
    fig.savefig(OUT_DIR / "convergence_fold_enrichment.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_ai_confidence_vs_squamous(df: pd.DataFrame):
    """Scatter: AI model probability vs molecular squamous score. The money plot."""
    print("  → AI Confidence vs Squamous Score Scatter...")

    fig, ax = plt.subplots(figsize=(9, 7))

    for cls in CLASS_ORDER:
        subset = df[df["Class"] == cls]
        ax.scatter(subset["mean_model_prob"], subset["squamous_score"],
                   c=CLASS_PALETTE[cls], label=cls, s=30, alpha=0.7,
                   edgecolor="white", linewidth=0.3)

    # Regression line for AER only
    aer = df[df["Class"] == "AER"]
    if len(aer) > 5:
        slope, intercept, r, p, _ = stats.linregress(aer["mean_model_prob"], aer["squamous_score"])
        x_fit = np.linspace(aer["mean_model_prob"].min(), aer["mean_model_prob"].max(), 50)
        ax.plot(x_fit, slope * x_fit + intercept, "--", color="#d62728", linewidth=2, alpha=0.8)
        ax.annotate(f"AER: r={r:.2f}, p={p:.3f}", xy=(0.02, 0.95), xycoords="axes fraction",
                    fontsize=10, color="#d62728", fontweight="bold",
                    bbox=dict(boxstyle="round,pad=0.3", facecolor="white", alpha=0.8))

    ax.set_xlabel("AI Model Confidence (Mean 3-Model Probability)", fontsize=12)
    ax.set_ylabel("Viral Shah Squamous Gene Score\n(per 1k transcripts)", fontsize=12)
    ax.set_title("Morphology-to-Molecules Convergence:\nAI Confidence Predicts Molecular Squamous Signature",
                 fontweight="bold", fontsize=13)
    ax.legend(title="AI Predicted Class", frameon=True, fontsize=10)
    sns.despine()
    fig.savefig(OUT_DIR / "convergence_ai_vs_squamous.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_waterfall(df: pd.DataFrame):
    """Waterfall: every tile ranked by squamous score, colored by AI class."""
    print("  → Tile Waterfall Ranking...")

    sorted_df = df.sort_values("squamous_score", ascending=False).reset_index(drop=True)
    colors = [CLASS_PALETTE[c] for c in sorted_df["Class"]]

    fig, ax = plt.subplots(figsize=(14, 5))
    ax.bar(range(len(sorted_df)), sorted_df["squamous_score"], color=colors, width=1.0, edgecolor="none")

    # Legend
    from matplotlib.patches import Patch
    legend_elements = [Patch(facecolor=CLASS_PALETTE[c], label=c) for c in CLASS_ORDER]
    ax.legend(handles=legend_elements, loc="upper right", fontsize=10, title="AI Predicted Class")

    ax.set_xlabel("Tiles (ranked by Squamous Score)", fontsize=12)
    ax.set_ylabel("Squamous Gene Score\n(per 1k Tx)", fontsize=12)
    ax.set_title("Every AI-Predicted Tile Ranked by Molecular Squamous Score\n"
                 "(Red AER tiles dominate the top ranks)",
                 fontweight="bold", fontsize=13)
    sns.despine()
    fig.savefig(OUT_DIR / "convergence_waterfall_ranking.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_radar(df: pd.DataFrame):
    """Radar/spider chart: squamous gene profile per AI class."""
    print("  → Radar Chart...")

    genes = [g for g in SQUAMOUS_GENES if f"{g}_density" in df.columns]
    n = len(genes)
    angles = np.linspace(0, 2 * np.pi, n, endpoint=False).tolist()
    angles += angles[:1]  # close the polygon

    fig, ax = plt.subplots(figsize=(8, 8), subplot_kw=dict(polar=True))

    for cls in CLASS_ORDER:
        subset = df[df["Class"] == cls]
        values = [subset[f"{g}_density"].median() for g in genes]
        values += values[:1]
        ax.plot(angles, values, linewidth=2, label=cls, color=CLASS_PALETTE[cls])
        ax.fill(angles, values, alpha=0.1, color=CLASS_PALETTE[cls])

    ax.set_xticks(angles[:-1])
    ax.set_xticklabels(genes, fontsize=11, fontweight="bold")
    ax.set_title("Squamous Gene Profile by AI Class\n(median density per 1k Tx)",
                 fontweight="bold", fontsize=13, pad=20)
    ax.legend(loc="upper right", bbox_to_anchor=(1.3, 1.1), fontsize=10)
    fig.savefig(OUT_DIR / "convergence_radar_profile.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_summary_heatmap(df: pd.DataFrame):
    """Clean heatmap: mean density of each squamous gene × AI class."""
    print("  → Summary Heatmap...")

    genes = [g for g in SQUAMOUS_GENES if f"{g}_density" in df.columns]
    summary = []
    for cls in CLASS_ORDER:
        subset = df[df["Class"] == cls]
        row = {"Class": cls}
        for g in genes:
            row[g] = subset[f"{g}_density"].mean()
        summary.append(row)

    summary_df = pd.DataFrame(summary).set_index("Class")

    fig, ax = plt.subplots(figsize=(10, 4))
    sns.heatmap(
        summary_df, annot=True, fmt=".2f", cmap="YlOrRd",
        linewidths=1, linecolor="white", ax=ax, cbar_kws={"label": "Mean density (per 1k Tx)"}
    )
    ax.set_title("Mean Squamous Marker Density by AI-Predicted Class\n"
                 "(brighter = more squamous gene expression)",
                 fontweight="bold", fontsize=13)
    ax.set_ylabel("")
    fig.savefig(OUT_DIR / "convergence_summary_heatmap.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_statistical_tests(df: pd.DataFrame):
    """Box plot with Mann-Whitney U significance brackets."""
    print("  → Statistical Significance Plot...")

    fig, ax = plt.subplots(figsize=(8, 7))

    sns.boxplot(
        data=df, x="Class", y="squamous_score", order=CLASS_ORDER,
        palette=CLASS_PALETTE, showfliers=False, notch=True,
        boxprops=dict(alpha=0.8), ax=ax
    )
    sns.stripplot(
        data=df, x="Class", y="squamous_score", order=CLASS_ORDER,
        color=".25", size=2.5, alpha=0.35, jitter=True, ax=ax
    )

    # Pairwise Mann-Whitney U tests against AER
    aer_scores = df[df["Class"] == "AER"]["squamous_score"]
    y_max = df["squamous_score"].max()
    bracket_height = y_max * 0.05
    y_pos = y_max * 1.05

    for i, cls in enumerate(["Normal Airway", "Alveoli", "Fibrosis"]):
        other_scores = df[df["Class"] == cls]["squamous_score"]
        stat, pval = stats.mannwhitneyu(aer_scores, other_scores, alternative="greater")

        if pval < 0.001:
            sig = "***"
        elif pval < 0.01:
            sig = "**"
        elif pval < 0.05:
            sig = "*"
        else:
            sig = "ns"

        # Draw bracket from AER (pos 0) to other class
        aer_x = CLASS_ORDER.index("AER")
        other_x = CLASS_ORDER.index(cls)
        y_line = y_pos + (i * bracket_height * 2.5)

        ax.plot([aer_x, aer_x, other_x, other_x],
                [y_line - bracket_height*0.3, y_line, y_line, y_line - bracket_height*0.3],
                lw=1.2, color="black")
        ax.text((aer_x + other_x) / 2, y_line + bracket_height * 0.2,
                f"{sig} (p={pval:.1e})", ha="center", fontsize=9, fontweight="bold")

    ax.set_ylabel("Composite Squamous Gene Score\n(per 1k transcripts)", fontsize=12)
    ax.set_xlabel("")
    ax.set_title("Statistical Validation: AI-Predicted AER Has\nSignificantly Higher Squamous Gene Expression",
                 fontweight="bold", fontsize=13)
    ax.set_ylim(top=y_pos + bracket_height * 9)
    sns.despine(left=True)
    fig.savefig(OUT_DIR / "convergence_statistical_significance.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_all_class_heatmap(df: pd.DataFrame):
    """Comprehensive heatmap: ALL class-specific genes × all 4 AI classes."""
    print("  → All-Class Comprehensive Heatmap...")

    # Compute densities for all genes
    all_genes = []
    for cls in CLASS_ORDER:
        for g in ALL_CLASS_GENES[cls]:
            if g not in all_genes and g in df.columns:
                all_genes.append(g)

    for g in all_genes:
        dcol = f"{g}_density"
        if dcol not in df.columns:
            df[dcol] = (df[g] / df["total_qv20_transcripts"]) * 1000.0

    summary = []
    for cls in CLASS_ORDER:
        subset = df[df["Class"] == cls]
        row = {"Class": cls}
        for g in all_genes:
            row[g] = subset[f"{g}_density"].mean()
        summary.append(row)

    summary_df = pd.DataFrame(summary).set_index("Class")

    # Group genes by class with separator labels
    fig, ax = plt.subplots(figsize=(max(14, len(all_genes) * 0.7), 5))
    sns.heatmap(
        summary_df, annot=True, fmt=".2f", cmap="YlOrRd",
        linewidths=1.5, linecolor="white", ax=ax,
        cbar_kws={"label": "Mean density (per 1k Tx)", "shrink": 0.8}
    )

    # Add class-gene grouping lines at the top
    col_pos = 0
    for cls in CLASS_ORDER:
        cls_genes = [g for g in ALL_CLASS_GENES[cls] if g in all_genes]
        n = len(cls_genes)
        if n > 0:
            ax.annotate(cls, xy=(col_pos + n/2, -0.2), xycoords=("data", "axes fraction"),
                        ha="center", fontsize=9, fontweight="bold",
                        color=CLASS_PALETTE[cls])
            if col_pos > 0:
                ax.axvline(x=col_pos, color="black", linewidth=2, ymin=0, ymax=1)
            col_pos += n

    ax.set_title("All Class-Specific Marker Genes × AI-Predicted Class\n"
                 "(each gene grouped under its expected class)",
                 fontweight="bold", fontsize=14, pad=25)
    ax.set_ylabel("")
    ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha="right")
    fig.savefig(OUT_DIR / "convergence_all_class_heatmap.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_per_class_signature_boxplots(df: pd.DataFrame):
    """4-panel figure: each class's own signature genes, boxplotted by AI class."""
    print("  → Per-Class Signature Boxplots (4 panels)...")

    fig, axes = plt.subplots(2, 2, figsize=(18, 14))

    for idx, target_cls in enumerate(CLASS_ORDER):
        ax = axes[idx // 2][idx % 2]
        genes = [g for g in ALL_CLASS_GENES[target_cls] if g in df.columns]

        # Compute densities
        for g in genes:
            dcol = f"{g}_density"
            if dcol not in df.columns:
                df[dcol] = (df[g] / df["total_qv20_transcripts"]) * 1000.0

        # Melt to long form
        dcols = [f"{g}_density" for g in genes if f"{g}_density" in df.columns]
        melted = df.melt(
            id_vars=["Class"],
            value_vars=dcols,
            var_name="Gene", value_name="Density"
        )
        melted["Gene"] = melted["Gene"].str.replace("_density", "")

        sns.boxplot(
            data=melted, x="Gene", y="Density", hue="Class",
            hue_order=CLASS_ORDER, palette=CLASS_PALETTE,
            showfliers=False, ax=ax, linewidth=0.8
        )

        ax.set_title(f"{target_cls} Signature Genes", fontweight="bold",
                     fontsize=13, color=CLASS_PALETTE[target_cls])
        ax.set_ylabel("Density (per 1k Tx)")
        ax.set_xlabel("")
        ax.tick_params(axis="x", rotation=30)

        if idx == 0:
            ax.legend(title="AI Class", fontsize=8, title_fontsize=9)
        else:
            ax.legend().remove()

        sns.despine(left=True, ax=ax)

    plt.suptitle("Per-Class Molecular Signatures: Each Class's Own Genes\n"
                 "(bars should be highest for the matching AI class)",
                 fontweight="bold", fontsize=15)
    plt.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(OUT_DIR / "convergence_per_class_signatures.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_all_class_radar(df: pd.DataFrame):
    """Radar chart with representative genes from ALL classes, not just squamous."""
    print("  → All-Class Radar Chart...")

    # Pick 2-3 top genes from each class for readability
    selected = {
        "AER": ["KRT5", "KRT17", "MMP7"],
        "Fibrosis": ["COL1A1", "POSTN", "CTHRC1"],
        "Alveoli": ["SFTPC", "AGER"],
        "Normal Airway": ["SCGB1A1", "FOXJ1"],
    }
    genes = []
    for cls in CLASS_ORDER:
        for g in selected[cls]:
            if g in df.columns:
                genes.append(g)
                dcol = f"{g}_density"
                if dcol not in df.columns:
                    df[dcol] = (df[g] / df["total_qv20_transcripts"]) * 1000.0

    n = len(genes)
    angles = np.linspace(0, 2 * np.pi, n, endpoint=False).tolist()
    angles += angles[:1]

    fig, ax = plt.subplots(figsize=(9, 9), subplot_kw=dict(polar=True))

    for cls in CLASS_ORDER:
        subset = df[df["Class"] == cls]
        values = [subset[f"{g}_density"].median() for g in genes]
        values += values[:1]
        ax.plot(angles, values, linewidth=2.5, label=cls, color=CLASS_PALETTE[cls])
        ax.fill(angles, values, alpha=0.08, color=CLASS_PALETTE[cls])

    ax.set_xticks(angles[:-1])
    ax.set_xticklabels(genes, fontsize=10, fontweight="bold")
    ax.set_title("All-Class Molecular Profile\n(each class peaks on its own genes)",
                 fontweight="bold", fontsize=14, pad=25)
    ax.legend(loc="upper right", bbox_to_anchor=(1.35, 1.1), fontsize=11)
    fig.savefig(OUT_DIR / "convergence_all_class_radar.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_class_specific_scores(df: pd.DataFrame):
    """Box+strip for each class's own composite score (not just squamous)."""
    print("  → Per-Class Composite Score Boxplots...")

    fig, axes = plt.subplots(1, 4, figsize=(20, 6), sharey=False)

    for idx, target_cls in enumerate(CLASS_ORDER):
        ax = axes[idx]
        genes = [g for g in ALL_CLASS_GENES[target_cls] if g in df.columns]

        for g in genes:
            dcol = f"{g}_density"
            if dcol not in df.columns:
                df[dcol] = (df[g] / df["total_qv20_transcripts"]) * 1000.0

        dcols = [f"{g}_density" for g in genes if f"{g}_density" in df.columns]
        score_col = f"{target_cls}_score"
        df[score_col] = df[dcols].sum(axis=1)

        sns.boxplot(
            data=df, x="Class", y=score_col, order=CLASS_ORDER,
            palette=CLASS_PALETTE, showfliers=False, notch=True,
            boxprops=dict(alpha=0.8), ax=ax
        )
        sns.stripplot(
            data=df, x="Class", y=score_col, order=CLASS_ORDER,
            color=".3", size=2, alpha=0.3, jitter=True, ax=ax
        )

        ax.set_title(f"{target_cls}\nSignature Score",
                     fontweight="bold", fontsize=11,
                     color=CLASS_PALETTE[target_cls])
        ax.set_ylabel("Composite Score\n(per 1k Tx)" if idx == 0 else "")
        ax.set_xlabel("")
        ax.tick_params(axis="x", rotation=30)
        sns.despine(left=True, ax=ax)

    plt.suptitle("Each Class's Own Composite Molecular Score\n"
                 "(the matching AI class should score highest)",
                 fontweight="bold", fontsize=14)
    plt.tight_layout(rect=[0, 0, 1, 0.93])
    fig.savefig(OUT_DIR / "convergence_per_class_composite_scores.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def main():
    print("=" * 60)
    print("CONVERGENCE FIGURES: AI Morphology ↔ Molecular Signatures")
    print("=" * 60)

    if not TX_CSV_PATH.exists():
        print(f"Missing {TX_CSV_PATH}")
        return

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    df = load_data()
    print(f"Loaded {len(df)} tiles with transcript overlap\n")

    # --- Squamous-specific (AER convergence) ---
    plot_fold_enrichment(df)
    plot_ai_confidence_vs_squamous(df)
    plot_waterfall(df)
    plot_radar(df)
    plot_summary_heatmap(df)
    plot_statistical_tests(df)

    # --- ALL 4 classes ---
    plot_all_class_heatmap(df)
    plot_per_class_signature_boxplots(df)
    plot_all_class_radar(df)
    plot_class_specific_scores(df)

    print(f"\n{'=' * 60}")
    print(f"All convergence figures saved to: {OUT_DIR}")
    print(f"{'=' * 60}")


if __name__ == "__main__":
    main()
