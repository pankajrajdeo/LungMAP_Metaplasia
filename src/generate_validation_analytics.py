#!/usr/bin/env python3
"""Generate Statistical, ML, and Dimensionality Reduction Analytics.

This script consolidates all non-spatial analytics into a single pipeline.
It parses the final molecular validation output and generates comprehensive
publication-grade figures including Boxplots, Violins, UMAP reductions, 
ECDF distributions, and correlation matrices.

Requires: seaborn, pandas, matplotlib, scikit-learn, umap-learn
Usage: python src/generate_validation_analytics.py
"""
import pandas as pd
import seaborn as sns
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
import umap
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parent.parent
VALIDATION_DIR = ROOT / "outputs" / "IPF_GSE250346" / "molecular_validation"
TX_CSV_PATH = VALIDATION_DIR / "ipf_tiles_marker_counts.csv"
OUT_DIR = VALIDATION_DIR / "plots"

sns.set_theme(style="whitegrid")
CLASS_PALETTE = {
    "AER": "#d62728",
    "Fibrosis": "#17becf",
    "Alveoli": "#bcbd22",
    "Normal Airway": "#8c564b"
}
CLASS_NAMES = {
    "airway_epithelial_remodeling": "AER",
    "fibrotic_remodeling": "Fibrosis",
    "preserved_alveoli": "Alveoli",
    "normal_airway": "Normal Airway"
}

def main():
    if not TX_CSV_PATH.exists():
        print(f"Missing {TX_CSV_PATH}")
        return

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(TX_CSV_PATH)
    df = df[(df["transcript_overlap_status"] == "has_transcripts") & (df["total_qv20_transcripts"] > 0)].copy()

    # Raw markers to per 1k density (expanded with Viral Shah's squamous score genes)
    raw_markers = [
        "KRT5", "KRT17", "KRT14", "KRT6A", "TP63",     # squamous markers
        "EREG", "S100A9",                                # Viral's additional squamous score genes
        "MMP7", "COL1A1", "POSTN", "CTHRC1",             # fibrosis markers
        "AGER", "SFTPC",                                 # alveolar markers
        "FOXJ1", "SCGB1A1", "SCGB3A2", "SOX9", "MSLN",  # airway / epithelial markers
    ]
    density_cols = []
    for m in raw_markers:
        if m not in df.columns:
            continue
        d_col = f"{m}_density"
        df[d_col] = (df[m] / df["total_qv20_transcripts"]) * 1000.0
        density_cols.append(d_col)

    # --- Viral Shah Composite Squamous Gene Score ---
    # Sum of per-1k densities for the 7 Xenium-available squamous genes
    sq_genes_avail = [f"{g}_density" for g in ["KRT5","KRT14","KRT6A","KRT17","TP63","EREG","S100A9"] if f"{g}_density" in df.columns]
    df["squamous_score"] = df[sq_genes_avail].sum(axis=1)
    density_cols.append("squamous_score")

    df["Class"] = df["pred_class"].map(CLASS_NAMES)
    
    # ==========================================
    # 1. Global Boxplots (Core Distributions)
    # ==========================================
    print("Generating Core Boxplots...")
    fig1, axes = plt.subplots(2, 2, figsize=(12, 10))
    axes = axes.flatten()
    core_genes = ["KRT5_density", "COL1A1_density", "SFTPC_density", "SCGB1A1_density"]
    for idx, gene in enumerate(core_genes):
        sns.boxplot(
            data=df, x="Class", y=gene, ax=axes[idx], 
            palette=CLASS_PALETTE, showfliers=False, notch=True,
            boxprops=dict(alpha=0.8)
        )
        axes[idx].set_title(f"{gene.split('_')[0]} Distribution", fontweight="bold")
        axes[idx].set_ylabel("Density (per 1k Tx)")
    plt.tight_layout()
    fig1.savefig(OUT_DIR / "core_class_boxplots.png", dpi=200, bbox_inches="tight")
    plt.close(fig1)

    # ==========================================
    # 1b. Composite Squamous Score Boxplot
    # ==========================================
    print("Generating Composite Squamous Gene Score Boxplot...")
    fig1b, ax1b = plt.subplots(figsize=(8, 6))
    sns.boxplot(
        data=df, x="Class", y="squamous_score", ax=ax1b,
        palette=CLASS_PALETTE, showfliers=False, notch=True,
        boxprops=dict(alpha=0.8)
    )
    sns.stripplot(
        data=df, x="Class", y="squamous_score", ax=ax1b,
        color=".3", size=3, alpha=0.4, jitter=True
    )
    ax1b.set_title("Viral Shah Composite Squamous Gene Score by AI Class\n"
                   "(KRT5+KRT14+KRT6A+KRT17+TP63+EREG+S100A9, per 1k transcripts)",
                   fontweight="bold", fontsize=11)
    ax1b.set_ylabel("Squamous Score (sum density per 1k Tx)")
    sns.despine(left=True)
    fig1b.savefig(OUT_DIR / "squamous_gene_score_boxplot.png", dpi=300, bbox_inches="tight")
    plt.close(fig1b)

    # ==========================================
    # 2. Multi-marker Violin Panel
    # ==========================================
    print("Generating Multi-marker Violin Plot...")
    melted_aer = df.melt(
        id_vars=["Class"], 
        value_vars=[c for c in ["KRT5_density", "KRT14_density", "KRT6A_density", "KRT17_density", "TP63_density", "EREG_density", "S100A9_density"] if c in df.columns],
        var_name="Marker", value_name="Density"
    )
    melted_aer["Marker"] = melted_aer["Marker"].str.replace("_density", "")
    
    fig2, ax2 = plt.subplots(figsize=(14, 6))
    sns.violinplot(
        data=melted_aer, x="Marker", y="Density", hue="Class",
        split=False, inner="quartile", ax=ax2, palette=CLASS_PALETTE
    )
    ax2.set_title("Squamous Gene Score Components: Per-Marker Density Across AI Classes",
                  fontweight="bold")
    ax2.set_ylabel("Density (per 1k Tx)")
    ax2.legend(bbox_to_anchor=(1.02, 1), loc='upper left')
    sns.despine(left=True)
    fig2.savefig(OUT_DIR / "squamous_markers_violin_panels.png", dpi=300, bbox_inches="tight")
    plt.close(fig2)

    # ==========================================
    # 3. AER Novel vs Annotated (Boxen)
    # ==========================================
    print("Generating AER Novel vs Annotated Detail...")
    aer_df = df[df["Class"] == "AER"].copy()
    
    melted_aer_detail = aer_df.melt(
        id_vars=["annotation_status"], 
        value_vars=["KRT5_density", "KRT17_density", "MMP7_density"],
        var_name="Marker", value_name="Density"
    )
    melted_aer_detail["Marker"] = melted_aer_detail["Marker"].str.replace("_density", "")
    melted_aer_detail["Status"] = melted_aer_detail["annotation_status"].map({
        "pathologist_overlap": "Annotated",
        "novel": "Novel (Unannotated)"
    })

    fig3, ax3 = plt.subplots(figsize=(8, 6))
    sns.boxenplot(
        data=melted_aer_detail, x="Marker", y="Density", hue="Status",
        ax=ax3, palette=["#1f77b4", "#ff7f0e"]
    )
    ax3.set_title("Metaplasia Marker Loads: Novel vs Annotated (AER)")
    sns.despine(left=True)
    fig3.savefig(OUT_DIR / "aer_novel_vs_annotated_boxen.png", dpi=300, bbox_inches="tight")
    plt.close(fig3)

    # ==========================================
    # 4. Correlation Heatmap
    # ==========================================
    print("Generating Spatial Co-expression Heatmap...")
    corr_markers = ["KRT5_density", "KRT17_density", "MMP7_density", "COL1A1_density", "POSTN_density"]
    disease_df = df[df["Class"].isin(["AER", "Fibrosis"])][corr_markers]
    corr_matrix = disease_df.corr(method="pearson")

    fig4, ax4 = plt.subplots(figsize=(6, 5))
    sns.heatmap(
        corr_matrix, annot=True, cmap="coolwarm", center=0,
        xticklabels=[m.split('_')[0] for m in corr_markers], 
        yticklabels=[m.split('_')[0] for m in corr_markers],
        ax=ax4, square=True, fmt=".2f"
    )
    ax4.set_title("Co-Expression Matrix (AER & Fibrosis)")
    fig4.savefig(OUT_DIR / "metaplasia_fibrosis_correlation_heatmap.png", dpi=300, bbox_inches="tight")
    plt.close(fig4)

    # ==========================================
    # 5. AI Confidence vs Biolgical Regression
    # ==========================================
    print("Generating AI Confidence Regressions...")
    subset_df = df[df["Class"].isin(["AER", "Fibrosis"])].copy()
    fig5, (ax5a, ax5b) = plt.subplots(1, 2, figsize=(14, 6))
    
    sns.regplot(
        data=subset_df[subset_df["Class"] == "AER"], 
        x="mean_model_prob", y="KRT17_density", 
        scatter_kws={"alpha": 0.5, "color": CLASS_PALETTE["AER"], "s": 30},
        line_kws={"color": "black", "linestyle": "--"}, ax=ax5a
    )
    ax5a.set_title("AER: AI Probability vs KRT17 Density")
    
    sns.regplot(
        data=subset_df[subset_df["Class"] == "Fibrosis"], 
        x="mean_model_prob", y="COL1A1_density", 
        scatter_kws={"alpha": 0.5, "color": CLASS_PALETTE["Fibrosis"], "s": 30},
        line_kws={"color": "black", "linestyle": "--"}, ax=ax5b
    )
    ax5b.set_title("Fibrosis: AI Probability vs COL1A1 Density")
    sns.despine()
    fig5.savefig(OUT_DIR / "ai_confidence_biological_regression.png", dpi=300, bbox_inches="tight")
    plt.close(fig5)

    # ==========================================
    # 6. ECDF Plot
    # ==========================================
    print("Generating ECDF Distribution...")
    fig6, ax6 = plt.subplots(figsize=(8, 6))
    sns.ecdfplot(
        data=df, x="MMP7_density", hue="Class", 
        palette=CLASS_PALETTE, linewidth=2.5, ax=ax6
    )
    ax6.set_xlim(-1, 50) 
    ax6.set_title("Empirical Cumulative Distribution: MMP7 Matrix Output")
    sns.despine()
    fig6.savefig(OUT_DIR / "mmp7_ecdf_distribution.png", dpi=300, bbox_inches="tight")
    plt.close(fig6)

    # ==========================================
    # 6b. Squamous Score ECDF
    # ==========================================
    print("Generating Squamous Score ECDF...")
    fig6b, ax6b = plt.subplots(figsize=(8, 6))
    sns.ecdfplot(
        data=df, x="squamous_score", hue="Class",
        palette=CLASS_PALETTE, linewidth=2.5, ax=ax6b
    )
    ax6b.set_title("Empirical Cumulative Distribution: Composite Squamous Gene Score",
                   fontweight="bold")
    ax6b.set_xlabel("Squamous Score (sum density per 1k Tx)")
    sns.despine()
    fig6b.savefig(OUT_DIR / "squamous_score_ecdf.png", dpi=300, bbox_inches="tight")
    plt.close(fig6b)

    # ==========================================
    # 7. Unsupervised 10-D UMAP
    # ==========================================
    print("Generating Unsupervised UMAP Clustering...")
    X = df[density_cols].values
    X_scaled = StandardScaler().fit_transform(X)

    import warnings
    # Suppress the umap seed parallelism warning (internal to umap-learn)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        reducer = umap.UMAP(n_neighbors=15, min_dist=0.1, metric="euclidean", random_state=42)
        embedding = reducer.fit_transform(X_scaled)

    df["UMAP1"] = embedding[:, 0]
    df["UMAP2"] = embedding[:, 1]

    fig7, ax7 = plt.subplots(figsize=(10, 8))
    sns.scatterplot(
        data=df, x="UMAP1", y="UMAP2", hue="Class",
        palette=CLASS_PALETTE, s=40, alpha=0.8, edgecolor="white", linewidth=0.3, ax=ax7
    )
    ax7.set_title("UMAP: Unsupervised Clustering of Transcriptomic Space")
    ax7.legend(bbox_to_anchor=(1.02, 1), loc='upper left', title="AI Predicted Class")
    ax7.set_xticks([])
    ax7.set_yticks([])
    sns.despine(left=True, bottom=True)
    fig7.savefig(OUT_DIR / "transcriptomic_umap_clustering.png", dpi=300, bbox_inches="tight")
    plt.close(fig7)

    # ==========================================
    # 8. Donor Variability Strip
    # ==========================================
    print("Generating Donor Variability Checks...")
    fig8, ax8 = plt.subplots(figsize=(10, 6))
    sns.stripplot(
        data=df, x="Class", y="KRT5_density", hue="donor",
        dodge=True, alpha=0.7, size=4, palette="tab20", ax=ax8
    )
    sns.boxplot(
        data=df, x="Class", y="KRT5_density", color="white",
        fliersize=0, ax=ax8, width=0.5, zorder=10, boxprops=dict(alpha=0.5)
    )
    ax8.set_title("KRT5 Signal by Donor (Batch Effects Check)")
    ax8.legend(bbox_to_anchor=(1.05, 1), loc='upper left', borderaxespad=0., title="Donor")
    sns.despine(left=True)
    fig8.savefig(OUT_DIR / "donor_variability_strip.png", dpi=300, bbox_inches="tight")
    plt.close(fig8)

    print(f"\nAll Master Analytics Generated successfully in: {OUT_DIR}")

if __name__ == "__main__":
    main()
