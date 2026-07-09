#!/usr/bin/env python3
"""
BPD Molecular Validation — Comprehensive Plot Generation
=========================================================
Generates BPD equivalents of all IPF molecular validation plots:

1. convergence_all_class_heatmap.png    — Gene × Class enrichment heatmap
2. convergence_per_class_signatures.png — Boxplots of marker genes per class
3. convergence_fold_enrichment.png      — Bar chart of fold enrichment
4. convergence_statistical_significance.png — Mann-Whitney p-values
5. donor_variability_strip.png          — Per-PDL strip plots
6. multi_marker_violin_panels.png       — Violin panels per marker
7. bpd_fr_vs_ga_scatter.png             — FR% vs gestational age scatter
8. bpd_class_composition_stacked.png    — Stacked bar chart by PDL
9. registration_qc_slide1_overlay.png   — QC with H&E thumbnail underlay
10. registration_qc_slide2_overlay.png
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
BASE = Path("/Users/rajlq7/Desktop/PhD_Projects/LungMAP_Metaplasia")
MV = BASE / "outputs" / "BPD_GSE297945" / "molecular_validation"
PLOT_DIR = MV / "plots"
PLOT_DIR.mkdir(parents=True, exist_ok=True)

# ── Data ───────────────────────────────────────────────────────────────────
marker_counts = pd.read_csv(MV / "bpd_tile_marker_counts.csv")
enrichment = pd.read_csv(MV / "bpd_class_marker_enrichment.csv")
concordance = pd.read_csv(MV / "bpd_concordance_table.csv")
burden = pd.read_csv(MV / "bpd_pdl_burden_vs_dx.csv")
assignments = pd.read_csv(MV / "bpd_tile_pdl_assignments.csv")

# Merge concordance with marker counts
tile_data = concordance.merge(marker_counts, on="tile_id", how="inner", suffixes=("", "_mc"))

# ── Color palette ──────────────────────────────────────────────────────────
CLASS_COLORS = {
    "preserved_alveoli": "#2ecc71",
    "fibrotic_remodeling": "#e74c3c",
    "airway_epithelial_remodeling": "#f39c12",
    "normal_airway": "#3498db",
}
CLASS_SHORT = {
    "preserved_alveoli": "PA",
    "fibrotic_remodeling": "FR",
    "airway_epithelial_remodeling": "AER",
    "normal_airway": "NA",
}

# Marker gene groupings
MARKER_GROUPS: dict[str, list[str]] = {
    "PA":  ["AGER", "SFTPC"],
    "FR":  ["COL1A1", "COL1A2", "COL3A1", "POSTN", "FN1", "ACTA2", "FAP"],
    "AER": ["KRT5", "KRT17", "KRT14", "TP63", "MMP7"],
    "NA":  ["FOXJ1", "SCGB1A1"],
}
ALL_MARKERS = [g for grp in MARKER_GROUPS.values() for g in grp]

# Filter to usable tiles with consensus class
usable = tile_data[tile_data["usable"] == True].copy()
if "consensus_class" in usable.columns:
    usable = usable.rename(columns={"consensus_class": "pred_class"})

print(f"Total tiles with markers: {len(tile_data)}")
print(f"Usable tiles: {len(usable)}")
print(f"Classes: {usable['pred_class'].value_counts().to_dict()}")

# ═══════════════════════════════════════════════════════════════════════════
# PLOT 1: Gene × Class Enrichment Heatmap
# ═══════════════════════════════════════════════════════════════════════════
print("\n[1/10] Generating enrichment heatmap...")

# Build matrix from enrichment CSV
classes_order = ["preserved_alveoli", "fibrotic_remodeling", "airway_epithelial_remodeling", "normal_airway"]
genes_in_data = [g for g in ALL_MARKERS if g in enrichment["gene"].values]

heatmap_matrix = np.zeros((len(genes_in_data), len(classes_order)))
for i, gene in enumerate(genes_in_data):
    for j, cls in enumerate(classes_order):
        row = enrichment[(enrichment["gene"] == gene) & (enrichment["predicted_class"] == cls)]
        if len(row) > 0:
            heatmap_matrix[i, j] = row["enrichment_ratio"].values[0]

fig, ax = plt.subplots(figsize=(8, 10))
im = ax.imshow(heatmap_matrix, cmap="RdYlGn", aspect="auto", vmin=0.5, vmax=2.5)
ax.set_xticks(range(len(classes_order)))
ax.set_xticklabels([CLASS_SHORT[c] for c in classes_order], fontsize=12, fontweight="bold")
ax.set_yticks(range(len(genes_in_data)))
ax.set_yticklabels(genes_in_data, fontsize=10)
for i in range(len(genes_in_data)):
    for j in range(len(classes_order)):
        val = heatmap_matrix[i, j]
        color = "white" if val > 2.0 or val < 0.7 else "black"
        ax.text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=9, color=color, fontweight="bold")
plt.colorbar(im, ax=ax, label="Enrichment Ratio", shrink=0.6)

# Add class-ownership brackets
for j, cls in enumerate(classes_order):
    short = CLASS_SHORT[cls]
    own_genes = MARKER_GROUPS.get(short, [])
    for i, gene in enumerate(genes_in_data):
        if gene in own_genes:
            rect = plt.Rectangle((j - 0.45, i - 0.45), 0.9, 0.9, linewidth=2,
                                  edgecolor=CLASS_COLORS[cls], facecolor="none")
            ax.add_patch(rect)

ax.set_title("BPD: Marker Gene Enrichment by Predicted Class\n(bordered = expected marker for that class)", fontsize=13, fontweight="bold")
plt.tight_layout()
plt.savefig(PLOT_DIR / "convergence_all_class_heatmap.png", dpi=150)
plt.close()
print("  → convergence_all_class_heatmap.png")


# ═══════════════════════════════════════════════════════════════════════════
# PLOT 2: Per-Class Marker Boxplots
# ═══════════════════════════════════════════════════════════════════════════
print("[2/10] Generating per-class signature boxplots...")

fig, axes = plt.subplots(2, 2, figsize=(16, 12))
for idx, (short, cls) in enumerate([(s, c) for c, s in CLASS_SHORT.items()]):
    ax = axes[idx // 2, idx % 2]
    markers = MARKER_GROUPS.get(short, [])
    markers = [m for m in markers if m in usable.columns]
    if not markers:
        ax.set_title(f"{short}: No markers in data")
        continue

    data_own = []
    data_other = []
    for m in markers:
        own = usable.loc[usable["pred_class"] == cls, m].dropna()
        other = usable.loc[usable["pred_class"] != cls, m].dropna()
        data_own.append(own.values)
        data_other.append(other.values)

    positions_own = np.arange(len(markers)) * 2
    positions_other = positions_own + 0.6

    bp1 = ax.boxplot(data_own, positions=positions_own, widths=0.5, patch_artist=True,
                     showfliers=False, medianprops=dict(color="black", linewidth=2))
    bp2 = ax.boxplot(data_other, positions=positions_other, widths=0.5, patch_artist=True,
                     showfliers=False, medianprops=dict(color="black", linewidth=2))

    for patch in bp1["boxes"]:
        patch.set_facecolor(CLASS_COLORS[cls])
        patch.set_alpha(0.8)
    for patch in bp2["boxes"]:
        patch.set_facecolor("#bdc3c7")
        patch.set_alpha(0.6)

    ax.set_xticks(positions_own + 0.3)
    ax.set_xticklabels(markers, fontsize=11, fontweight="bold")
    ax.set_ylabel("Transcript Count", fontsize=11)
    ax.set_title(f"{short} Signature Markers", fontsize=13, fontweight="bold",
                 color=CLASS_COLORS[cls])
    ax.legend([bp1["boxes"][0], bp2["boxes"][0]],
              [f"In {short} tiles", f"In other tiles"], fontsize=10, loc="upper right")

plt.suptitle("BPD: Per-Class Marker Gene Expression\n(colored = tiles predicted as that class, gray = all other tiles)",
             fontsize=14, fontweight="bold", y=1.01)
plt.tight_layout()
plt.savefig(PLOT_DIR / "convergence_per_class_signatures.png", dpi=150, bbox_inches="tight")
plt.close()
print("  → convergence_per_class_signatures.png")


# ═══════════════════════════════════════════════════════════════════════════
# PLOT 3: Fold Enrichment Bar Chart
# ═══════════════════════════════════════════════════════════════════════════
print("[3/10] Generating fold enrichment bar chart...")

own_markers = enrichment[enrichment["is_own_marker"] == True].copy()
own_markers["short_class"] = own_markers["predicted_class"].map(CLASS_SHORT)
own_markers["color"] = own_markers["predicted_class"].map(CLASS_COLORS)

fig, ax = plt.subplots(figsize=(14, 6))
labels = [f"{r['gene']} ({r['short_class']})" for _, r in own_markers.iterrows()]
bars = ax.bar(range(len(own_markers)), own_markers["enrichment_ratio"],
              color=own_markers["color"].values, edgecolor="white", linewidth=0.5)
ax.axhline(y=1.0, color="black", linestyle="--", linewidth=1, alpha=0.5, label="No enrichment")
ax.axhline(y=1.5, color="green", linestyle=":", linewidth=1, alpha=0.5, label="Enrichment threshold (1.5×)")
ax.set_xticks(range(len(labels)))
ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=10)
ax.set_ylabel("Fold Enrichment (class / other)", fontsize=12)
ax.set_title("BPD: Marker Gene Fold Enrichment\n(each gene tested in its expected class)",
             fontsize=13, fontweight="bold")
ax.legend(fontsize=10)

for i, (_, r) in enumerate(own_markers.iterrows()):
    ax.text(i, r["enrichment_ratio"] + 0.03, f"{r['enrichment_ratio']:.2f}",
            ha="center", va="bottom", fontsize=9, fontweight="bold")

plt.tight_layout()
plt.savefig(PLOT_DIR / "convergence_fold_enrichment.png", dpi=150)
plt.close()
print("  → convergence_fold_enrichment.png")


# ═══════════════════════════════════════════════════════════════════════════
# PLOT 4: Statistical Significance (Mann-Whitney U)
# ═══════════════════════════════════════════════════════════════════════════
print("[4/10] Generating statistical significance plot...")

sig_results = []
for short, cls in [(s, c) for c, s in CLASS_SHORT.items()]:
    markers = MARKER_GROUPS.get(short, [])
    for gene in markers:
        if gene not in usable.columns:
            continue
        own = usable.loc[usable["pred_class"] == cls, gene].dropna()
        other = usable.loc[usable["pred_class"] != cls, gene].dropna()
        if len(own) > 5 and len(other) > 5:
            stat, pval = stats.mannwhitneyu(own, other, alternative="greater")
            sig_results.append({
                "gene": gene, "class": short, "full_class": cls,
                "p_value": pval, "neg_log10_p": -np.log10(max(pval, 1e-300)),
                "median_own": own.median(), "median_other": other.median(),
            })

sig_df = pd.DataFrame(sig_results)
sig_df = sig_df.sort_values("neg_log10_p", ascending=True)

fig, ax = plt.subplots(figsize=(10, max(6, len(sig_df) * 0.4)))
colors = [CLASS_COLORS[r["full_class"]] for _, r in sig_df.iterrows()]
bars = ax.barh(range(len(sig_df)), sig_df["neg_log10_p"], color=colors, edgecolor="white")
ax.set_yticks(range(len(sig_df)))
ax.set_yticklabels([f"{r['gene']} ({r['class']})" for _, r in sig_df.iterrows()], fontsize=10)
ax.axvline(x=-np.log10(0.05), color="red", linestyle="--", linewidth=1.5, label="p=0.05")
ax.axvline(x=-np.log10(0.01), color="darkred", linestyle=":", linewidth=1.5, label="p=0.01")
ax.set_xlabel("-log10(p-value)", fontsize=12)
ax.set_title("BPD: Mann-Whitney U Test\n(marker enrichment in predicted class vs. rest)",
             fontsize=13, fontweight="bold")
ax.legend(fontsize=10)
plt.tight_layout()
plt.savefig(PLOT_DIR / "convergence_statistical_significance.png", dpi=150)
plt.close()
print("  → convergence_statistical_significance.png")


# ═══════════════════════════════════════════════════════════════════════════
# PLOT 5: Per-PDL Donor Variability Strip Plot
# ═══════════════════════════════════════════════════════════════════════════
print("[5/10] Generating per-PDL donor strip plot...")

# Merge usable tiles with PDL assignment
pdl_tiles = usable.merge(
    assignments[["tile_id", "pdl_id"]].rename(columns={"pdl_id": "pdl"}),
    on="tile_id", how="left"
)
pdl_tiles = pdl_tiles[pdl_tiles["pdl"].notna() & (pdl_tiles["pdl"] != "unassigned")]

# Sort PDLs by GA
ga_order = burden.sort_values("gestational_age_weeks")["pdl_id"].tolist()
pdl_tiles["pdl"] = pd.Categorical(pdl_tiles["pdl"], categories=ga_order, ordered=True)

key_markers = ["KRT5", "KRT17", "COL1A1", "SFTPC", "FOXJ1", "POSTN"]
key_markers = [m for m in key_markers if m in pdl_tiles.columns]

fig, axes = plt.subplots(len(key_markers), 1, figsize=(14, 3 * len(key_markers)), sharex=True)
if len(key_markers) == 1:
    axes = [axes]

for ax, gene in zip(axes, key_markers):
    for i, pdl in enumerate(ga_order):
        subset = pdl_tiles[pdl_tiles["pdl"] == pdl]
        if len(subset) == 0:
            continue
        vals = subset[gene].values
        jitter = np.random.normal(0, 0.15, size=len(vals))
        # Color by predicted class
        for _, row in subset.iterrows():
            c = CLASS_COLORS.get(row["pred_class"], "gray")
            ax.scatter(i + jitter[0], row[gene], c=c, s=8, alpha=0.4, edgecolors="none")
            jitter = jitter[1:] if len(jitter) > 1 else jitter

        # Median bar
        med = np.median(vals)
        ax.plot([i - 0.3, i + 0.3], [med, med], color="black", linewidth=2)

    ax.set_ylabel(gene, fontsize=12, fontweight="bold")
    ax.set_ylim(bottom=0)

axes[-1].set_xticks(range(len(ga_order)))
ga_labels = []
for pdl in ga_order:
    row = burden[burden["pdl_id"] == pdl]
    if len(row) > 0:
        ga = row["gestational_age_weeks"].values[0]
        ga_labels.append(f"{pdl}\n({ga}wk)")
    else:
        ga_labels.append(pdl)
axes[-1].set_xticklabels(ga_labels, fontsize=9, rotation=0)

# Legend
handles = [mpatches.Patch(color=c, label=CLASS_SHORT[cls]) for cls, c in CLASS_COLORS.items()]
axes[0].legend(handles=handles, loc="upper right", fontsize=9, ncol=4)
plt.suptitle("BPD: Per-PDL Marker Gene Distribution\n(sorted by gestational age, colored by predicted class)",
             fontsize=14, fontweight="bold", y=1.01)
plt.tight_layout()
plt.savefig(PLOT_DIR / "donor_variability_strip.png", dpi=150, bbox_inches="tight")
plt.close()
print("  → donor_variability_strip.png")


# ═══════════════════════════════════════════════════════════════════════════
# PLOT 6: Multi-Marker Violin Panels
# ═══════════════════════════════════════════════════════════════════════════
print("[6/10] Generating multi-marker violin panels...")

fig, axes = plt.subplots(3, 4, figsize=(20, 12))
plot_genes = [g for g in ALL_MARKERS if g in usable.columns][:12]

for idx, gene in enumerate(plot_genes):
    ax = axes[idx // 4, idx % 4]
    data_by_class = []
    labels_by_class = []
    colors_list = []
    for cls in classes_order:
        vals = usable.loc[usable["pred_class"] == cls, gene].dropna()
        if len(vals) > 0:
            data_by_class.append(vals.values)
            labels_by_class.append(CLASS_SHORT[cls])
            colors_list.append(CLASS_COLORS[cls])

    if data_by_class:
        parts = ax.violinplot(data_by_class, positions=range(len(data_by_class)),
                              showmeans=True, showmedians=True, showextrema=False)
        for i, pc in enumerate(parts["bodies"]):
            pc.set_facecolor(colors_list[i])
            pc.set_alpha(0.7)
        parts["cmeans"].set_color("black")
        parts["cmedians"].set_color("red")
        ax.set_xticks(range(len(labels_by_class)))
        ax.set_xticklabels(labels_by_class, fontsize=10, fontweight="bold")

    ax.set_title(gene, fontsize=12, fontweight="bold")
    ax.set_ylabel("Count")

# Remove empty subplots
for idx in range(len(plot_genes), 12):
    axes[idx // 4, idx % 4].set_visible(False)

plt.suptitle("BPD: Marker Gene Distributions by Predicted Class",
             fontsize=14, fontweight="bold", y=1.01)
plt.tight_layout()
plt.savefig(PLOT_DIR / "multi_marker_violin_panels.png", dpi=150, bbox_inches="tight")
plt.close()
print("  → multi_marker_violin_panels.png")


# ═══════════════════════════════════════════════════════════════════════════
# PLOT 7: FR% vs Gestational Age Scatter
# ═══════════════════════════════════════════════════════════════════════════
print("[7/10] Generating FR% vs gestational age scatter...")

fig, axes = plt.subplots(1, 3, figsize=(18, 5))

# Panel 1: FR% vs GA
scored = burden[burden["dx_score"].notna()].copy()
all_burden = burden.copy()

ax = axes[0]
ax.scatter(all_burden["gestational_age_weeks"], all_burden["fibrotic_remodeling_pct"],
           c="#e74c3c", s=80, edgecolors="black", linewidth=0.5, zorder=5)
for _, r in all_burden.iterrows():
    ax.annotate(r["pdl_id"].replace("PDL", ""), (r["gestational_age_weeks"], r["fibrotic_remodeling_pct"]),
                fontsize=7, ha="center", va="bottom", xytext=(0, 5), textcoords="offset points")
if len(scored) > 2:
    r_val, p_val = stats.pearsonr(scored["gestational_age_weeks"], scored["fibrotic_remodeling_pct"])
    z = np.polyfit(scored["gestational_age_weeks"], scored["fibrotic_remodeling_pct"], 1)
    x_line = np.linspace(scored["gestational_age_weeks"].min(), scored["gestational_age_weeks"].max(), 50)
    ax.plot(x_line, np.polyval(z, x_line), "r--", linewidth=2, alpha=0.7)
    ax.text(0.05, 0.95, f"r={r_val:.3f}\np={p_val:.4f}", transform=ax.transAxes,
            fontsize=11, verticalalignment="top", fontweight="bold",
            bbox=dict(boxstyle="round", facecolor="wheat", alpha=0.8))
ax.set_xlabel("Gestational Age (weeks)", fontsize=12)
ax.set_ylabel("FR%", fontsize=12)
ax.set_title("FR% vs Gestational Age", fontsize=13, fontweight="bold")

# Panel 2: FR% vs DX
ax = axes[1]
jittered_dx = scored["dx_score"] + np.random.normal(0, 0.08, len(scored))
ax.scatter(jittered_dx, scored["fibrotic_remodeling_pct"],
           c="#e74c3c", s=80, edgecolors="black", linewidth=0.5, zorder=5)
for _, r in scored.iterrows():
    ax.annotate(r["pdl_id"].replace("PDL", ""), (r["dx_score"], r["fibrotic_remodeling_pct"]),
                fontsize=7, ha="center", va="bottom", xytext=(0, 5), textcoords="offset points")
if len(scored) > 2:
    r_val, p_val = stats.pearsonr(scored["dx_score"], scored["fibrotic_remodeling_pct"])
    ax.text(0.05, 0.95, f"r={r_val:.3f}\np={p_val:.4f}", transform=ax.transAxes,
            fontsize=11, verticalalignment="top", fontweight="bold",
            bbox=dict(boxstyle="round", facecolor="wheat", alpha=0.8))
ax.set_xlabel("Disease Score (DX)", fontsize=12)
ax.set_ylabel("FR%", fontsize=12)
ax.set_title("FR% vs Disease Severity", fontsize=13, fontweight="bold")

# Panel 3: PA% vs DX
ax = axes[2]
ax.scatter(jittered_dx, scored["preserved_alveoli_pct"],
           c="#2ecc71", s=80, edgecolors="black", linewidth=0.5, zorder=5)
for _, r in scored.iterrows():
    ax.annotate(r["pdl_id"].replace("PDL", ""), (r["dx_score"], r["preserved_alveoli_pct"]),
                fontsize=7, ha="center", va="bottom", xytext=(0, 5), textcoords="offset points")
if len(scored) > 2:
    r_val, p_val = stats.pearsonr(scored["dx_score"], scored["preserved_alveoli_pct"])
    ax.text(0.05, 0.95, f"r={r_val:.3f}\np={p_val:.4f}", transform=ax.transAxes,
            fontsize=11, verticalalignment="top", fontweight="bold",
            bbox=dict(boxstyle="round", facecolor="wheat", alpha=0.8))
ax.set_xlabel("Disease Score (DX)", fontsize=12)
ax.set_ylabel("PA%", fontsize=12)
ax.set_title("PA% vs Disease Severity", fontsize=13, fontweight="bold")

plt.suptitle("BPD: Clinical Correlation — FR Tracks Maturity, Not Disease",
             fontsize=14, fontweight="bold")
plt.tight_layout()
plt.savefig(PLOT_DIR / "bpd_clinical_correlations.png", dpi=150)
plt.close()
print("  → bpd_clinical_correlations.png")


# ═══════════════════════════════════════════════════════════════════════════
# PLOT 8: Stacked Bar Chart by PDL (sorted by GA)
# ═══════════════════════════════════════════════════════════════════════════
print("[8/10] Generating stacked bar chart by PDL...")

burden_sorted = burden.sort_values("gestational_age_weeks")

fig, ax = plt.subplots(figsize=(16, 6))
x = range(len(burden_sorted))
bottom = np.zeros(len(burden_sorted))

for cls, short in [("preserved_alveoli", "PA"), ("fibrotic_remodeling", "FR"),
                   ("airway_epithelial_remodeling", "AER"), ("normal_airway", "NA")]:
    col = f"{cls}_pct"
    vals = burden_sorted[col].values
    ax.bar(x, vals, bottom=bottom, color=CLASS_COLORS[cls], label=short, edgecolor="white", linewidth=0.5)
    # Add percentage labels for large segments
    for i, v in enumerate(vals):
        if v > 8:
            ax.text(i, bottom[i] + v / 2, f"{v:.0f}%", ha="center", va="center",
                    fontsize=8, fontweight="bold", color="white")
    bottom += vals

labels = []
for _, r in burden_sorted.iterrows():
    ga = r["gestational_age_weeks"]
    dx = r["dx_score"]
    dx_str = f"DX={int(dx)}" if pd.notna(dx) else ""
    special = ""
    if pd.notna(r.get("special_case", None)) and r["special_case"]:
        special = f"\n{r['special_case']}"
    labels.append(f"{r['pdl_id']}\n{ga}wk {dx_str}{special}")

ax.set_xticks(x)
ax.set_xticklabels(labels, fontsize=8, rotation=0, ha="center")
ax.set_ylabel("Class Composition (%)", fontsize=12)
ax.set_title("BPD: Tile Classification by PDL (sorted by gestational age)\nFR increases with maturity — detects thick septa, not fibrosis",
             fontsize=13, fontweight="bold")
ax.legend(loc="upper left", fontsize=10, ncol=4)
ax.set_ylim(0, 105)
plt.tight_layout()
plt.savefig(PLOT_DIR / "bpd_class_composition_stacked.png", dpi=150)
plt.close()
print("  → bpd_class_composition_stacked.png")


# ═══════════════════════════════════════════════════════════════════════════
# PLOT 9 & 10: Registration QC with H&E Thumbnail Underlay
# ═══════════════════════════════════════════════════════════════════════════
print("[9-10/10] Generating registration QC with H&E underlay...")

SVS_DIR = BASE / "data" / "GSE297945"
svs_files = {
    "slide1": list(SVS_DIR.glob("*B1*.svs")) + list(SVS_DIR.glob("*B1*.SVS")),
    "slide2": list(SVS_DIR.glob("*A1*.svs")) + list(SVS_DIR.glob("*A1*.SVS")),
}

try:
    import tifffile

    for slide_key in ["slide1", "slide2"]:
        svs_list = svs_files[slide_key]
        if not svs_list:
            print(f"  ⚠️ No SVS found for {slide_key}, skipping overlay")
            continue

        svs_path = svs_list[0]
        print(f"  Loading thumbnail from {svs_path.name}...")

        # Get lowest resolution page (thumbnail)
        with tifffile.TiffFile(str(svs_path)) as tif:
            # Use the smallest page as thumbnail
            pages = tif.pages
            # Find the smallest page that's still reasonable
            best_page = None
            best_area = float("inf")
            for p in pages:
                area = p.shape[0] * p.shape[1]
                if 500_000 < area < 50_000_000:  # Between 500x1000 and ~7000x7000
                    if area < best_area:
                        best_area = area
                        best_page = p
            if best_page is None:
                # Fallback: use last page
                best_page = pages[-1]

            thumb = best_page.asarray()
            full_h, full_w = pages[0].shape[:2]
            thumb_h, thumb_w = thumb.shape[:2]
            scale_x = thumb_w / full_w
            scale_y = thumb_h / full_h

        # Get tiles for this slide
        slide_tiles = assignments[assignments["slide"] == slide_key].copy()

        fig, ax = plt.subplots(figsize=(14, 10))
        ax.imshow(thumb, extent=[0, full_w, full_h, 0])

        # Color tiles by PDL assignment
        pdl_ids = slide_tiles["pdl_id"].unique()
        pdl_colors = {}
        cmap = plt.cm.get_cmap("tab20", len(pdl_ids))
        for i, pdl in enumerate(sorted(pdl_ids)):
            pdl_colors[pdl] = cmap(i) if pdl != "unassigned" else (0.7, 0.7, 0.7, 0.3)

        for pdl in sorted(pdl_ids):
            subset = slide_tiles[slide_tiles["pdl_id"] == pdl]
            # Extract x, y from tile_id
            xs, ys = [], []
            for tid in subset["tile_id"]:
                parts = tid.split("_")
                try:
                    x, y = int(parts[-2]), int(parts[-1])
                    xs.append(x)
                    ys.append(y)
                except (ValueError, IndexError):
                    continue
            if xs:
                alpha = 0.3 if pdl == "unassigned" else 0.7
                size = 15 if pdl == "unassigned" else 30
                label = f"{pdl} ({len(xs)})" if pdl != "unassigned" else f"unassigned ({len(xs)})"
                ax.scatter(xs, ys, c=[pdl_colors[pdl]], s=size, alpha=alpha,
                           edgecolors="none", label=label)

        ax.set_title(f"BPD {slide_key} — Tile-to-PDL Registration on H&E",
                     fontsize=14, fontweight="bold")
        ax.set_xlabel("SVS X (pixels)")
        ax.set_ylabel("SVS Y (pixels)")
        ax.legend(fontsize=7, loc="upper right", ncol=3, markerscale=2)
        plt.tight_layout()
        plt.savefig(PLOT_DIR / f"registration_qc_{slide_key}_overlay.png", dpi=150)
        plt.close()
        print(f"  → registration_qc_{slide_key}_overlay.png")

except ImportError:
    print("  ⚠️ tifffile not available — skipping H&E overlay plots")
except Exception as e:
    print(f"  ⚠️ Error generating overlays: {e}")


# ═══════════════════════════════════════════════════════════════════════════
# PLOT EXTRA: Radar/Spider Chart per Class
# ═══════════════════════════════════════════════════════════════════════════
print("[BONUS] Generating radar chart...")

radar_genes = [g for g in ALL_MARKERS if g in enrichment["gene"].values][:12]
angles = np.linspace(0, 2 * np.pi, len(radar_genes), endpoint=False).tolist()
angles += angles[:1]

fig, ax = plt.subplots(figsize=(10, 10), subplot_kw=dict(polar=True))
for cls in classes_order:
    values = []
    for gene in radar_genes:
        row = enrichment[(enrichment["gene"] == gene) & (enrichment["predicted_class"] == cls)]
        values.append(row["enrichment_ratio"].values[0] if len(row) > 0 else 1.0)
    values += values[:1]
    ax.plot(angles, values, "o-", linewidth=2, label=CLASS_SHORT[cls],
            color=CLASS_COLORS[cls], alpha=0.8)
    ax.fill(angles, values, alpha=0.1, color=CLASS_COLORS[cls])

ax.set_xticks(angles[:-1])
ax.set_xticklabels(radar_genes, fontsize=9)
ax.set_ylim(0, max(2.5, enrichment["enrichment_ratio"].max() * 1.1))
ax.set_title("BPD: Class-Specific Enrichment Profiles", fontsize=13, fontweight="bold", pad=20)
ax.legend(loc="upper right", bbox_to_anchor=(1.3, 1.1), fontsize=10)
plt.tight_layout()
plt.savefig(PLOT_DIR / "convergence_all_class_radar.png", dpi=150, bbox_inches="tight")
plt.close()
print("  → convergence_all_class_radar.png")


print(f"\n✅ All plots saved to: {PLOT_DIR}")
print(f"   Total files: {len(list(PLOT_DIR.glob('*.png')))}")
