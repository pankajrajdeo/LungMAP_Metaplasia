#!/usr/bin/env python3
"""BPD Molecular Validation (bpd-tiles mode)

After tile-to-PDL registration, this script validates the IPF-trained
classifier predictions on BPD tissue by computing per-tile marker gene
enrichment from Xenium transcript data.

For each tile assigned to a PDL:
  1. Load the corresponding Xenium transcript CSV
  2. Map transcript coordinates into SVS pixel space
  3. Count marker transcripts falling inside each tile footprint
  4. Compare marker densities across predicted classes
  5. Correlate per-PDL tile burden with clinical dx_score

Usage:
    python src/bpd_molecular_validation.py

Outputs (under outputs/BPD_GSE297945/molecular_validation/):
    bpd_tile_marker_counts.csv        — per-tile marker transcript counts
    bpd_class_marker_enrichment.csv   — per-class marker density summary
    bpd_concordance_table.csv         — 3-model concordance for assigned tiles
    bpd_pdl_burden_vs_dx.csv          — per-PDL tile burden vs dx_score
    plots/                            — QC and result figures
"""
from __future__ import annotations

import argparse
import gzip
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# ---------------------------------------------------------------------------
# Marker panels (matching IPF validation)
# ---------------------------------------------------------------------------
MARKERS_BY_CLASS: dict[str, list[str]] = {
    "airway_epithelial_remodeling": [
        "KRT5", "KRT17", "KRT14", "KRT6A", "TP63",
        "MMP7", "MUC5B", "MUC5AC", "EREG", "S100A9",
    ],
    "fibrotic_remodeling": [
        "COL1A1", "COL1A2", "COL3A1", "FN1", "POSTN",
        "CTHRC1", "FAP", "ACTA2", "PDGFRA", "PDGFRB", "CTNNB1",
    ],
    "preserved_alveoli": ["AGER", "SFTPC"],
    "normal_airway": [
        "FOXJ1", "SCGB1A1", "MUC5AC", "MUC5B", "KRT8", "KRT18",
    ],
}
ALL_MARKERS = sorted(set(g for gs in MARKERS_BY_CLASS.values() for g in gs))


def load_transcripts_for_pdl(
    pdl: str, slide: str, transcript_dir: Path, mpp: float,
    offset_x: float, offset_y: float,
) -> pd.DataFrame | None:
    """Load Xenium transcripts for a PDL-slide pair and convert to SVS pixel space."""
    slide_num = slide.replace("slide", "")
    pattern = f"*_{pdl}_slide{slide_num}_transcripts.csv.gz"
    matches = list(transcript_dir.glob(pattern))
    if not matches:
        return None

    # Read only marker genes (much faster than reading all ~10M transcripts)
    rows = []
    with gzip.open(matches[0], "rt") as f:
        header = f.readline().strip().split(",")
        xi = header.index('"x_location"')
        yi = header.index('"y_location"')
        fi = header.index('"feature_name"')
        qi = header.index('"qv"')
        for line in f:
            parts = line.strip().split(",")
            gene = parts[fi].strip('"')
            if gene not in ALL_MARKERS:
                continue
            qv = float(parts[qi])
            if qv < 20:
                continue
            xen_x = float(parts[xi])
            xen_y = float(parts[yi])
            # Transform: svs_x = xen_y/mpp + offset_x, svs_y = xen_x/mpp + offset_y
            svs_x = xen_y / mpp + offset_x
            svs_y = xen_x / mpp + offset_y
            rows.append({"gene": gene, "svs_x": svs_x, "svs_y": svs_y})

    if not rows:
        return None
    return pd.DataFrame(rows)


def count_markers_per_tile(
    tile_df: pd.DataFrame,
    tx_df: pd.DataFrame,
    tile_size: int = 448,
) -> pd.DataFrame:
    """Count marker transcripts inside each tile footprint."""
    records = []
    tx_x = tx_df["svs_x"].values
    tx_y = tx_df["svs_y"].values
    tx_gene = tx_df["gene"].values

    for _, tile in tile_df.iterrows():
        x0, y0 = tile["x"], tile["y"]
        x1, y1 = x0 + tile_size, y0 + tile_size

        # Find transcripts inside this tile
        mask = (tx_x >= x0) & (tx_x < x1) & (tx_y >= y0) & (tx_y < y1)
        tile_tx = tx_gene[mask]

        # Count per gene
        gene_counts = defaultdict(int)
        for g in tile_tx:
            gene_counts[g] += 1

        rec = {"tile_id": tile["tile_id"], "total_marker_tx": len(tile_tx)}
        for gene in ALL_MARKERS:
            rec[gene] = gene_counts.get(gene, 0)
        records.append(rec)

    return pd.DataFrame(records)


def build_concordance_table(
    tile_assignments: pd.DataFrame,
    prediction_dir: Path,
) -> pd.DataFrame:
    """Build 3-model concordance for assigned BPD tiles."""
    models = {
        "genbio_pathfm": "genbio_pathfm",
        "hoptimus_1": "hoptimus_1",
        "virchow2": "virchow2",
    }

    preds = {}
    for model_key, model_dir in models.items():
        pred_file = prediction_dir / model_dir / "all_tile_predictions.csv"
        if pred_file.exists():
            df = pd.read_csv(pred_file)
            preds[model_key] = df

    if len(preds) < 3:
        print(f"  WARNING: Only {len(preds)}/3 prediction files found")
        return pd.DataFrame()

    # Merge predictions
    assigned_ids = set(tile_assignments[tile_assignments["status"] == "assigned"]["tile_id"])
    concordance_rows = []

    for model_key, df in preds.items():
        # Determine column names (varies by pipeline version)
        class_col = "pred_class" if "pred_class" in df.columns else "predicted_class"
        prob_col = "max_prob" if "max_prob" in df.columns else "confidence"
        for _, row in df.iterrows():
            tile_id = row.get("tile_id", row.get("tile", ""))
            if tile_id in assigned_ids:
                concordance_rows.append({
                    "tile_id": tile_id,
                    "model": model_key,
                    "predicted_class": row[class_col],
                    "max_prob": row[prob_col],
                })

    if not concordance_rows:
        return pd.DataFrame()

    conc_df = pd.DataFrame(concordance_rows)

    # Pivot to get one row per tile with all 3 model predictions
    pivot_rows = []
    for tile_id in sorted(assigned_ids):
        tile_preds = conc_df[conc_df["tile_id"] == tile_id]
        if len(tile_preds) < 3:
            continue
        row = {"tile_id": tile_id}
        classes = []
        probs = []
        for _, p in tile_preds.iterrows():
            m = p["model"]
            row[f"{m}_class"] = p["predicted_class"]
            row[f"{m}_prob"] = p["max_prob"]
            classes.append(p["predicted_class"])
            probs.append(p["max_prob"])

        # Determine consensus via majority vote (>= 2/3)
        vote_counts = Counter(classes)
        top_class, top_count = vote_counts.most_common(1)[0]

        if top_count == 3:
            row["vote_type"] = "unanimous"       # 3/3 agree
            row["consensus_class"] = top_class
        elif top_count == 2:
            row["vote_type"] = "majority"         # 2/3 agree
            row["consensus_class"] = top_class
        else:
            row["vote_type"] = "no_majority"      # all 3 disagree
            row["consensus_class"] = "ambiguous"

        row["concordant"] = top_count == 3  # backward compat
        row["usable"] = top_count >= 2      # 2/3 majority threshold
        row["n_agreeing"] = top_count
        row["mean_prob"] = np.mean(probs)
        pivot_rows.append(row)

    return pd.DataFrame(pivot_rows)


def main() -> None:
    parser = argparse.ArgumentParser(description="BPD Molecular Validation")
    parser.add_argument("--tile-meta", default="outputs/BPD_GSE297945/whole_tma_inference/tiles/metadata.csv")
    parser.add_argument("--assignments", default="outputs/BPD_GSE297945/molecular_validation/bpd_tile_pdl_assignments.csv")
    parser.add_argument("--transforms", default="outputs/BPD_GSE297945/molecular_validation/bpd_xenium_to_svs_transforms.json")
    parser.add_argument("--prediction-dir", default="outputs/BPD_GSE297945/whole_tma_inference/predictions")
    parser.add_argument("--metadata", default="outputs/BPD_GSE297945/molecular_validation/bpd_pdl_metadata.csv")
    parser.add_argument("--transcript-dir", default="data/GSE297945/molecular_validation/transcripts")
    parser.add_argument("--out-dir", default="outputs/BPD_GSE297945/molecular_validation")
    args = parser.parse_args()

    out_dir = Path(args.out_dir)
    plot_dir = out_dir / "plots"
    plot_dir.mkdir(parents=True, exist_ok=True)

    # Load data
    print("Loading data...")
    tiles = pd.read_csv(args.tile_meta)
    assignments = pd.read_csv(args.assignments)
    with open(args.transforms) as f:
        transforms = json.load(f)
    pdl_meta = pd.read_csv(args.metadata)
    mpp = tiles["native_mpp"].iloc[0]

    # Filter to assigned tiles only
    assigned = assignments[assignments["status"] == "assigned"].copy()
    # Drop old pdl_id from tiles metadata (all "unassigned") to avoid collision
    tiles_clean = tiles.drop(columns=["pdl_id", "assignment_status"], errors="ignore").copy()
    assigned_tiles = tiles_clean[tiles_clean["tile_id"].isin(assigned["tile_id"])].copy()
    assigned_tiles = assigned_tiles.merge(
        assigned[["tile_id", "pdl_id", "slide"]].rename(columns={"slide": "assign_slide"}),
        on="tile_id", how="left",
    )

    print(f"  {len(assigned_tiles)} assigned tiles across {assigned_tiles.pdl_id.nunique()} PDLs")

    # ---------------------------------------------------------------
    # Step 1: Build concordance table
    # ---------------------------------------------------------------
    print("\nBuilding 3-model concordance table...")
    concordance = build_concordance_table(assigned, Path(args.prediction_dir))
    if not concordance.empty:
        conc_out = out_dir / "bpd_concordance_table.csv"
        concordance.to_csv(conc_out, index=False)
        print(f"  Saved: {conc_out} ({len(concordance)} tiles)")

        n_unanimous = (concordance["vote_type"] == "unanimous").sum()
        n_majority = (concordance["vote_type"] == "majority").sum()
        n_none = (concordance["vote_type"] == "no_majority").sum()
        n_usable = concordance["usable"].sum()
        print(f"  Unanimous (3/3): {n_unanimous} ({n_unanimous/len(concordance)*100:.1f}%)")
        print(f"  Majority  (2/3): {n_majority} ({n_majority/len(concordance)*100:.1f}%)")
        print(f"  No majority:     {n_none} ({n_none/len(concordance)*100:.1f}%)")
        print(f"  TOTAL USABLE:    {n_usable}/{len(concordance)} ({n_usable/len(concordance)*100:.1f}%)")
        print("\n  Class distribution (usable tiles, >= 2/3 majority):")
        usable_classes = concordance[concordance["usable"]]["consensus_class"].value_counts()
        for cls, n in usable_classes.items():
            print(f"    {cls}: {n}")

    # ---------------------------------------------------------------
    # Step 2: Count markers per tile
    # ---------------------------------------------------------------
    print("\nCounting marker transcripts per tile...")
    all_counts = []

    for slide in ["slide1", "slide2"]:
        slide_tiles = assigned_tiles[assigned_tiles["assign_slide"] == slide]
        if slide_tiles.empty:
            continue

        tx = transforms[slide]
        ox, oy = tx["offset_x_px"], tx["offset_y_px"]

        for pdl in sorted(slide_tiles["pdl_id"].unique()):
            pdl_tiles = slide_tiles[slide_tiles["pdl_id"] == pdl]
            print(f"  {pdl} {slide}: {len(pdl_tiles)} tiles...", end=" ")

            tx_df = load_transcripts_for_pdl(
                pdl, slide, Path(args.transcript_dir), mpp, ox, oy
            )
            if tx_df is None:
                print("NO TRANSCRIPTS")
                continue

            counts = count_markers_per_tile(pdl_tiles, tx_df)
            counts["pdl_id"] = pdl
            counts["slide"] = slide
            all_counts.append(counts)
            total_tx = counts["total_marker_tx"].sum()
            print(f"{total_tx} marker transcripts")

    if not all_counts:
        print("ERROR: No marker counts computed!")
        sys.exit(1)

    marker_counts = pd.concat(all_counts, ignore_index=True)
    counts_out = out_dir / "bpd_tile_marker_counts.csv"
    marker_counts.to_csv(counts_out, index=False)
    print(f"\n  Saved: {counts_out} ({len(marker_counts)} tiles)")

    # ---------------------------------------------------------------
    # Step 3: Merge with predictions and compute class enrichment
    # ---------------------------------------------------------------
    print("\nComputing per-class marker enrichment...")
    if not concordance.empty:
        # Merge marker counts with concordance predictions (use usable tiles: >= 2/3 majority)
        merged = marker_counts.merge(
            concordance[["tile_id", "usable", "vote_type", "consensus_class", "n_agreeing", "mean_prob"]],
            on="tile_id", how="left",
        )

        # Use all usable tiles (2/3 or 3/3)
        usable_merged = merged[merged["usable"] == True].copy()
        # Exclude 'ambiguous' class
        usable_merged = usable_merged[usable_merged["consensus_class"] != "ambiguous"]

        enrichment_rows = []
        for cls in ["preserved_alveoli", "fibrotic_remodeling", "airway_epithelial_remodeling", "normal_airway"]:
            cls_tiles = usable_merged[usable_merged["consensus_class"] == cls]
            other_tiles = usable_merged[usable_merged["consensus_class"] != cls]

            if len(cls_tiles) == 0:
                continue

            for gene in ALL_MARKERS:
                cls_mean = cls_tiles[gene].mean()
                other_mean = other_tiles[gene].mean() if len(other_tiles) > 0 else 0
                enrichment = cls_mean / max(other_mean, 0.001)

                expected_class = "none"
                for marker_class, genes in MARKERS_BY_CLASS.items():
                    if gene in genes:
                        expected_class = marker_class

                enrichment_rows.append({
                    "predicted_class": cls,
                    "gene": gene,
                    "mean_count_in_class": round(cls_mean, 3),
                    "mean_count_other": round(other_mean, 3),
                    "enrichment_ratio": round(enrichment, 2),
                    "n_tiles_in_class": len(cls_tiles),
                    "expected_marker_for": expected_class,
                    "is_own_marker": expected_class == cls,
                })

        enrichment_df = pd.DataFrame(enrichment_rows)
        enrich_out = out_dir / "bpd_class_marker_enrichment.csv"
        enrichment_df.to_csv(enrich_out, index=False)
        print(f"  Saved: {enrich_out}")

        # Print summary
        print("\n  Own-marker enrichment (usable tiles, >= 2/3 majority):")
        own = enrichment_df[enrichment_df["is_own_marker"]].copy()
        for cls in own["predicted_class"].unique():
            cls_own = own[own["predicted_class"] == cls]
            avg_ratio = cls_own["enrichment_ratio"].mean()
            top_gene = cls_own.sort_values("enrichment_ratio", ascending=False).iloc[0]
            print(f"    {cls}: avg enrichment={avg_ratio:.1f}x, top gene={top_gene['gene']} ({top_gene['enrichment_ratio']:.1f}x)")

    # ---------------------------------------------------------------
    # Step 4: PDL-level burden vs dx_score
    # ---------------------------------------------------------------
    print("\nComputing per-PDL tile burden vs dx_score...")
    if not concordance.empty:
        usable_with_pdl = concordance[concordance["usable"]].merge(assigned[["tile_id", "pdl_id"]], on="tile_id")
        usable_only = usable_with_pdl[usable_with_pdl["consensus_class"] != "ambiguous"]

        burden_rows = []
        for pdl in sorted(usable_only["pdl_id"].unique()):
            pdl_tiles = usable_only[usable_only["pdl_id"] == pdl]
            total = len(pdl_tiles)
            n_unanimous = (pdl_tiles["vote_type"] == "unanimous").sum()
            n_majority = (pdl_tiles["vote_type"] == "majority").sum()
            burden = {
                "pdl_id": pdl,
                "total_usable_tiles": total,
                "n_unanimous": n_unanimous,
                "n_majority": n_majority,
            }
            for cls in ["preserved_alveoli", "fibrotic_remodeling", "airway_epithelial_remodeling", "normal_airway"]:
                n = (pdl_tiles["consensus_class"] == cls).sum()
                burden[f"{cls}_count"] = n
                burden[f"{cls}_pct"] = round(n / total * 100, 1) if total > 0 else 0

            burden_rows.append(burden)

        burden_df = pd.DataFrame(burden_rows)
        # Merge with clinical metadata
        burden_df = burden_df.merge(
            pdl_meta[["pdl", "gestational_age_weeks", "life_span_weeks", "dx_score", "dev_stage", "special_case"]],
            left_on="pdl_id", right_on="pdl", how="left"
        ).drop(columns=["pdl"])

        burden_out = out_dir / "bpd_pdl_burden_vs_dx.csv"
        burden_df.to_csv(burden_out, index=False)
        print(f"  Saved: {burden_out}")

        print("\n  Per-PDL burden summary (usable tiles, >= 2/3 majority):")
        for _, row in burden_df.iterrows():
            special = f" [{row['special_case']}]" if pd.notna(row.get("special_case")) and row["special_case"] else ""
            print(f"    {row['pdl_id']}: GA={row['gestational_age_weeks']}wk, DX={row['dx_score']}, "
                  f"tiles={row['total_usable_tiles']} (3/3:{row['n_unanimous']}, 2/3:{row['n_majority']}), "
                  f"FR={row['fibrotic_remodeling_pct']}%, PA={row['preserved_alveoli_pct']}%, "
                  f"AER={row['airway_epithelial_remodeling_pct']}%{special}")

        # ---------------------------------------------------------------
        # Step 5: Plots
        # ---------------------------------------------------------------
        print("\nGenerating plots...")

        # Plot 1: Class distribution — side by side: unanimous vs majority-vote
        fig, axes = plt.subplots(1, 2, figsize=(14, 5))
        colors = {
            "preserved_alveoli": "#4CAF50",
            "fibrotic_remodeling": "#F44336",
            "airway_epithelial_remodeling": "#FF9800",
            "normal_airway": "#2196F3",
        }
        class_order = ["preserved_alveoli", "fibrotic_remodeling", "airway_epithelial_remodeling", "normal_airway"]

        # Left: unanimous only
        ax = axes[0]
        unan_classes = concordance[concordance["vote_type"] == "unanimous"]["consensus_class"].value_counts().reindex(class_order, fill_value=0)
        bars = ax.bar(range(len(unan_classes)), unan_classes.values,
                      color=[colors.get(c, "gray") for c in unan_classes.index])
        ax.set_xticks(range(len(unan_classes)))
        ax.set_xticklabels([c.replace("_", "\n") for c in unan_classes.index], fontsize=8)
        ax.set_ylabel("Number of tiles")
        ax.set_title(f"Unanimous (3/3): {int(unan_classes.sum())} tiles")
        for bar, val in zip(bars, unan_classes.values):
            if val > 0:
                ax.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 5,
                        str(val), ha="center", fontsize=9, fontweight="bold")

        # Right: all usable (2/3 + 3/3)
        ax = axes[1]
        usable = concordance[concordance["usable"]]
        usable_classes = usable["consensus_class"].value_counts().reindex(class_order, fill_value=0)
        bars = ax.bar(range(len(usable_classes)), usable_classes.values,
                      color=[colors.get(c, "gray") for c in usable_classes.index])
        ax.set_xticks(range(len(usable_classes)))
        ax.set_xticklabels([c.replace("_", "\n") for c in usable_classes.index], fontsize=8)
        ax.set_ylabel("Number of tiles")
        ax.set_title(f"Majority Vote (≥2/3): {int(usable_classes.sum())} tiles ({int(usable_classes.sum())/len(concordance)*100:.0f}%)")
        for bar, val in zip(bars, usable_classes.values):
            if val > 0:
                ax.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 5,
                        str(val), ha="center", fontsize=9, fontweight="bold")

        fig.suptitle("BPD: Tile Classification Distribution", fontsize=13, y=1.02)
        fig.tight_layout()
        fig.savefig(plot_dir / "bpd_concordance_distribution.png", dpi=150, bbox_inches="tight")
        plt.close(fig)

        # Plot 2: Marker enrichment heatmap
        if not enrichment_df.empty:
            pivot = enrichment_df.pivot_table(
                index="gene", columns="predicted_class", values="enrichment_ratio"
            ).fillna(0)
            fig, ax = plt.subplots(figsize=(10, 12))
            im = ax.imshow(pivot.values, cmap="YlOrRd", aspect="auto", vmin=0, vmax=5)
            ax.set_xticks(range(len(pivot.columns)))
            ax.set_xticklabels([c.replace("_", "\n") for c in pivot.columns], fontsize=8)
            ax.set_yticks(range(len(pivot.index)))
            ax.set_yticklabels(pivot.index, fontsize=8)
            for i in range(len(pivot.index)):
                for j in range(len(pivot.columns)):
                    val = pivot.values[i, j]
                    if val > 0:
                        ax.text(j, i, f"{val:.1f}", ha="center", va="center", fontsize=6)
            plt.colorbar(im, ax=ax, label="Enrichment ratio")
            ax.set_title("BPD: Marker Gene Enrichment by Predicted Class\n(Usable tiles, >= 2/3 majority vote)")
            fig.tight_layout()
            fig.savefig(plot_dir / "bpd_marker_enrichment_heatmap.png", dpi=150)
            plt.close(fig)

        # Plot 3: FR burden vs dx_score
        burden_with_dx = burden_df[burden_df["dx_score"].notna() & (burden_df["dx_score"] != "NA")].copy()
        burden_with_dx["dx_score"] = pd.to_numeric(burden_with_dx["dx_score"], errors="coerce")
        burden_with_dx = burden_with_dx.dropna(subset=["dx_score"])

        if len(burden_with_dx) >= 3:
            fig, axes = plt.subplots(1, 2, figsize=(14, 5))

            # FR vs dx
            ax = axes[0]
            ax.scatter(burden_with_dx["dx_score"], burden_with_dx["fibrotic_remodeling_pct"],
                       c="#F44336", s=80, edgecolors="black", zorder=3)
            for _, row in burden_with_dx.iterrows():
                ax.annotate(row["pdl_id"], (row["dx_score"], row["fibrotic_remodeling_pct"]),
                            fontsize=7, ha="center", va="bottom", xytext=(0, 5),
                            textcoords="offset points")
            ax.set_xlabel("Disease Score (DX)", fontsize=12)
            ax.set_ylabel("FR Tile Percentage (%)", fontsize=12)
            ax.set_title("Fibrotic Remodeling Burden vs Disease Score")
            ax.grid(True, alpha=0.3)

            # PA vs dx
            ax = axes[1]
            ax.scatter(burden_with_dx["dx_score"], burden_with_dx["preserved_alveoli_pct"],
                       c="#4CAF50", s=80, edgecolors="black", zorder=3)
            for _, row in burden_with_dx.iterrows():
                ax.annotate(row["pdl_id"], (row["dx_score"], row["preserved_alveoli_pct"]),
                            fontsize=7, ha="center", va="bottom", xytext=(0, 5),
                            textcoords="offset points")
            ax.set_xlabel("Disease Score (DX)", fontsize=12)
            ax.set_ylabel("PA Tile Percentage (%)", fontsize=12)
            ax.set_title("Preserved Alveoli Burden vs Disease Score")
            ax.grid(True, alpha=0.3)

            fig.suptitle("BPD: AI-Predicted Tissue Composition vs Pathologist Disease Score", fontsize=13, y=1.02)
            fig.tight_layout()
            fig.savefig(plot_dir / "bpd_burden_vs_dx_score.png", dpi=150, bbox_inches="tight")
            plt.close(fig)
            print(f"  Saved burden vs DX plot")

        print(f"\n{'='*60}")
        print("BPD MOLECULAR VALIDATION COMPLETE")
        print(f"{'='*60}")


if __name__ == "__main__":
    main()
