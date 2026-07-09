#!/usr/bin/env python3
"""Generate whole-tissue convergence overlays: AI heatmap + transcript density.

For each donor with Xenium transcripts:
  1. Load the registered H&E and downsample (thumbnail)
  2. Paint the AI-predicted tile grid (all 4 classes) on top
  3. Plot transcript density kernels for each class's signature genes
  4. Show side-by-side: [AI Prediction Map] vs [Molecular Density Map]

This produces tissue-level context instead of tile-level crops.

Usage: python src/generate_tissue_convergence_overlays.py [--donors VUILD141MA VUILD58MA]
"""
import argparse
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import ListedColormap
from pathlib import Path
from scipy.ndimage import gaussian_filter

# Try tifffile for memory-mapped access to gigapixel TIFs
try:
    import tifffile
    HAS_TIFFFILE = True
except ImportError:
    HAS_TIFFFILE = False

ROOT = Path(__file__).resolve().parent.parent
PRED_DIR = ROOT / "outputs" / "IPF_GSE250346" / "full_tissue_inference" / "predictions" / "genbio_pathfm"
TX_DIR = ROOT / "data" / "GSE250346" / "molecular_validation" / "transcripts"
REG_TIF_DIR = ROOT / "data" / "GSE250346" / "registered_tifs"
VAL_CSV = ROOT / "outputs" / "IPF_GSE250346" / "molecular_validation" / "ipf_tiles_marker_counts.csv"
TRANSFORM_DIR = ROOT / "outputs" / "IPF_GSE250346" / "molecular_validation"
OUT_DIR = ROOT / "outputs" / "IPF_GSE250346" / "molecular_validation" / "tissue_overlays"

TILE_SIZE_PX = 1054  # native tile size

CLASS_COLORS = {
    "airway_epithelial_remodeling": (0.839, 0.153, 0.157, 0.45),  # red
    "fibrotic_remodeling": (0.090, 0.745, 0.812, 0.35),           # cyan
    "preserved_alveoli": (0.737, 0.741, 0.133, 0.25),             # olive
    "normal_airway": (0.549, 0.337, 0.294, 0.45),                 # brown
}
CLASS_LABELS = {
    "airway_epithelial_remodeling": "AER (Remodeling)",
    "fibrotic_remodeling": "Fibrosis",
    "preserved_alveoli": "Alveoli",
    "normal_airway": "Normal Airway",
}

# Signature genes for each class
CLASS_GENES = {
    "airway_epithelial_remodeling": ["KRT5", "KRT17", "KRT6A", "TP63", "EREG"],
    "fibrotic_remodeling": ["COL1A1", "POSTN", "CTHRC1", "FN1"],
    "preserved_alveoli": ["SFTPC", "AGER"],
    "normal_airway": ["SCGB1A1", "FOXJ1", "SCGB3A2"],
}
# Corresponding heatmap colormaps per class
CLASS_CMAPS = {
    "airway_epithelial_remodeling": "Reds",
    "fibrotic_remodeling": "Blues",
    "preserved_alveoli": "Greens",
    "normal_airway": "Oranges",
}


def find_registered_tif(donor: str) -> "Path | None":
    """Find the registered H&E TIF for a donor."""
    for f in REG_TIF_DIR.glob("*.tif*"):
        if donor in f.name:
            return f
    return None


def load_thumbnail(tif_path: Path, max_dim: int = 2000) -> "np.ndarray":
    """Load a downsampled thumbnail from a gigapixel TIF."""
    if HAS_TIFFFILE:
        with tifffile.TiffFile(str(tif_path)) as tif:
            # Try to use a lower-resolution page if available
            page = tif.pages[0]
            h, w = page.shape[:2]
            downsample = max(h, w) // max_dim
            downsample = max(downsample, 1)
            # Read with subsampling
            img = page.asarray()[::downsample, ::downsample]
            return img, downsample
    else:
        from PIL import Image
        Image.MAX_IMAGE_PIXELS = None
        img = Image.open(tif_path)
        w, h = img.size
        downsample = max(h, w) // max_dim
        downsample = max(downsample, 1)
        new_size = (w // downsample, h // downsample)
        img = img.resize(new_size, Image.LANCZOS)
        return np.array(img), downsample


def load_transforms(donor: str) -> "dict | None":
    """Load pixel→Xenium affine transform for a donor from JSON."""
    import json
    tf_path = TRANSFORM_DIR / "pixel_to_xenium_transforms.json"
    if tf_path.exists():
        with open(tf_path) as f:
            all_tf = json.load(f)
        if donor in all_tf:
            t = all_tf[donor]
            return {
                "sx": t["scale_x"], "sy": t["scale_y"],
                "tx": t["offset_x"], "ty": t["offset_y"]
            }
    return None


def pixel_to_xenium(x_px: float, y_px: float, transform: dict) -> "tuple[float, float]":
    """Convert pixel coordinates to Xenium micron coordinates."""
    x_um = x_px * transform["sx"] + transform["tx"]
    y_um = y_px * transform["sy"] + transform["ty"]
    return x_um, y_um


def xenium_to_pixel(x_um: float, y_um: float, transform: dict) -> "tuple[float, float]":
    """Convert Xenium micron coordinates to pixel coordinates."""
    x_px = (x_um - transform["tx"]) / transform["sx"]
    y_px = (y_um - transform["ty"]) / transform["sy"]
    return x_px, y_px


def find_transcript_file(donor: str) -> "Path | None":
    """Find the Xenium transcript CSV for a donor."""
    for f in TX_DIR.glob("*.csv.gz"):
        if donor in f.name:
            return f
    return None


def generate_tissue_overlay(donor: str, predictions: pd.DataFrame, high_conf_threshold: float = 0.50):
    """Generate a whole-tissue convergence overlay for one donor."""
    print(f"\n{'='*60}")
    print(f"Processing {donor}...")

    # 1. Find & load registered H&E
    tif_path = find_registered_tif(donor)
    if not tif_path:
        print(f"  ⚠ No registered TIF found for {donor}, skipping.")
        return

    print(f"  Loading thumbnail from {tif_path.name}...")
    thumbnail, ds = load_thumbnail(tif_path, max_dim=2000)
    print(f"  Thumbnail: {thumbnail.shape}, downsample={ds}x")

    h_thumb, w_thumb = thumbnail.shape[:2]

    # 2. Load full-tissue predictions for this donor
    donor_preds = predictions[predictions["donor"] == donor].copy()
    print(f"  {len(donor_preds)} tile predictions loaded")

    # 3. Load transcripts and transform
    transform = load_transforms(donor)
    tx_file = find_transcript_file(donor)

    # =========================================
    # PANEL 1: AI Prediction Map on H&E
    # =========================================
    fig, axes = plt.subplots(1, 2, figsize=(24, 12))

    # Left panel: AI heatmap
    ax1 = axes[0]
    ax1.imshow(thumbnail, aspect="equal")

    # Paint tiles with class colors
    class_counts = {}
    for _, row in donor_preds.iterrows():
        cls = row["pred_class"]
        prob = row["max_prob"]
        if prob < high_conf_threshold:
            continue

        x_px = int(row["x"])
        y_px = int(row["y"])

        # Convert to thumbnail coordinates
        x_t = x_px / ds
        y_t = y_px / ds
        w_t = TILE_SIZE_PX / ds
        h_t = TILE_SIZE_PX / ds

        color = CLASS_COLORS.get(cls, (0.5, 0.5, 0.5, 0.2))
        rect = plt.Rectangle((x_t, y_t), w_t, h_t,
                              facecolor=color, edgecolor=None, linewidth=0)
        ax1.add_patch(rect)
        class_counts[cls] = class_counts.get(cls, 0) + 1

    # Add legend
    legend_patches = []
    for cls in ["airway_epithelial_remodeling", "fibrotic_remodeling", "preserved_alveoli", "normal_airway"]:
        n = class_counts.get(cls, 0)
        if n > 0:
            c = CLASS_COLORS[cls]
            legend_patches.append(mpatches.Patch(
                facecolor=c[:3], alpha=0.7, label=f"{CLASS_LABELS[cls]} (n={n})"
            ))
    ax1.legend(handles=legend_patches, loc="lower right", fontsize=9,
               framealpha=0.9, fancybox=True)
    ax1.set_title(f"{donor} — AI Prediction Map\n(Foundation Model Tile Classification)",
                  fontweight="bold", fontsize=13)
    ax1.axis("off")

    # =========================================
    # PANEL 2: Molecular Transcript Density
    # =========================================
    ax2 = axes[1]
    ax2.imshow(thumbnail, aspect="equal")

    if tx_file and transform:
        print(f"  Loading transcripts from {tx_file.name}...")
        # Load only the genes we need
        all_genes = set()
        for genes in CLASS_GENES.values():
            all_genes.update(genes)

        tx = pd.read_csv(tx_file, usecols=["feature_name", "x_location", "y_location", "qv"])
        tx = tx[(tx["qv"] >= 20) & (tx["feature_name"].isin(all_genes))].copy()
        print(f"  {len(tx)} QV≥20 transcripts for signature genes")

        # Convert transcript coords to pixel then thumbnail coords
        tx["px_x"] = (tx["x_location"] - transform["tx"]) / transform["sx"] / ds
        tx["px_y"] = (tx["y_location"] - transform["ty"]) / transform["sy"] / ds

        # Plot density heatmaps for each class's genes
        for cls, genes in CLASS_GENES.items():
            cls_tx = tx[tx["feature_name"].isin(genes)]
            if len(cls_tx) < 10:
                continue

            # Create density grid
            density = np.zeros((h_thumb, w_thumb), dtype=np.float32)
            valid = (
                (cls_tx["px_x"] >= 0) & (cls_tx["px_x"] < w_thumb) &
                (cls_tx["px_y"] >= 0) & (cls_tx["px_y"] < h_thumb)
            )
            x_coords = cls_tx.loc[valid, "px_x"].astype(int).values
            y_coords = cls_tx.loc[valid, "px_y"].astype(int).values
            np.add.at(density, (y_coords, x_coords), 1)

            # Smooth
            density = gaussian_filter(density, sigma=8)

            # Normalize
            if density.max() > 0:
                density = density / density.max()

            # Threshold: only show where there's meaningful signal
            density[density < 0.05] = np.nan

            # Overlay as colored heatmap
            cmap = plt.get_cmap(CLASS_CMAPS[cls]).copy()
            cmap.set_bad(alpha=0)
            ax2.imshow(density, cmap=cmap, alpha=0.6, aspect="equal",
                       extent=[0, w_thumb, h_thumb, 0])

        # Legend for molecular panel
        mol_patches = []
        for cls, genes in CLASS_GENES.items():
            cmap = plt.get_cmap(CLASS_CMAPS[cls])
            color = cmap(0.7)
            gene_str = "+".join(genes[:3])
            if len(genes) > 3:
                gene_str += f"+{len(genes)-3}more"
            mol_patches.append(mpatches.Patch(
                facecolor=color, alpha=0.7,
                label=f"{CLASS_LABELS[cls]}: {gene_str}"
            ))
        ax2.legend(handles=mol_patches, loc="lower right", fontsize=8,
                   framealpha=0.9, fancybox=True)
        ax2.set_title(f"{donor} — Molecular Transcript Density\n(Xenium in-situ: class-specific gene signatures)",
                      fontweight="bold", fontsize=13)
    else:
        ax2.set_title(f"{donor} — No transcripts available", fontweight="bold", fontsize=13)

    ax2.axis("off")

    plt.suptitle(
        f"Convergence: AI Morphology (left) ↔ Molecular Signatures (right) — {donor}",
        fontweight="bold", fontsize=15, y=0.98
    )
    plt.tight_layout(rect=[0, 0, 1, 0.96])

    out_path = OUT_DIR / f"tissue_convergence_{donor}.png"
    fig.savefig(out_path, dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"  ✓ Saved: {out_path}")

    # =========================================
    # PANEL 3: Per-class gene breakdown (4-panel)
    # =========================================
    generate_per_class_gene_panels(donor, thumbnail, ds, transform, tx_file, donor_preds, high_conf_threshold)


def generate_per_class_gene_panels(donor: str, thumbnail: np.ndarray, ds: int,
                                    transform: "dict | None", tx_file: "Path | None",
                                    donor_preds: pd.DataFrame, threshold: float):
    """Generate a 4-panel figure showing each class individually with its molecular signature."""
    h_thumb, w_thumb = thumbnail.shape[:2]
    classes = ["airway_epithelial_remodeling", "fibrotic_remodeling", "preserved_alveoli", "normal_airway"]

    fig, axes = plt.subplots(2, 2, figsize=(20, 20))

    for idx, cls in enumerate(classes):
        ax = axes[idx // 2][idx % 2]
        ax.imshow(thumbnail, aspect="equal")

        # Paint only this class's tiles
        cls_preds = donor_preds[
            (donor_preds["pred_class"] == cls) & (donor_preds["max_prob"] >= threshold)
        ]

        for _, row in cls_preds.iterrows():
            x_t = int(row["x"]) / ds
            y_t = int(row["y"]) / ds
            w_t = TILE_SIZE_PX / ds
            h_t = TILE_SIZE_PX / ds
            color = CLASS_COLORS[cls]
            rect = plt.Rectangle((x_t, y_t), w_t, h_t,
                                 facecolor=color[:3] + (0.5,),
                                 edgecolor=color[:3] + (0.9,), linewidth=0.5)
            ax.add_patch(rect)

        # Overlay transcript dots for this class's genes
        if tx_file and transform:
            genes = CLASS_GENES[cls]
            tx = pd.read_csv(tx_file, usecols=["feature_name", "x_location", "y_location", "qv"])
            tx = tx[(tx["qv"] >= 20) & (tx["feature_name"].isin(genes))].copy()

            tx["px_x"] = (tx["x_location"] - transform["tx"]) / transform["sx"] / ds
            tx["px_y"] = (tx["y_location"] - transform["ty"]) / transform["sy"] / ds

            valid = (
                (tx["px_x"] >= 0) & (tx["px_x"] < w_thumb) &
                (tx["px_y"] >= 0) & (tx["px_y"] < h_thumb)
            )
            tx_valid = tx[valid]

            # Color-code each gene differently
            gene_colors = plt.cm.Set1(np.linspace(0, 1, len(genes)))
            for g_idx, gene in enumerate(genes):
                g_subset = tx_valid[tx_valid["feature_name"] == gene]
                if len(g_subset) > 0:
                    ax.scatter(g_subset["px_x"], g_subset["px_y"],
                               s=0.3, c=[gene_colors[g_idx]], alpha=0.4,
                               label=f"{gene} ({len(g_subset):,})", rasterized=True)

        n_tiles = len(cls_preds)
        gene_list = ", ".join(CLASS_GENES[cls])
        ax.set_title(f"{CLASS_LABELS[cls]} — {n_tiles} tiles\nGenes: {gene_list}",
                     fontweight="bold", fontsize=12)
        ax.legend(loc="lower right", fontsize=7, framealpha=0.9, markerscale=10)
        ax.axis("off")

    plt.suptitle(f"{donor} — Per-Class AI Predictions + Molecular Transcripts",
                 fontweight="bold", fontsize=15, y=0.99)
    plt.tight_layout(rect=[0, 0, 1, 0.97])

    out_path = OUT_DIR / f"tissue_per_class_{donor}.png"
    fig.savefig(out_path, dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"  ✓ Saved: {out_path}")


def main():
    parser = argparse.ArgumentParser(description="Generate whole-tissue convergence overlays")
    parser.add_argument("--donors", nargs="*", default=None,
                        help="Specific donors to process (default: all with validation data)")
    parser.add_argument("--threshold", type=float, default=0.50,
                        help="Min prediction probability to display (default: 0.50)")
    args = parser.parse_args()

    OUT_DIR.mkdir(parents=True, exist_ok=True)

    # Load validation data to know which donors have transcripts
    val_df = pd.read_csv(VAL_CSV)
    validated_donors = sorted(val_df["donor"].unique())

    if args.donors:
        donors = [d for d in args.donors if d in validated_donors]
    else:
        donors = validated_donors

    print(f"Will process {len(donors)} donors: {donors}")

    # Load all full-tissue predictions
    all_preds = []
    for d in donors:
        pred_file = PRED_DIR / f"{d}_tile_predictions.csv"
        if pred_file.exists():
            p = pd.read_csv(pred_file)
            all_preds.append(p)
        else:
            print(f"  ⚠ No predictions file for {d}")
    
    if not all_preds:
        print("No prediction files found!")
        return

    predictions = pd.concat(all_preds, ignore_index=True)
    print(f"Loaded {len(predictions)} total tile predictions")

    for donor in donors:
        generate_tissue_overlay(donor, predictions, args.threshold)

    print(f"\n{'='*60}")
    print(f"All tissue overlays saved to: {OUT_DIR}")


if __name__ == "__main__":
    main()
