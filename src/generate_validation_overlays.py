#!/usr/bin/env python3
"""Generate Spatial Transcriptomics Overlays for top IPF Target Tiles.

This script parses the final molecular validation output, identifies the most
highly enriched novel and annotated tiles, extracts the raw H&E image block from
the registered TIFF, and overlays the Xenium mRNA transcript points (e.g.,
KRT5, KRT17, MMP7) exactly mapping them back from Micron to Pixel space.

Requires: matplotlib, tifffile, PIL
Usage: python src/generate_validation_overlays.py
"""
import csv
import gzip
import json
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# Inject src and src/preprocessing into path to import RegisteredHE safely
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "src" / "preprocessing"))

from src.preprocessing.tile_extraction import RegisteredHE

# Configuration
VALIDATION_DIR = ROOT / "outputs" / "IPF_GSE250346" / "molecular_validation"
TX_CSV_PATH = VALIDATION_DIR / "ipf_tiles_marker_counts.csv"
OUT_DIR = VALIDATION_DIR / "overlays"
TRANSCRIPT_DIR = ROOT / "data" / "GSE250346" / "molecular_validation" / "transcripts"
REGISTERED_TIFS = ROOT / "data" / "GSE250346" / "registered_tifs"

# Visualization Markers
# Tuple of (GeneName, MarkerColor, Z-Order, Alpha)
MARKERS_TO_PLOT = {
    "airway_epithelial_remodeling": [
        ("MMP7", "#2ca02c", 3, 0.7),    # Green
        ("EREG", "#ff7f0e", 3, 0.7),    # Orange  (Viral squamous score)
        ("S100A9", "#9467bd", 3, 0.7),  # Purple  (Viral squamous score)
        ("KRT17", "#1f77b4", 4, 0.9),   # Blue
        ("KRT5", "#d62728", 5, 1.0),    # Red
    ],
    "fibrotic_remodeling": [
        ("COL1A1", "#17becf", 3, 0.7), # Cyan
        ("POSTN", "#ff7f0e", 4, 0.9),  # Orange
        ("CTHRC1", "#e377c2", 5, 1.0), # Pink
    ],
    "preserved_alveoli": [
        ("SFTPC", "#bcbd22", 3, 0.6), # Olive
        ("AGER", "#9467bd", 4, 0.8),  # Purple
    ],
    "normal_airway": [
        ("SCGB1A1", "#8c564b", 3, 0.7), # Brown
        ("SCGB3A2", "#e377c2", 3, 0.7),  # Pink (epithelial score)
        ("FOXJ1", "#7f7f7f", 4, 0.9),    # Gray
    ]
}


def load_pixel_to_xenium_transforms() -> dict[str, dict]:
    tf_path = VALIDATION_DIR / "pixel_to_xenium_transforms.json"
    if not tf_path.exists():
        raise FileNotFoundError("Missing pixel_to_xenium_transforms.json in molecular_validation dir.")
    with open(tf_path) as f:
        return json.load(f)


def get_transcript_file(donor: str) -> Path:
    for f in TRANSCRIPT_DIR.glob("*.csv.gz"):
        if donor in f.name:
            return f
    raise FileNotFoundError(f"No transcript found for {donor}")


def get_tif_file(donor: str) -> Path:
    for f in REGISTERED_TIFS.glob("*.tif*"):
        if donor.lower() in f.name.lower():
            return f
    raise FileNotFoundError(f"No registered TIFF found for {donor}")


def find_top_targets(rows: list[dict], pred_class: str, annotation_status: str, n: int = 5) -> list[dict]:
    # Filter targets
    targets = [
        r for r in rows 
        if r["pred_class"] == pred_class
        and r["annotation_status"] == annotation_status
        and r["transcript_overlap_status"] == "has_transcripts"
    ]
    
    # Identify the primary sorting gene based on class
    sort_gene = MARKERS_TO_PLOT[pred_class][-1][0] # use the 3rd marker (e.g., KRT5, CTHRC1)
    
    # Sort descending by that marker count
    targets.sort(key=lambda x: int(x.get(sort_gene, 0)), reverse=True)
    return targets[:n]


def main():
    print(f"Loading {TX_CSV_PATH}...")
    if not TX_CSV_PATH.exists():
        print("CSV missing. Aborting.")
        return

    with open(TX_CSV_PATH) as f:
        rows = list(csv.DictReader(f))

    transforms = load_pixel_to_xenium_transforms()
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    # Let's target the absolute most important proof points:
    # 8 Top Novel AER, 8 Top Annotated AER, 3 Novel Fibrosis, 3 Novel Normal Airway
    targets_to_plot = []
    targets_to_plot.extend(find_top_targets(rows, "airway_epithelial_remodeling", "novel", n=8))
    targets_to_plot.extend(find_top_targets(rows, "airway_epithelial_remodeling", "pathologist_overlap", n=8))
    targets_to_plot.extend(find_top_targets(rows, "fibrotic_remodeling", "novel", n=3))
    targets_to_plot.extend(find_top_targets(rows, "normal_airway", "novel", n=3))

    print(f"Generated {len(targets_to_plot)} target configurations for rendering.")

    # Group by donor to minimize file I/O operations
    targets_by_donor = defaultdict(list)
    for t in targets_to_plot:
        targets_by_donor[t["donor"]].append(t)

    for donor, t_list in targets_by_donor.items():
        print(f"\nProcessing Donor: {donor} ({len(t_list)} overlays pending)")
        try:
            tx_file = get_transcript_file(donor)
            tif_file = get_tif_file(donor)
            transform = transforms[donor]
        except Exception as e:
            print(f"  Skipping donor due to missing file: {e}")
            continue

        sx, ox = transform["scale_x"], transform["offset_x"]
        sy, oy = transform["scale_y"], transform["offset_y"]

        # Open image handler
        try:
            he_reader = RegisteredHE(tif_file)
        except Exception as e:
            print(f"  Failed to load TIFF {tif_file.name}: {e}")
            continue

        # Map targets to required genes
        genes_needed = set()
        for t in t_list:
            cls = t["pred_class"]
            genes_needed.update([g[0] for g in MARKERS_TO_PLOT[cls]])
            
        print(f"  Loading transcripts from {tx_file.name} for {len(genes_needed)} targeted genes...")
        gene_coords = defaultdict(list)
        
        with gzip.open(tx_file, "rt") as f:
            reader = csv.DictReader(f)
            has_sample = "sample" in reader.fieldnames
            for row in reader:
                feat = row["feature_name"]
                if feat not in genes_needed:
                    continue
                qv = float(row.get("qv", 20.0))
                if qv < 20.0:
                    continue
                # Transcripts are in µm space. Convert to Pixel space natively.
                x_um = float(row["x_location"])
                y_um = float(row["y_location"])
                px_x = (x_um - ox) / sx
                px_y = (y_um - oy) / sy
                gene_coords[feat].append((px_x, px_y))

        # Render each tile target
        for t in t_list:
            t_id = t["tile_id"]
            cls = t["pred_class"]
            status = t["annotation_status"]
            # tile_id format: e.g., "VUILD141MA_tile_3162_18972"
            parts = t_id.split("_tile_")[1].split("_")
            px_start_x = int(parts[0])
            px_start_y = int(parts[1])
            width = 1054 # Default pixel width for 224um tiles at 0.5 MPP natively saved

            print(f"  -> Rendering {t_id}")
            
            # 1. Grab Tissue Image Matrix
            try:
                img = he_reader.read_region(px_start_x, px_start_y, width, width)
            except Exception as e:
                print(f"    Failed image crop: {e}")
                continue

            # 2. Extract Transcript overlapping current bounding box
            plot_data = {}
            for gene_info in MARKERS_TO_PLOT[cls]:
                gene, color, z_order, alpha = gene_info
                local_x, local_y = [], []
                # Find all pixel coords inside this box
                for (cx, cy) in gene_coords[gene]:
                    if px_start_x <= cx <= px_start_x + width:
                        if px_start_y <= cy <= px_start_y + width:
                            # Plotting matrix needs relative coordinates from 0 to tile_width
                            local_x.append(cx - px_start_x)
                            local_y.append(cy - px_start_y)
                plot_data[gene] = (local_x, local_y, color, z_order, alpha)

            # 3. Plotting Subroutines
            # Set up canvas exactly matching the pixel dimensions to prevent compression
            dpi = 100
            fig = plt.figure(figsize=(width/dpi, width/dpi), dpi=dpi)
            ax = plt.Axes(fig, [0., 0., 1., 1.])
            ax.set_axis_off()
            fig.add_axes(ax)

            # Base H&E Crop
            ax.imshow(img, extent=[0, width, width, 0])

            # Scatter Genes
            for gene, (lx, ly, c, z, a) in plot_data.items():
                if len(lx) > 0:
                    ax.scatter(lx, ly, s=12, c=c, alpha=a, zorder=z, label=gene, edgecolor="white", linewidth=0.2)

            # Build elegant legend
            if ax.collections:
                leg = ax.legend(loc="upper right", frameon=True, fontsize=10, 
                                handletextpad=0.1, markerscale=1.5)
                leg.get_frame().set_alpha(0.8)

            save_path = OUT_DIR / f"{status}_{cls}_{t_id}.png"
            fig.savefig(save_path, bbox_inches='tight', pad_inches=0.0, format="png")
            plt.close(fig)

        he_reader.close()

    print(f"\nCompleted! Generated PNG Overlays saved to: {OUT_DIR}")


if __name__ == "__main__":
    main()
