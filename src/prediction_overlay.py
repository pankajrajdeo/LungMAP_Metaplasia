"""
Prediction Overlays — IPF Full-Tissue Discovery Pipeline (Script 4/4)

Generates whole-slide heatmaps from the tile predictions and candidate regions.
Reads a registered H&E TIFF, downsamples it for a background thumbnail, and
draws semi-transparent tile-level predictions and pathologist annotation
outlines on top.

Outputs per donor (to outputs/IPF_GSE250346/full_tissue_inference/figures/):
  1. 4-class heatmap (red/blue/green/cyan)
  2. Per-class probability maps for all four classifier classes
  3. Low-confidence map (max_prob < 0.6 highlighted)
  4. Known vs Unannotated (pathologist outlines + unannotated high-prob tiles)

Usage:
  python src/prediction_overlay.py --samples VUILD96MA
  python src/prediction_overlay.py
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import numpy as np
import pandas as pd
from PIL import Image

# Add preprocessing dir to path so we can import helpers
_SCRIPT_DIR = Path(__file__).resolve().parent
_PREPROC_DIR = _SCRIPT_DIR / "preprocessing"
if str(_PREPROC_DIR) not in sys.path:
    sys.path.insert(0, str(_PREPROC_DIR))

from sample_gsm_map import SAMPLES, SampleEntry, by_folder
from tile_extraction import (
    RegisteredHE,
    find_registered_tif,
    load_geojson_polygon,
    parse_annotation_label,
    ANNOTATION_DIR,
    LABEL_MAP
)

Image.MAX_IMAGE_PIXELS = None
PROJECT_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_PREDS_DIR = PROJECT_ROOT / "outputs" / "IPF_GSE250346" / "full_tissue_inference" / "predictions"
DEFAULT_OUT_DIR = PROJECT_ROOT / "outputs" / "IPF_GSE250346" / "full_tissue_inference" / "figures"


# Base colors for the 4 classes
CLASS_COLORS = {
    "airway_epithelial_remodeling": (1.0, 0.0, 0.0),   # Red
    "fibrotic_remodeling":          (0.0, 0.0, 1.0),   # Blue
    "normal_airway":                (0.0, 0.8, 0.0),   # Green
    "preserved_alveoli":            (0.0, 0.8, 0.8),   # Cyan
}

CLASS_PROB_COLS = {
    "airway_epithelial_remodeling": "prob_aer",
    "fibrotic_remodeling": "prob_fr",
    "normal_airway": "prob_na",
    "preserved_alveoli": "prob_pa",
}

CLASS_TAGS = {
    "airway_epithelial_remodeling": "aer",
    "fibrotic_remodeling": "fibrotic_remodeling",
    "normal_airway": "normal_airway",
    "preserved_alveoli": "preserved_alveoli",
}

CLASS_LABELS = {
    "airway_epithelial_remodeling": "Airway epithelial remodeling",
    "fibrotic_remodeling": "Fibrotic remodeling",
    "normal_airway": "Normal airway",
    "preserved_alveoli": "Preserved alveoli",
}

CLASS_CMAPS = {
    "airway_epithelial_remodeling": "Reds",
    "fibrotic_remodeling": "Oranges",
    "normal_airway": "Blues",
    "preserved_alveoli": "Greens",
}

THUMBNAIL_DOWNSAMPLE = 16  # Factor to shrink the whole-slide background by, to save RAM


def get_all_annotations(entry: SampleEntry) -> list[dict]:
    ann_dir = ANNOTATION_DIR / f"IPFTMA{entry.tma}_annotations" / entry.folder
    if not ann_dir.is_dir():
        return []
    
    annotations = []
    for gj in sorted(ann_dir.glob("*.geojson")):
        original_label = parse_annotation_label(gj.name)
        try:
            poly = load_geojson_polygon(gj)
            if not poly.is_empty and poly.is_valid:
                annotations.append({
                    "polygon": poly,
                    "supervised_class": LABEL_MAP.get(original_label)
                })
        except Exception:
            pass
    return annotations


def get_thumbnail(entry: SampleEntry, max_dim: int = 4000) -> tuple[np.ndarray, float]:
    """Load the registered H&E TIFF and create a lower-res thumbnail.
    Returns (thumbnail_rgb, downsample_factor)
    """
    tif_path = find_registered_tif(entry)
    if not tif_path:
        raise FileNotFoundError(f"Registered TIFF missing for {entry.folder}")

    he = RegisteredHE(tif_path)
    
    # Calculate a dynamic downsample factor so max dim is around `max_dim`
    factor = max(1, int(max(he.width, he.height) / max_dim))
    
    # Read the full image as a thumbnail (this requires the memmap from RegisteredHE)
    # To save RAM, we read in slices if the image is huge.
    # For a 20k x 20k image, reading [::factor, ::factor] directly from memmap is fast.
    small_arr = he._arr[::factor, ::factor]
    if small_arr.shape[-1] == 4:
        small_arr = small_arr[..., :3]
    
    img = Image.fromarray(small_arr).convert("RGB")
    he.close()
    
    return np.asarray(img), factor


def draw_polygon(ax, poly, factor: float, color="k", lw=1.5, ls="-", fill=False, alpha=0.3):
    """Draw a Shapely polygon on a scaled matplotlib axis."""
    from shapely.geometry import MultiPolygon, Polygon
    if isinstance(poly, Polygon):
        polys = [poly]
    elif isinstance(poly, MultiPolygon):
        polys = list(poly.geoms)
    else:
        return
        
    for p in polys:
        x, y = p.exterior.xy
        x_scaled = np.array(x) / factor
        y_scaled = np.array(y) / factor
        ax.plot(x_scaled, y_scaled, color=color, linewidth=lw, linestyle=ls)
        if fill:
            ax.fill(x_scaled, y_scaled, color=color, alpha=alpha)


def plot_4class_heatmap(df, bg_img, factor, donor, out_path):
    fig, ax = plt.subplots(figsize=(10, 10))
    ax.imshow(bg_img)
    ax.axis('off')
    
    tile_size = int(df['tile_native_px'].iloc[0] / factor) if 'tile_native_px' in df.columns else 448/factor
    
    for _, row in df.iterrows():
        x = row['x'] / factor
        y = row['y'] / factor
        
        c = CLASS_COLORS.get(row['pred_class'], (0.5, 0.5, 0.5))
        # Opacity based on max_prob, minimum 0.1 so it's not invisible
        alpha = max(0.1, float(row['max_prob'])) * 0.7 
        
        rect = patches.Rectangle((x, y), tile_size, tile_size, 
                                 linewidth=0, facecolor=c, alpha=alpha)
        ax.add_patch(rect)
        
    # Legend
    legend_elements = [patches.Patch(facecolor=c, alpha=0.7, label=cls) 
                       for cls, c in CLASS_COLORS.items()]
    ax.legend(handles=legend_elements, loc='upper right', bbox_to_anchor=(1.15, 1))
    
    plt.title(f"{donor} - 4-Class Heatmap (Calibrated Confidence)")
    plt.tight_layout()
    plt.savefig(out_path, dpi=200, bbox_inches='tight')
    plt.close()


def plot_remodeling_heatmap(df, bg_img, factor, donor, out_path):
    fig, ax = plt.subplots(figsize=(10, 10))
    ax.imshow(bg_img)
    ax.axis('off')
    
    tile_size = int(df['tile_native_px'].iloc[0] / factor) if 'tile_native_px' in df.columns else 448/factor
    cmap = matplotlib.colormaps['coolwarm']
    
    for _, row in df.iterrows():
        x = row['x'] / factor
        y = row['y'] / factor
        
        prob = float(row.get('prob_aer', 0.0))
        # Exclude completely 0 probability from drawing to keep image clean
        if prob > 0.05:
            color = cmap(prob)
            rect = patches.Rectangle((x, y), tile_size, tile_size, 
                                     linewidth=0, facecolor=color, alpha=0.6)
            ax.add_patch(rect)
            
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(vmin=0, vmax=1))
    plt.colorbar(sm, ax=ax, fraction=0.046, pad=0.04, label="P( Airway epithelial remodeling )")
    
    plt.title(f"{donor} - AER Probability")
    plt.tight_layout()
    plt.savefig(out_path, dpi=200, bbox_inches='tight')
    plt.close()


def plot_class_probability_heatmap(df, bg_img, factor, donor, pred_class, out_path):
    prob_col = CLASS_PROB_COLS[pred_class]
    label = CLASS_LABELS[pred_class]
    fig, ax = plt.subplots(figsize=(10, 10))
    ax.imshow(bg_img)
    ax.axis('off')

    tile_size = int(df['tile_native_px'].iloc[0] / factor) if 'tile_native_px' in df.columns else 448/factor
    cmap = matplotlib.colormaps[CLASS_CMAPS[pred_class]]

    for _, row in df.iterrows():
        prob = float(row.get(prob_col, 0.0))
        if prob <= 0.05:
            continue
        x = row['x'] / factor
        y = row['y'] / factor
        rect = patches.Rectangle(
            (x, y),
            tile_size,
            tile_size,
            linewidth=0,
            facecolor=cmap(prob),
            alpha=0.62,
        )
        ax.add_patch(rect)

    sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(vmin=0, vmax=1))
    plt.colorbar(sm, ax=ax, fraction=0.046, pad=0.04, label=f"P( {label} )")
    plt.title(f"{donor} - {label} Probability")
    plt.tight_layout()
    plt.savefig(out_path, dpi=200, bbox_inches='tight')
    plt.close()


def plot_low_confidence(df, bg_img, factor, donor, out_path):
    fig, ax = plt.subplots(figsize=(10, 10))
    ax.imshow(bg_img)
    ax.axis('off')
    
    tile_size = int(df['tile_native_px'].iloc[0] / factor) if 'tile_native_px' in df.columns else 448/factor
    
    df_low = df[df['max_prob'] < 0.6]
    
    for _, row in df_low.iterrows():
        x = row['x'] / factor
        y = row['y'] / factor
        
        rect = patches.Rectangle((x, y), tile_size, tile_size, 
                                 linewidth=0, facecolor='yellow', alpha=0.5)
        ax.add_patch(rect)
        
    plt.title(f"{donor} - Low Confidence / Ambiguous (max_prob < 0.6)")
    plt.tight_layout()
    plt.savefig(out_path, dpi=200, bbox_inches='tight')
    plt.close()


def plot_known_vs_unannotated(df, regions, annotations, bg_img, factor, donor, out_path):
    fig, ax = plt.subplots(figsize=(10, 10))
    ax.imshow(bg_img)
    ax.axis('off')
    
    tile_size = int(df['tile_native_px'].iloc[0] / factor) if 'tile_native_px' in df.columns else 448/factor

    # Draw unannotated top candidates (AER > 0.7 outside known regions)
    if 'in_any_annotation' in df.columns:
        df_novel = df[(~df['in_any_annotation']) & (df['prob_aer'] >= 0.7)]
        for _, row in df_novel.iterrows():
            x = row['x'] / factor
            y = row['y'] / factor
            rect = patches.Rectangle((x, y), tile_size, tile_size, 
                                     linewidth=0, facecolor='orange', alpha=0.6)
            ax.add_patch(rect)
            
    # Draw Candidate Region bounding boxes (AER only)
    if regions is not None:
        aer_regions = [r for r in regions if r.get('pred_class') == 'airway_epithelial_remodeling' and str(r.get('novel')).lower() == 'true']
        for r in aer_regions:
            rx = float(r['x_min']) / factor
            ry = float(r['y_min']) / factor
            rw = (float(r['x_max']) - float(r['x_min'])) / factor
            rh = (float(r['y_max']) - float(r['y_min'])) / factor
            rect = patches.Rectangle((rx, ry), rw, rh, 
                                     linewidth=2, edgecolor='orange', facecolor='none', linestyle='--')
            ax.add_patch(rect)

    # Draw all pathologist annotations on top
    for ann in annotations:
        draw_polygon(ax, ann['polygon'], factor, color='k', lw=1.0)
        
    legend_elements = [
        patches.Patch(facecolor='orange', alpha=0.6, label='Novel AER Candidates'),
        matplotlib.lines.Line2D([0], [0], color='k', lw=1, label='Pathologist Annotations'),
        matplotlib.lines.Line2D([0], [0], color='orange', lw=2, linestyle='--', label='Candidate Regions')
    ]
    ax.legend(handles=legend_elements, loc='upper right', bbox_to_anchor=(1.15, 1))
    
    plt.title(f"{donor} - Known vs Unannotated Candidates")
    plt.tight_layout()
    plt.savefig(out_path, dpi=200, bbox_inches='tight')
    plt.close()


def process_donor(entry: SampleEntry, preds_dir: Path, out_dir: Path):
    preds_file = preds_dir / f"{entry.folder}_tile_predictions.csv"
    if not preds_file.exists():
        return
        
    print(f"Overlaying {entry.folder}...")
    df = pd.read_csv(preds_file)
    
    regions = None
    regions_file = preds_dir / f"{entry.folder}_candidate_regions.csv"
    if regions_file.exists():
        regions = pd.read_csv(regions_file).to_dict('records')
        
    try:
        bg_img, factor = get_thumbnail(entry)
    except FileNotFoundError:
        print(f"  Skipping: TIFF missing")
        return
        
    annotations = get_all_annotations(entry)
    
    out_prefix = out_dir / entry.folder
    out_prefix.mkdir(parents=True, exist_ok=True)
    
    # 1. 4-Class Heatmap
    plot_4class_heatmap(df, bg_img, factor, entry.folder, out_prefix / f"{entry.folder}_4class_heatmap.png")
    # 2. Explicit per-class probability maps for all classifier classes.
    for pred_class in CLASS_PROB_COLS:
        plot_class_probability_heatmap(
            df,
            bg_img,
            factor,
            entry.folder,
            pred_class,
            out_prefix / f"{entry.folder}_{CLASS_TAGS[pred_class]}_probability.png",
        )
    # 3. Low Confidence
    plot_low_confidence(df, bg_img, factor, entry.folder, out_prefix / f"{entry.folder}_low_confidence.png")
    # 4. Known vs Unannotated
    plot_known_vs_unannotated(df, regions, annotations, bg_img, factor, entry.folder, out_prefix / f"{entry.folder}_known_vs_unannotated.png")
    

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--samples", help="Comma-separated donor names")
    parser.add_argument("--preds-dir", default=str(DEFAULT_PREDS_DIR), help="Directory with donor prediction CSVs")
    parser.add_argument("--out-dir", default=str(DEFAULT_OUT_DIR), help="Directory for overlay figures")
    args = parser.parse_args()

    preds_dir = Path(args.preds_dir)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    
    if args.samples:
        wanted = [s.strip() for s in args.samples.split(",")]
        cohort = [by_folder(w) for w in wanted]
    else:
        cohort = [s for s in SAMPLES if s.has_registered_he]
        
    for entry in cohort:
        process_donor(entry, preds_dir, out_dir)
        
    print(f"\nSaved overlays to {out_dir}/")


if __name__ == "__main__":
    main()
