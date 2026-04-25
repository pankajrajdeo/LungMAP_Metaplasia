"""
Optional Preprocessing Ablation: Macenko Stain Normalization

Normalizes all QC-passed tiles to a consistent H&E staining appearance
using the Macenko method via torchstain.

This is not the default model input path. For the main classifier, use raw
QC-passed tiles from outputs/IPF_GSE250346/training/tiles/. Run this script only for a raw-vs-Macenko
ablation because a single-reference normalization can distort model inputs and
does not remove all donor/TMA effects.

Usage:
    conda activate lungmap
    python src/preprocessing/stain_normalize.py [--reference PATH]

Reads:   outputs/IPF_GSE250346/training/tiles/<class>/*.png + .../metadata.csv
Writes:  tiles_normalized/<class>/*.png + tiles_normalized/metadata.csv

Dependencies:
    pip install torchstain
"""

import os
import sys
import csv
import shutil
import argparse
from pathlib import Path
from collections import defaultdict

import numpy as np
from PIL import Image
from tqdm import tqdm

# ──────────────────────────────────────────────
# Configuration
# ──────────────────────────────────────────────

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
CLEAN_DIR = PROJECT_ROOT / "outputs" / "IPF_GSE250346" / "training" / "tiles"
NORM_DIR = PROJECT_ROOT / "outputs" / "IPF_GSE250346" / "training" / "tiles_normalized"


# ──────────────────────────────────────────────
# Reference tile selection
# ──────────────────────────────────────────────

def auto_select_reference(meta_rows: list, n_candidates: int = 50) -> Image.Image:
    """
    Automatically select a good reference tile for stain normalization.
    
    Criteria: a tile with median-level color values (not too dark, not too light)
    from the largest class to ensure it's representative tissue.
    """
    print("Auto-selecting reference tile...")
    
    class_counts = defaultdict(list)
    for r in meta_rows:
        class_counts[r["class"]].append(r)
    
    largest_class = max(class_counts, key=lambda k: len(class_counts[k]))
    candidates = class_counts[largest_class]
    
    rng = np.random.RandomState(42)
    sample_idx = rng.choice(len(candidates), min(n_candidates, len(candidates)), replace=False)
    
    means = []
    for idx in sample_idx:
        img = np.array(Image.open(candidates[idx]["filepath"]))
        means.append(img.mean())
    
    median_val = np.median(means)
    best_idx = sample_idx[np.argmin(np.abs(np.array(means) - median_val))]
    
    ref_path = candidates[best_idx]["filepath"]
    ref_img = Image.open(ref_path).convert("RGB")
    
    print(f"  Selected reference: {Path(ref_path).name}")
    print(f"  Class: {largest_class}")
    print(f"  Mean pixel: {np.array(ref_img).mean():.1f}")
    
    return ref_img


# ──────────────────────────────────────────────
# Main
# ──────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(description="Macenko Stain Normalization")
    parser.add_argument("--reference", type=str, default=None,
                        help="Path to a specific reference tile image")
    parser.add_argument("--input-dir", type=str, default=None,
                        help="Input tile directory (default: outputs/IPF_GSE250346/training/tiles/)")
    args = parser.parse_args()
    
    print("=" * 60)
    print("LungMAP Metaplasia — Stain Normalization (Step 3)")
    print("=" * 60)
    
    input_dir = Path(args.input_dir) if args.input_dir else CLEAN_DIR
    
    # Load metadata
    meta_path = input_dir / "metadata.csv"
    if not meta_path.exists():
        print(f"ERROR: metadata.csv not found at {meta_path}")
        print("Run tile_qc.py first.")
        sys.exit(1)
    
    with open(meta_path, "r") as f:
        reader = csv.DictReader(f)
        rows = list(reader)
    
    print(f"Input: {len(rows)} tiles from {input_dir}")
    
    # Select reference tile
    if args.reference:
        ref_img = Image.open(args.reference).convert("RGB")
        print(f"Using provided reference: {args.reference}")
    else:
        ref_img = auto_select_reference(rows)
    
    # Set up torchstain Macenko normalizer (numpy backend — no torch needed)
    from torchstain.numpy.normalizers import NumpyMacenkoNormalizer
    
    normalizer = NumpyMacenkoNormalizer()
    normalizer.fit(np.array(ref_img))
    print("Normalizer fitted to reference.\n")
    
    # Create output directories
    classes = set(r["class"] for r in rows)
    for cls in classes:
        (NORM_DIR / cls).mkdir(parents=True, exist_ok=True)
    
    # Normalize all tiles
    success = 0
    failed = 0
    skipped = 0
    normalized_rows = []
    
    for row in tqdm(rows, desc="Normalizing tiles"):
        src_path = Path(row["filepath"])
        dst_path = NORM_DIR / row["class"] / src_path.name
        
        try:
            img = np.array(Image.open(src_path).convert("RGB"))
            
            # Normalize
            result, _, _ = normalizer.normalize(img)
            result = result.astype(np.uint8)
            
            Image.fromarray(result).save(dst_path)
            
            row_copy = dict(row)
            row_copy["filepath"] = str(dst_path)
            normalized_rows.append(row_copy)
            success += 1
            
        except Exception as e:
            # If normalization fails (e.g. tile is too uniform),
            # copy the original tile unchanged
            try:
                shutil.copy2(src_path, dst_path)
                row_copy = dict(row)
                row_copy["filepath"] = str(dst_path)
                normalized_rows.append(row_copy)
                skipped += 1
            except:
                failed += 1
                tqdm.write(f"  FAILED: {src_path.name}: {e}")
    
    # Save metadata
    norm_meta = NORM_DIR / "metadata.csv"
    with open(norm_meta, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(normalized_rows)
    
    # Save reference image for reproducibility
    ref_save_path = NORM_DIR / "reference_tile.png"
    ref_img.save(ref_save_path)
    
    # Report
    print(f"\n{'=' * 60}")
    print("STAIN NORMALIZATION COMPLETE")
    print(f"{'=' * 60}")
    print(f"\nNormalized:  {success} tiles")
    print(f"Copied as-is: {skipped} tiles (normalization failed, kept original)")
    print(f"Failed:      {failed} tiles")
    print(f"Output:      {NORM_DIR}")
    print(f"Metadata:    {norm_meta}")
    print(f"Reference:   {ref_save_path}")
    
    print(f"\nClass distribution:")
    class_counts = defaultdict(int)
    for r in normalized_rows:
        class_counts[r["class"]] += 1
    for cls in sorted(class_counts.keys()):
        print(f"  {cls}: {class_counts[cls]}")


if __name__ == "__main__":
    main()
