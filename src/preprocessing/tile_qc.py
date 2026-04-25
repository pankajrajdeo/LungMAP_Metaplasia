"""
Step 2 of Preprocessing: Tile Quality Control

Scans all extracted tiles and removes those that fail quality checks:
  - Black tiles (out-of-bounds reads from TMA edges)
  - Near-white tiles (glass/background that slipped through)
  - Blurry / out-of-focus tiles
  - Tiles with insufficient tissue content

Usage:
    conda activate lungmap
    python src/preprocessing/tile_qc.py [--dry-run]

Reads:   outputs/IPF_GSE250346/training/tiles_raw/<class>/*.png + .../metadata.csv
Writes:  outputs/IPF_GSE250346/training/tiles/<class>/*.png + .../metadata.csv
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
TILES_DIR = PROJECT_ROOT / "outputs" / "IPF_GSE250346" / "training" / "tiles_raw"
CLEAN_DIR = PROJECT_ROOT / "outputs" / "IPF_GSE250346" / "training" / "tiles"

# QC thresholds
MIN_MEAN_PIXEL = 20       # reject black/out-of-bounds tiles
MAX_MEAN_PIXEL = 230      # reject near-white glass/background
MIN_TISSUE_FRAC = 0.10    # ≥10% non-background pixels. Lowered from 0.50 —
                          # airspace-dominated lung morphology (normal alveoli,
                          # microscopic honeycombing) has ~15–25% solid-tissue
                          # even on valid tiles. Must stay in sync with
                          # tile_extraction.MIN_TISSUE_FRAC.
MIN_LAPLACIAN_VAR = 10.0  # reject blurry tiles


# ──────────────────────────────────────────────
# QC functions
# ──────────────────────────────────────────────

def compute_tissue_fraction(img_arr: np.ndarray) -> float:
    """Fraction of pixels that are tissue (not white background)."""
    if img_arr.ndim == 3:
        background = np.all(img_arr > 220, axis=2)
    else:
        background = img_arr > 220
    return 1.0 - (background.sum() / background.size)


def compute_laplacian_variance(img_arr: np.ndarray) -> float:
    """Laplacian variance as a focus/sharpness metric."""
    # Convert to grayscale
    if img_arr.ndim == 3:
        gray = 0.299 * img_arr[:,:,0] + 0.587 * img_arr[:,:,1] + 0.114 * img_arr[:,:,2]
    else:
        gray = img_arr.astype(float)
    
    # Simple Laplacian kernel
    from scipy.ndimage import laplace
    lap = laplace(gray)
    return lap.var()


def check_tile(img_arr: np.ndarray) -> tuple:
    """
    Run all QC checks on a tile.
    
    Returns:
        (pass: bool, reason: str or None)
    """
    mean_pixel = img_arr.mean()
    
    # Check 1: Black tile (out-of-bounds)
    if mean_pixel < MIN_MEAN_PIXEL:
        return False, "black_oob"
    
    # Check 2: Near-white tile (glass/background)
    if mean_pixel > MAX_MEAN_PIXEL:
        return False, "white_background"
    
    # Check 3: Tissue fraction
    tissue_frac = compute_tissue_fraction(img_arr)
    if tissue_frac < MIN_TISSUE_FRAC:
        return False, "low_tissue"
    
    # Check 4: Blur/focus
    lap_var = compute_laplacian_variance(img_arr)
    if lap_var < MIN_LAPLACIAN_VAR:
        return False, "blurry"
    
    return True, None


# ──────────────────────────────────────────────
# Main
# ──────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(description="Tile Quality Control")
    parser.add_argument("--dry-run", action="store_true", 
                        help="Only report stats, don't copy tiles")
    args = parser.parse_args()
    
    print("=" * 60)
    print("LungMAP Metaplasia — Tile Quality Control (Step 2)")
    print("=" * 60)
    
    # Load metadata
    meta_path = TILES_DIR / "metadata.csv"
    if not meta_path.exists():
        print(f"ERROR: metadata.csv not found at {meta_path}")
        print("Run tile_extraction.py first.")
        sys.exit(1)
    
    with open(meta_path, "r") as f:
        reader = csv.DictReader(f)
        rows = list(reader)
    
    # Add filepath if not present in metadata
    for row in rows:
        if "filepath" not in row or not row["filepath"]:
            row["filepath"] = str(TILES_DIR / row["class"] / f"{row['tile_id']}.png")
    
    print(f"Input: {len(rows)} tiles from {meta_path}")
    
    # Create output directories
    if not args.dry_run:
        classes = set(r["class"] for r in rows)
        for cls in classes:
            (CLEAN_DIR / cls).mkdir(parents=True, exist_ok=True)
    
    # QC loop
    passed = []
    fail_reasons = defaultdict(int)
    fail_by_class = defaultdict(lambda: defaultdict(int))
    
    for row in tqdm(rows, desc="QC checking tiles"):
        filepath = Path(row["filepath"])
        
        if not filepath.exists():
            fail_reasons["file_missing"] += 1
            continue
        
        img = np.array(Image.open(filepath))
        ok, reason = check_tile(img)
        
        if ok:
            passed.append(row)
            
            if not args.dry_run:
                # Copy to clean directory
                dst = CLEAN_DIR / row["class"] / filepath.name
                shutil.copy2(filepath, dst)
                # Update filepath in metadata
                row["filepath"] = str(dst)
        else:
            fail_reasons[reason] += 1
            fail_by_class[row["class"]][reason] += 1
    
    # Save clean metadata
    if not args.dry_run and passed:
        clean_meta = CLEAN_DIR / "metadata.csv"
        with open(clean_meta, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=rows[0].keys())
            writer.writeheader()
            writer.writerows(passed)
        print(f"\nClean metadata saved: {clean_meta}")
    
    # Report
    print(f"\n{'=' * 60}")
    print("QC RESULTS")
    print(f"{'=' * 60}")
    print(f"\nInput tiles:   {len(rows)}")
    print(f"Passed QC:     {len(passed)} ({100*len(passed)/len(rows):.1f}%)")
    print(f"Failed QC:     {len(rows) - len(passed)} ({100*(len(rows)-len(passed))/len(rows):.1f}%)")
    
    print(f"\nFailure breakdown:")
    for reason, count in sorted(fail_reasons.items(), key=lambda x: -x[1]):
        print(f"  {reason}: {count}")
    
    print(f"\nFailures by class:")
    for cls in sorted(fail_by_class.keys()):
        total_cls = sum(1 for r in rows if r["class"] == cls)
        fails = fail_by_class[cls]
        total_fail = sum(fails.values())
        print(f"  {cls}: {total_fail}/{total_cls} failed ({100*total_fail/total_cls:.1f}%)")
        for reason, count in fails.items():
            print(f"    {reason}: {count}")
    
    print(f"\nClean class distribution:")
    class_counts = defaultdict(int)
    for r in passed:
        class_counts[r["class"]] += 1
    for cls in sorted(class_counts.keys()):
        print(f"  {cls}: {class_counts[cls]}")
    
    if args.dry_run:
        print("\n[DRY RUN] No tiles were copied. Remove --dry-run to execute.")


if __name__ == "__main__":
    main()
