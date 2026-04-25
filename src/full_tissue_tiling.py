"""
Full-Tissue Tiling — IPF Full-Tissue Discovery Pipeline (Script 2/4)

Tiles ALL tissue in the per-sample registered H&E TIFFs (not just inside
annotated polygons). Produces tiles for downstream embedding + classification
by the deployed tile-level classifier.

Key differences from tile_extraction.py (training data):
    - Grids the ENTIRE image, not just annotated polygons
    - No class labels (tiles are unlabeled)
    - No polygon-overlap gate
    - Records whether each tile overlaps any pathologist annotation
    - Output: outputs/IPF_GSE250346/full_tissue_inference/tiles/{donor}/tile_{x}_{y}.png + metadata.csv

Reuses:
    - RegisteredHE, is_tissue_tile, resolution logic from tile_extraction.py
    - LABEL_MAP, EXCLUDED_LABELS, find_registered_tif from tile_extraction.py
    - QC checks (brightness, blur) from tile_qc.py

Usage:
    python src/full_tissue_tiling.py --samples VUILD96MA   # test 1 donor
    python src/full_tissue_tiling.py                        # all 42 donors
"""

from __future__ import annotations

import argparse
import csv
import sys
import time
from pathlib import Path

import numpy as np
from PIL import Image
from shapely.geometry import box

# ── Add preprocessing dir to path so we can import tile_extraction helpers ──
_SCRIPT_DIR = Path(__file__).resolve().parent
_PREPROC_DIR = _SCRIPT_DIR / "preprocessing"
if str(_PREPROC_DIR) not in sys.path:
    sys.path.insert(0, str(_PREPROC_DIR))

from sample_gsm_map import SAMPLES, SampleEntry, by_folder
from tile_extraction import (
    ANNOTATION_DIR,
    DEFAULT_NATIVE_MPP,
    EXCLUDED_LABELS,
    LABEL_MAP,
    MIN_TISSUE_FRAC,
    REGISTERED_DIR,
    TARGET_MPP,
    TILE_SIZE,
    RegisteredHE,
    find_registered_tif,
    is_tissue_tile,
    load_geojson_polygon,
    parse_annotation_label,
)

Image.MAX_IMAGE_PIXELS = None

PROJECT_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_OUT_DIR = PROJECT_ROOT / "outputs" / "IPF_GSE250346" / "full_tissue_inference" / "tiles"

# QC thresholds (aligned with tile_qc.py)
MIN_MEAN_PIXEL = 20       # reject black tiles
MAX_MEAN_PIXEL = 230      # reject near-white glass
MIN_LAPLACIAN_VAR = 10.0  # reject blurry tiles


# ──────────────────────────────────────────────────────────────────────────────
# QC helpers
# ──────────────────────────────────────────────────────────────────────────────

def _laplacian_variance(arr: np.ndarray) -> float:
    """Laplacian variance as a sharpness metric."""
    if arr.ndim == 3:
        gray = (0.299 * arr[:, :, 0] + 0.587 * arr[:, :, 1]
                + 0.114 * arr[:, :, 2])
    else:
        gray = arr.astype(float)
    # 3×3 Laplacian kernel via convolution
    kernel = np.array([[0, 1, 0], [1, -4, 1], [0, 1, 0]], dtype=float)
    from scipy.ndimage import convolve
    lap = convolve(gray, kernel)
    return float(lap.var())


def passes_qc(arr: np.ndarray) -> bool:
    """Return True if tile passes brightness, tissue, and blur checks."""
    mean_px = arr.mean()
    if mean_px < MIN_MEAN_PIXEL:
        return False  # too dark (edge/out-of-bounds)
    if mean_px > MAX_MEAN_PIXEL:
        return False  # near-white glass
    if not is_tissue_tile(arr, threshold=MIN_TISSUE_FRAC):
        return False
    if _laplacian_variance(arr) < MIN_LAPLACIAN_VAR:
        return False  # blurry
    return True


# ──────────────────────────────────────────────────────────────────────────────
# Annotation overlap check
# ──────────────────────────────────────────────────────────────────────────────

def load_all_annotations(entry: SampleEntry) -> list[dict]:
    """Load all GeoJSON annotations for a donor, returning a list of dicts
    with polygon, original_label, supervised_class, and filename."""
    ann_dir = ANNOTATION_DIR / f"IPFTMA{entry.tma}_annotations" / entry.folder
    if not ann_dir.is_dir():
        return []

    annotations = []
    for gj in sorted(ann_dir.glob("*.geojson")):
        original_label = parse_annotation_label(gj.name)
        try:
            polygon = load_geojson_polygon(gj)
        except Exception:
            continue
        if polygon.is_empty or not polygon.is_valid:
            continue

        supervised_class = LABEL_MAP.get(original_label)
        # supervised_class is None if it's an excluded/unknown label

        annotations.append({
            "polygon": polygon,
            "original_label": original_label,
            "supervised_class": supervised_class,
            "filename": gj.name,
        })
    return annotations


def check_annotation_overlap(
    tile_box, annotations: list[dict]
) -> tuple[bool, str, str, float]:
    """Check if a tile bounding box overlaps any annotation polygon.

    Returns:
        in_any_annotation (bool)
        overlap_annotation_labels (str): comma-separated original labels
        overlap_supervised_class (str): supervised class if applicable, else ""
        overlap_fraction_max (float): max overlap fraction across all polygons
    """
    if not annotations:
        return False, "", "", 0.0

    tile_area = tile_box.area
    best_frac = 0.0
    labels = []
    sup_classes = []

    for ann in annotations:
        poly = ann["polygon"]
        if not tile_box.intersects(poly):
            continue
        overlap_area = tile_box.intersection(poly).area
        frac = overlap_area / tile_area
        if frac > 0.01:  # at least 1% overlap to count
            labels.append(ann["original_label"])
            if ann["supervised_class"]:
                sup_classes.append(ann["supervised_class"])
            best_frac = max(best_frac, frac)

    if not labels:
        return False, "", "", 0.0

    return (
        True,
        ",".join(sorted(set(labels))),
        sup_classes[0] if sup_classes else "",  # primary supervised class
        round(best_frac, 4),
    )


# ──────────────────────────────────────────────────────────────────────────────
# Main tiling logic
# ──────────────────────────────────────────────────────────────────────────────

def tile_full_tissue(
    entry: SampleEntry,
    out_dir: Path,
    *,
    target_mpp: float = TARGET_MPP,
    tile_size: int = TILE_SIZE,
) -> list[dict]:
    """Tile all tissue in one donor's registered H&E TIFF.

    Returns list of metadata dicts for each saved tile.
    """
    tif_path = find_registered_tif(entry)
    if tif_path is None:
        print(f"  [skip] no registered-HE TIFF for {entry.folder}")
        return []

    he = RegisteredHE(tif_path)
    scale = target_mpp / he.native_mpp
    tile_native = int(round(tile_size * scale))

    print(f"  TIFF:       {tif_path.name}")
    print(f"  Dimensions: {he.width} × {he.height}")
    print(f"  MPP:        native={he.native_mpp:.4f}  target={target_mpp:.3f}")
    print(f"  Tile:       {tile_native}px native → {tile_size}px output")

    # Load annotations for overlap checking
    annotations = load_all_annotations(entry)
    n_ann = len(annotations)
    n_supervised = sum(1 for a in annotations if a["supervised_class"])
    print(f"  Annotations: {n_ann} total, {n_supervised} supervised-class")

    # Create donor output directory
    donor_dir = out_dir / entry.folder
    donor_dir.mkdir(parents=True, exist_ok=True)

    # Grid across entire image
    n_x = (he.width + tile_native - 1) // tile_native
    n_y = (he.height + tile_native - 1) // tile_native
    total_positions = n_x * n_y
    print(f"  Grid:       {n_x} × {n_y} = {total_positions:,} positions")

    metadata = []
    n_skipped_qc = 0
    n_saved = 0

    for row in range(n_y):
        for col in range(n_x):
            x = col * tile_native
            y = row * tile_native

            # Read native-resolution tile
            try:
                img = he.read_region(x, y, tile_native, tile_native)
            except (ValueError, Exception):
                continue

            arr = np.asarray(img)

            # QC check
            if not passes_qc(arr):
                n_skipped_qc += 1
                continue

            # Resize to output tile size
            if tile_native != tile_size:
                img = img.resize((tile_size, tile_size), Image.LANCZOS)

            # Check annotation overlap
            tbox = box(x, y, x + tile_native, y + tile_native)
            in_ann, ann_labels, sup_class, max_frac = check_annotation_overlap(
                tbox, annotations)

            # Save tile
            tile_id = f"{entry.folder}_tile_{x}_{y}"
            tile_path = donor_dir / f"tile_{x}_{y}.png"
            img.save(tile_path)
            n_saved += 1

            metadata.append({
                "tile_id": tile_id,
                "donor": entry.folder,
                "gsm": entry.gsm,
                "tma": entry.tma,
                "x": x,
                "y": y,
                "tile_native_px": tile_native,
                "tile_output_px": tile_size,
                "target_mpp": target_mpp,
                "native_mpp": he.native_mpp,
                "in_any_annotation": in_ann,
                "overlap_annotation_labels": ann_labels,
                "overlap_supervised_class": sup_class,
                "overlap_fraction_max": max_frac,
                "filepath": str(tile_path.relative_to(out_dir)),
            })

    he.close()

    print(f"  Result:     {n_saved:,} tiles saved, "
          f"{n_skipped_qc:,} skipped (QC), "
          f"{total_positions - n_saved - n_skipped_qc:,} empty/error")
    n_in_ann = sum(1 for m in metadata if m["in_any_annotation"])
    n_novel = n_saved - n_in_ann
    print(f"  Overlap:    {n_in_ann:,} inside annotations, "
          f"{n_novel:,} unannotated")

    return metadata


def select_cohort(samples_arg: str | None) -> list[SampleEntry]:
    if samples_arg:
        wanted = [s.strip() for s in samples_arg.split(",") if s.strip()]
        return [by_folder(w) for w in wanted]
    return [s for s in SAMPLES if s.has_registered_he]


METADATA_FIELDS = [
    "tile_id", "donor", "gsm", "tma", "x", "y",
    "tile_native_px", "tile_output_px", "target_mpp", "native_mpp",
    "in_any_annotation", "overlap_annotation_labels",
    "overlap_supervised_class", "overlap_fraction_max",
    "filepath",
]


def main():
    parser = argparse.ArgumentParser(
        description="Tile all tissue in registered H&E TIFFs for inference.",
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument(
        "--samples", default=None,
        help="Comma-separated donor folder names (default: all 42)")
    parser.add_argument(
        "--out-dir", default=str(DEFAULT_OUT_DIR),
        help=f"Output directory (default: {DEFAULT_OUT_DIR})")
    parser.add_argument(
        "--target-mpp", type=float, default=TARGET_MPP,
        help=f"Target µm/px (default: {TARGET_MPP})")
    parser.add_argument(
        "--tile-size", type=int, default=TILE_SIZE,
        help=f"Output tile size in pixels (default: {TILE_SIZE})")
    args = parser.parse_args()

    cohort = select_cohort(args.samples)
    out_dir = Path(args.out_dir)
    if not out_dir.is_absolute():
        out_dir = PROJECT_ROOT / out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    if not REGISTERED_DIR.exists():
        print(f"ERROR: {REGISTERED_DIR} does not exist.\n"
              f"Run `python src/preprocessing/download_registered_he.py` first.",
              file=sys.stderr)
        sys.exit(2)

    print("=" * 60)
    print("FULL-TISSUE TILING")
    print("=" * 60)
    print(f"Donors:     {len(cohort)}")
    print(f"Output:     {out_dir}")
    print(f"Tile size:  {args.tile_size}px @ {args.target_mpp} µm/px")
    print(f"FOV:        {args.tile_size * args.target_mpp:.0f} µm")

    all_metadata: list[dict] = []
    t0 = time.time()

    for i, entry in enumerate(cohort, 1):
        print(f"\n{'─' * 60}")
        print(f"[{i}/{len(cohort)}] {entry.folder}  "
              f"(TMA{entry.tma}, {entry.gsm})")
        print(f"{'─' * 60}")

        donor_meta = tile_full_tissue(
            entry, out_dir,
            target_mpp=args.target_mpp,
            tile_size=args.tile_size)
        all_metadata.extend(donor_meta)

    # ── Write combined metadata CSV ──
    meta_csv = out_dir / "metadata.csv"
    with open(meta_csv, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=METADATA_FIELDS)
        writer.writeheader()
        writer.writerows(all_metadata)

    elapsed = time.time() - t0

    # ── Summary ──
    print(f"\n{'=' * 60}")
    print("TILING COMPLETE")
    print(f"{'=' * 60}")
    print(f"Total tiles: {len(all_metadata):,}")
    print(f"Metadata:    {meta_csv}")
    print(f"Time:        {elapsed / 60:.1f} min")

    # Per-donor summary
    from collections import Counter
    donor_counts = Counter(m["donor"] for m in all_metadata)
    n_annotated = sum(1 for m in all_metadata if m["in_any_annotation"])
    n_unannotated = len(all_metadata) - n_annotated

    print(f"\nAnnotated tiles:   {n_annotated:,}")
    print(f"Unannotated tiles: {n_unannotated:,}")

    print(f"\n  {'donor':<18s} {'tiles':>8s} {'in_ann':>8s} {'novel':>8s}")
    print(f"  {'─' * 44}")
    for donor in sorted(donor_counts):
        total = donor_counts[donor]
        in_ann = sum(1 for m in all_metadata
                     if m["donor"] == donor and m["in_any_annotation"])
        print(f"  {donor:<18s} {total:>8,d} {in_ann:>8,d} "
              f"{total - in_ann:>8,d}")


if __name__ == "__main__":
    main()
