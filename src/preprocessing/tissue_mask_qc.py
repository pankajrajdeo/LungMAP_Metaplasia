#!/usr/bin/env python3
"""
Tile Edge-Risk QC — boundary contamination risk assessment.

This script DOES NOT determine donor ownership. It classifies each tile's
spatial position into a geometric risk category based on proximity to the
registered-image boundary. The output is a risk annotation, not a correction.

Only Xenium transcript/cell density can anchor true donor ownership.
For the 12 IPF donors with downloaded transcripts, molecular anchoring
is possible. For the remaining 30 donors, only edge-risk flags are
available.

Risk categories:
  - he_tissue:   tile is away from the registered-image boundary
  - edge_risk:   tile is within N pixels of the registered-image boundary
  - uncertain:   registered image dimensions could not be resolved

Outputs:
  - all_tile_predictions.with_edge_risk.csv (sidecar, originals untouched)
  - edge_risk_summary.json

Does NOT output:
  - "corrected" tile counts
  - donor ownership assignments
  - "primary_core" vs "fragment" labels
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path
from collections import defaultdict

import tifffile

# ── Paths ──
ROOT = Path(__file__).resolve().parents[2]
REG_DIR = ROOT / "data" / "GSE250346" / "registered_tifs"
PRED_DIR = ROOT / "outputs" / "IPF_GSE250346" / "full_tissue_inference" / "predictions"
OUT_DIR = ROOT / "outputs" / "IPF_GSE250346" / "full_tissue_inference" / "tma_analysis"
OUT_DIR.mkdir(parents=True, exist_ok=True)

# ── Parameters ──
EDGE_BUFFER_PX = 300     # full-res pixels from image boundary to flag as edge_risk


def classify_tile_risk(
    x: int, y: int,
    tile_native_px: int,
    full_h: int, full_w: int,
) -> str:
    """Classify a tile's edge risk based purely on proximity to image boundary.

    Every tile in the prediction CSV already passed QC (brightness, tissue
    fraction, blur) during tiling, so it IS tissue. The only question we
    can answer from geometry alone is: is this tile near the image edge
    where adjacent-donor contamination could occur?

    Args:
        x, y: tile origin in full-res registered H&E pixel coordinates
        tile_native_px: tile size in full-res pixels
        full_h, full_w: full-res image dimensions

    Returns: 'edge_risk' or 'he_tissue'
    """
    at_edge = (
        x < EDGE_BUFFER_PX
        or y < EDGE_BUFFER_PX
        or (x + tile_native_px) > (full_w - EDGE_BUFFER_PX)
        or (y + tile_native_px) > (full_h - EDGE_BUFFER_PX)
    )
    return "edge_risk" if at_edge else "he_tissue"


# Donor name aliases: prediction CSV name → registered TIF name
# Some donors have MF/LF in predictions but MA/LA in TIF filenames
DONOR_ALIASES: dict[str, str] = {
    "TILD117MF": "TILD117MA",
    "TILD117LF": "TILD117LA",
    "TILD117MA2": "TILD117MA",  # GSM8505453
    "VUILD78MF": "VUILD78MA",
    "VUILD78LF": "VUILD78LA",
    "VUILD91MF": "VUILD91MA",
    "VUILD91LF": "VUILD91LA",
}


def find_reg_tif(donor: str) -> Path | None:
    """Find registered TIF for a donor, trying aliases if needed."""
    names_to_try = [donor]
    if donor in DONOR_ALIASES:
        names_to_try.append(DONOR_ALIASES[donor])

    for name in names_to_try:
        for f in REG_DIR.iterdir():
            if name in f.name and f.suffix in (".tif", ".tiff"):
                return f
    return None


def get_donor_dimensions(donor: str) -> tuple[int, int]:
    """Get registered TIFF dimensions without reading the image into RAM."""
    reg_path = find_reg_tif(donor)
    if reg_path is None:
        return 0, 0

    with tifffile.TiffFile(str(reg_path)) as t:
        full_h, full_w = t.pages[0].shape[0], t.pages[0].shape[1]
    return full_h, full_w


def main():
    print("=" * 60)
    print("TILE EDGE-RISK QC (not donor ownership)")
    print("=" * 60)

    models = ["genbio_pathfm", "hoptimus_1", "virchow2"]

    # Cache donor dimensions (avoid re-reading TIFs)
    donor_cache: dict[str, tuple[int, int]] = {}
    summary_counts: dict[str, dict[str, int]] = {}

    for model_name in models:
        csv_in = PRED_DIR / model_name / "all_tile_predictions.csv"
        csv_out = PRED_DIR / model_name / "all_tile_predictions.with_edge_risk.csv"

        if not csv_in.exists():
            print(f"  {model_name}: input CSV not found, skipping")
            continue

        with open(csv_in) as f:
            reader = csv.DictReader(f)
            rows = list(reader)
            fieldnames = reader.fieldnames

        print(f"\n  {model_name}: {len(rows)} tiles")

        new_fieldnames = list(fieldnames) + ["edge_risk_status"]
        risk_counts = defaultdict(int)

        for row in rows:
            donor = row["donor"]
            x = int(row["x"])
            y = int(row["y"])
            tile_native = int(row["tile_native_px"])

            if donor not in donor_cache:
                donor_cache[donor] = get_donor_dimensions(donor)

            full_h, full_w = donor_cache[donor]

            if full_h == 0:
                row["edge_risk_status"] = "uncertain"
            else:
                # Edge risk = pure geometry (image boundary proximity)
                status = classify_tile_risk(x, y, tile_native, full_h, full_w)
                row["edge_risk_status"] = status

            risk_counts[row["edge_risk_status"]] += 1

        # Write sidecar CSV
        with open(csv_out, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=new_fieldnames)
            writer.writeheader()
            writer.writerows(rows)

        print(f"    Saved: {csv_out.name}")
        for status, count in sorted(risk_counts.items()):
            print(f"    {status}: {count} ({100*count/len(rows):.1f}%)")
        summary_counts[model_name] = dict(risk_counts)

    # Summary
    summary = {
        "description": "Edge-risk QC flags. NOT donor ownership. NOT corrected counts.",
        "edge_buffer_px": EDGE_BUFFER_PX,
        "categories": {
            "he_tissue": "Tile center on tissue, away from image boundary",
            "edge_risk": "Tile center on tissue BUT within edge buffer of image boundary",
            "uncertain": "Cannot determine from H&E alone",
        },
        "counts_by_model": summary_counts,
        "limitation": (
            "H&E geometry cannot prove donor ownership. "
            "Edge-risk tiles may be same-donor tissue or adjacent-donor contamination. "
            "Only molecular anchoring (Xenium transcripts) can confirm ownership."
        ),
    }
    summary_path = OUT_DIR / "edge_risk_qc_summary.json"
    with open(summary_path, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\n  Summary: {summary_path}")


if __name__ == "__main__":
    main()
