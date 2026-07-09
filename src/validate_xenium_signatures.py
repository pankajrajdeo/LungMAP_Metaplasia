#!/usr/bin/env python3
"""Molecular validation pipeline for LungMAP Metaplasia.

Implemented modes:
  ipf-anchor : Summarize pathologist annotation regions by Xenium cell type.
  ipf-tiles  : Score high-confidence 3-model-concordant IPF tiles with
               qv-filtered Xenium marker transcript counts.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path
import csv
from collections import defaultdict, Counter

ROOT = Path(__file__).resolve().parent.parent

def run_ipf_anchor():
    print("=" * 60)
    print("GATE 1: IPF ANCHOR (Coordinate & Morphological Alignment)")
    print("=" * 60)
    
    cells_file = ROOT / "data" / "GSE250346" / "GSE250346_HE_annotations" / "cells_partitioned_by_annotation.csv"
    if not cells_file.exists():
        print(f"ERROR: Cells file not found at {cells_file.relative_to(ROOT)}.\n"
              "Please run `python src/download_xenium_validation_data.py --tier ipf-pilot` first.",
              file=sys.stderr)
        sys.exit(1)
        
    print(f"Loading {cells_file.name}...")
    
    ann_to_ct = defaultdict(Counter)
    global_ct = Counter()
    
    with open(cells_file, "r") as f:
        reader = csv.DictReader(f)
        for row in reader:
            ann = row["Annotation_Type"]
            ct = row["final_CT"]
            ann_to_ct[ann][ct] += 1
            global_ct[ct] += 1
            
    print("\nCell Type Distribution by Pathologist Annotation:")
    
    for ann in sorted(ann_to_ct.keys()):
        counts = ann_to_ct[ann]
        total_cells = sum(counts.values())
        print(f"\n── {ann} ── (Total cells: {total_cells:,})")
        
        # Sort by most common cell types in this annotation
        for ct, count in counts.most_common(7):
            pct = (count / total_cells) * 100
            print(f"  {pct:5.1f}% | {ct:30s} (n={count:,})")

    # Save detailed horizontal crosstab
    out_dir = ROOT / "outputs" / "IPF_GSE250346" / "molecular_validation"
    out_dir.mkdir(exist_ok=True, parents=True)
    out_file = out_dir / "ipf_anchor_crosstab_pct.csv"
    
    global_ct_sorted = [ct for ct, _ in global_ct.most_common()]
    
    with open(out_file, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["Annotation_Type"] + global_ct_sorted)
        for ann in sorted(ann_to_ct.keys()):
            row = [ann]
            total_cells = sum(ann_to_ct[ann].values())
            for ct in global_ct_sorted:
                pct = (ann_to_ct[ann][ct] / total_cells) * 100 if total_cells > 0 else 0
                row.append(f"{pct:.2f}")
            writer.writerow(row)
            
    print(f"\nDetailed percentage cross-tabulation saved to {out_file.relative_to(ROOT)}")


import gzip

MODEL_NAMES = ("genbio_pathfm", "hoptimus_1", "virchow2")
PRED_DIR = ROOT / "outputs" / "IPF_GSE250346" / "full_tissue_inference" / "predictions"
VALIDATION_DIR = ROOT / "outputs" / "IPF_GSE250346" / "molecular_validation"
TRANSCRIPT_DIR = ROOT / "data" / "GSE250346" / "molecular_validation" / "transcripts"

# --- Viral Shah squamous gene score (7/10 on Xenium panel) ---
# Full score: KRT5, KRT14, KRT6A, KRT17, HOPX*, SCEL*, TP63, AREG*, EREG, S100A9
# * = not in Xenium 343-gene panel
SQUAMOUS_SCORE_GENES = {"KRT5", "KRT14", "KRT6A", "KRT17", "TP63", "EREG", "S100A9"}

MARKERS_BY_CLASS = {
    "airway_epithelial_remodeling": {
        "KRT5", "KRT17", "KRT14", "KRT6A", "TP63", "MMP7", "MUC5B", "MUC5AC",
        "EREG", "S100A9",  # Added from Viral's squamous gene score
    },
    "fibrotic_remodeling": {
        "COL1A1", "COL1A2", "COL3A1", "FN1", "POSTN", "CTHRC1",
        "FAP", "ACTA2", "PDGFRA", "PDGFRB", "CTNNB1",
    },
    "preserved_alveoli": {"AGER", "SFTPC"},
    "normal_airway": {
        "FOXJ1", "SCGB1A1", "SCGB3A2", "MUC5AC", "MUC5B",
        "KRT8", "KRT18", "SOX9", "MSLN",  # Extended with epithelial score genes
    },
}
ALL_MARKERS = sorted(set().union(*MARKERS_BY_CLASS.values()))
HIGH_CONF_THRESHOLD = 0.70


def transcript_path_for_donor(donor: str) -> Path | None:
    """Return local transcript CSV for a donor, if staged."""
    for f in TRANSCRIPT_DIR.glob("*.csv.gz"):
        if donor in f.name:
            return f
    return None


def is_real_qv20_transcript(row: dict) -> bool:
    """Apply GSE250346 transcript filtering recommended by the dataset README."""
    try:
        if float(row.get("qv", 0.0)) < 20.0:
            return False
    except ValueError:
        return False

    gene = row.get("feature_name", "")
    return not gene.startswith((
        "NegControlProbe",
        "NegControlCodeword",
        "UnassignedCodeword",
    ))


def load_transcripts_for_donor(donor: str):
    """Yield (x, y, gene) for qv>=20 real transcripts from a donor file."""
    target_file = transcript_path_for_donor(donor)
    if target_file is None:
        return

    with gzip.open(target_file, "rt") as f:
        reader = csv.DictReader(f)
        for row in reader:
            if not is_real_qv20_transcript(row):
                continue
            yield float(row["x_location"]), float(row["y_location"]), row["feature_name"]


def load_model_predictions() -> dict[str, dict[str, dict]]:
    """Load sidecar prediction CSVs, falling back to original CSVs if needed."""
    predictions: dict[str, dict[str, dict]] = {}
    for model_name in MODEL_NAMES:
        sidecar = PRED_DIR / model_name / "all_tile_predictions.with_edge_risk.csv"
        original = PRED_DIR / model_name / "all_tile_predictions.csv"
        csv_path = sidecar if sidecar.exists() else original
        if not csv_path.exists():
            raise FileNotFoundError(f"Missing prediction CSV for {model_name}: {csv_path}")

        with open(csv_path, "r") as f:
            predictions[model_name] = {
                row["tile_id"]: row for row in csv.DictReader(f)
            }
    return predictions


def select_concordant_targets() -> list[dict]:
    """Select high-confidence 3-model-concordant tile targets for all 4 classes."""
    predictions = load_model_predictions()
    common_tile_ids = set.intersection(
        *(set(rows) for rows in predictions.values())
    )

    targets = []
    for tile_id in sorted(common_tile_ids):
        rows = [predictions[m][tile_id] for m in MODEL_NAMES]
        classes = [r["pred_class"] for r in rows]
        if len(set(classes)) != 1:
            continue

        pred_class = classes[0]
        if pred_class not in MARKERS_BY_CLASS:
            continue

        mean_prob = sum(float(r["max_prob"]) for r in rows) / len(rows)
        if mean_prob < HIGH_CONF_THRESHOLD:
            continue

        base = rows[0]
        targets.append({
            "tile_id": tile_id,
            "donor": base["donor"],
            "pred_class": pred_class,
            "annotation_status": (
                "pathologist_overlap"
                if base["in_any_annotation"].lower() == "true"
                else "novel"
            ),
            "edge_risk_status": base.get("edge_risk_status", ""),
            "mean_model_prob": mean_prob,
            "x": int(float(base["x"])),
            "y": int(float(base["y"])),
            "tile_native_px": int(float(base["tile_native_px"])),
            "native_mpp": float(base["native_mpp"]),
        })

    return targets

def load_pixel_to_xenium_transforms() -> dict[str, dict]:
    """Load per-donor affine transforms: µm = px * scale + offset.

    These were fitted by matching geojson polygon centroids (pixel coords)
    to cell centroids from cells_partitioned_by_annotation.csv (Xenium µm).
    """
    import json
    tf_path = VALIDATION_DIR / "pixel_to_xenium_transforms.json"
    if not tf_path.exists():
        raise FileNotFoundError(
            f"Missing {tf_path.relative_to(ROOT)}. "
            "Run the transform fitting script first."
        )
    with open(tf_path) as f:
        return json.load(f)


def run_ipf_tiles():
    print("=" * 60)
    print("GATE 2: IPF TILES (Biomarker Transcript Validation)")
    print("=" * 60)

    # Load per-donor coordinate transforms
    transforms = load_pixel_to_xenium_transforms()
    print(f"Loaded pixel→Xenium transforms for {len(transforms)} donors")

    print("Finding high-confidence 3-model-concordant targets across all 4 classes...")

    targets = select_concordant_targets()
    candidates = defaultdict(list)
    skipped_no_tx = 0
    skipped_no_transform = 0
    for target in targets:
        donor = target["donor"]
        if transcript_path_for_donor(donor) is None:
            skipped_no_tx += 1
            continue
        if donor not in transforms:
            skipped_no_transform += 1
            continue
        candidates[donor].append(target)

    if not candidates:
        print("No targets with both transcript files and coordinate transforms found.")
        sys.exit(0)

    total_candidates = sum(len(tiles) for tiles in candidates.values())
    print(
        f"Found {total_candidates} targets across {len(candidates)} donors "
        f"(skipped: {skipped_no_tx} no transcripts, "
        f"{skipped_no_transform} no transform)"
    )

    VALIDATION_DIR.mkdir(exist_ok=True, parents=True)
    out_file = VALIDATION_DIR / "ipf_tiles_marker_counts.csv"

    with open(out_file, "w", newline="") as f_out:
        fieldnames = [
            "tile_id", "donor", "pred_class", "annotation_status",
            "edge_risk_status", "mean_model_prob", "total_qv20_transcripts",
            "transcript_overlap_status", "class_marker_count",
            "class_marker_per_1k_transcripts",
            "x_xenium_um", "y_xenium_um", "tile_w_um", "tile_h_um",
        ] + ALL_MARKERS
        writer = csv.DictWriter(f_out, fieldnames=fieldnames)
        writer.writeheader()

        for donor, tiles in candidates.items():
            tf = transforms[donor]
            sx, ox = tf["scale_x"], tf["offset_x"]
            sy, oy = tf["scale_y"], tf["offset_y"]
            print(f"\nProcessing {donor}: {len(tiles)} tiles "
                  f"(scale=({sx:.4f},{sy:.4f}) offset=({ox:.0f},{oy:.0f}))")

            # Convert tile pixel coords to Xenium µm
            for t in tiles:
                t["x_um"] = t["x"] * sx + ox
                t["y_um"] = t["y"] * sy + oy
                t["w_um"] = t["tile_native_px"] * sx
                t["h_um"] = t["tile_native_px"] * sy

            tile_counts = {t["tile_id"]: Counter() for t in tiles}
            total_transcripts = Counter()

            # Scan transcripts (already in Xenium µm)
            records_parsed = 0
            matched = 0
            for tx, ty, gene in load_transcripts_for_donor(donor):
                records_parsed += 1
                if records_parsed % 5_000_000 == 0:
                    print(f"  ... {records_parsed:,} transcripts, {matched:,} in-tile ...")

                for t in tiles:
                    if (t["x_um"] <= tx < t["x_um"] + t["w_um"]
                            and t["y_um"] <= ty < t["y_um"] + t["h_um"]):
                        total_transcripts[t["tile_id"]] += 1
                        matched += 1
                        if gene in ALL_MARKERS:
                            tile_counts[t["tile_id"]][gene] += 1

            n_overlap = sum(1 for t in tiles if total_transcripts[t["tile_id"]] > 0)
            print(f"  Scanned {records_parsed:,} transcripts, "
                  f"{n_overlap}/{len(tiles)} tiles have transcript overlap")

            for t in tiles:
                marker_count = sum(
                    tile_counts[t["tile_id"]][gene]
                    for gene in MARKERS_BY_CLASS[t["pred_class"]]
                )
                total = total_transcripts[t["tile_id"]]
                row = {
                    "tile_id": t["tile_id"],
                    "donor": donor,
                    "pred_class": t["pred_class"],
                    "annotation_status": t["annotation_status"],
                    "edge_risk_status": t["edge_risk_status"],
                    "mean_model_prob": f"{t['mean_model_prob']:.4f}",
                    "total_qv20_transcripts": total,
                    "transcript_overlap_status": (
                        "has_transcripts" if total else "no_transcript_overlap"
                    ),
                    "class_marker_count": marker_count,
                    "class_marker_per_1k_transcripts": (
                        f"{1000 * marker_count / total:.4f}" if total else ""
                    ),
                    "x_xenium_um": f"{t['x_um']:.3f}",
                    "y_xenium_um": f"{t['y_um']:.3f}",
                    "tile_w_um": f"{t['w_um']:.3f}",
                    "tile_h_um": f"{t['h_um']:.3f}",
                }
                for gene in ALL_MARKERS:
                    row[gene] = tile_counts[t["tile_id"]][gene]
                writer.writerow(row)

    print(f"\nCompleted. Marker counts saved to {out_file.relative_to(ROOT)}")


def main():
    parser = argparse.ArgumentParser(description="Molecular Validation and Anchoring CLI")
    parser.add_argument("--mode", choices=("ipf-anchor", "ipf-tiles"),
                        help="Same modes as the `ipf-anchor` / `ipf-tiles` subcommands (legacy single-arg form).")
    subparsers = parser.add_subparsers(dest="subcommand")
    
    # Gate 1
    anchor_parser = subparsers.add_parser(
        "ipf-anchor", 
        help="Validate that physical Pathologist boundaries anchor correctly to expected biological cell types in Xenium space."
    )
    
    # Gate 2
    tiles_parser = subparsers.add_parser(
        "ipf-tiles", 
        help="Measure qv-filtered marker transcript counts inside concordant AI tile targets."
    )
    
    args = parser.parse_args()
    mode = args.mode or args.subcommand
    if mode is None:
        parser.error("choose a mode via subcommand or --mode")

    if mode == "ipf-anchor":
        run_ipf_anchor()
    elif mode == "ipf-tiles":
        run_ipf_tiles()


if __name__ == "__main__":
    main()
