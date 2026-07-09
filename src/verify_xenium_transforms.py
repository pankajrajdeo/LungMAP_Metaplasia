#!/usr/bin/env python3
"""Transform Diagnostics QC

This script verifies the accuracy of the empiric affine transforms fitted between
the local registered H&E TIFF space and the global Xenium coordinate space.
It extracts the pixel centroids from the GeoJSON annotations and pairs them with
the average micron centroids from the Xenium cells partitioned by those same annotations,
logging R-squared and geometric residuals per donor for independent auditing.

Outputs:
  - outputs/IPF_GSE250346/molecular_validation/transform_diagnostics_qc.csv
"""
import csv
import json
import re
from collections import defaultdict
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
VALIDATION_DIR = ROOT / "outputs" / "IPF_GSE250346" / "molecular_validation"
TF_JSON_PATH = VALIDATION_DIR / "pixel_to_xenium_transforms.json"
GEOJSON_DIR = ROOT / "data" / "GSE250346" / "GSE250346_HE_annotations"
CELL_CSV = GEOJSON_DIR / "cells_partitioned_by_annotation.csv"
OUT_CSV = VALIDATION_DIR / "transform_diagnostics_qc.csv"


def get_base_id(s: str) -> str:
    # Extracts the core ID by removing common suffixes
    return re.sub(r'(LA|MA|LF|MF|MA2|MFB|B|A|C|2)$', '', s)

def extract_points(coords):
    if not isinstance(coords, list):
        return []
    if len(coords) == 2 and isinstance(coords[0], (int, float)) and isinstance(coords[1], (int, float)):
        return [coords]
    pts = []
    for c in coords:
        pts.extend(extract_points(c))
    return pts

def get_polygon_centroid(geojson_path: Path) -> tuple[float, float]:
    with open(geojson_path) as f:
        data = json.load(f)
    
    if data.get("type") == "FeatureCollection":
        coords = data["features"][0]["geometry"]["coordinates"]
    elif data.get("type") == "Feature":
        coords = data["geometry"]["coordinates"]
    else:
        coords = data.get("coordinates")
        
    pts = extract_points(coords)
    if not pts:
        return (0.0, 0.0)
        
    x_sum = sum(p[0] for p in pts)
    y_sum = sum(p[1] for p in pts)
    return (x_sum / len(pts), y_sum / len(pts))

def calculate_r_squared(y_true, y_pred):
    ss_res = np.sum((y_true - y_pred) ** 2)
    ss_tot = np.sum((y_true - np.mean(y_true)) ** 2)
    if ss_tot == 0:
        return 1.0
    return 1 - (ss_res / ss_tot)


def main():
    if not TF_JSON_PATH.exists():
        print("Missing transform JSON")
        return

    with open(TF_JSON_PATH) as f:
        transforms = json.load(f)

    print("Parsing Xenium cell centroids...")
    # sample -> annotation_type_instance -> list of (x, y)
    cell_coords = defaultdict(lambda: defaultdict(list))
    if CELL_CSV.exists():
        with open(CELL_CSV) as f:
            reader = csv.DictReader(f)
            for row in reader:
                sample = row["sample"]
                instance = row["annotation_type_instance"]
                x = float(row["x_centroid"])
                y = float(row["y_centroid"])
                cell_coords[sample][instance].append((x, y))

    # Calculate average micron centroids for each instance under the base ID mapping
    xenium_centroids = {}
    for sample, instances in cell_coords.items():
        base_sample = get_base_id(sample)
        if base_sample not in xenium_centroids:
            xenium_centroids[base_sample] = {}
        for inst, pts in instances.items():
            avg_x = sum(p[0] for p in pts) / len(pts)
            avg_y = sum(p[1] for p in pts) / len(pts)
            xenium_centroids[base_sample][inst] = (avg_x, avg_y)

    print("Parsing pixel GeoJSON centroids and matching...")
    results = []
    
    for donor, tform in transforms.items():
        base_donor = get_base_id(donor)
        sx, ox = tform["scale_x"], tform["offset_x"]
        sy, oy = tform["scale_y"], tform["offset_y"]
        
        # Gather all matching instances for this donor across all TMA folders (using exact donor folder name)
        donor_files = list(GEOJSON_DIR.glob(f"**/{donor}/*.geojson"))
        
        matches_true_x = []
        matches_true_y = []
        matches_pred_x = []
        matches_pred_y = []
        residuals = []
        
        for gf in donor_files:
            # File stem is exactly the instance name, e.g. "normal_alveoli_2" from "normal_alveoli_2.geojson"
            inst = gf.stem
            
            if base_donor in xenium_centroids and inst in xenium_centroids[base_donor]:
                    x_um_true, y_um_true = xenium_centroids[base_donor][inst]
                    x_px, y_px = get_polygon_centroid(gf)
                    
                    x_um_pred = x_px * sx + ox
                    y_um_pred = y_px * sy + oy
                    
                    matches_true_x.append(x_um_true)
                    matches_true_y.append(y_um_true)
                    matches_pred_x.append(x_um_pred)
                    matches_pred_y.append(y_um_pred)
                    
                    residual_distance = np.sqrt((x_um_pred - x_um_true)**2 + (y_um_pred - y_um_true)**2)
                    residuals.append(residual_distance)

        point_count = len(residuals)
        if point_count > 0:
            mean_res = np.mean(residuals)
            max_res = np.max(residuals)
            r2_x = calculate_r_squared(np.array(matches_true_x), np.array(matches_pred_x))
            r2_y = calculate_r_squared(np.array(matches_true_y), np.array(matches_pred_y))
            
            results.append({
                "donor": donor,
                "anchor_points_matched": point_count,
                "mean_residual_um": round(mean_res, 2),
                "max_residual_um": round(max_res, 2),
                "R2_X": round(r2_x, 5),
                "R2_Y": round(r2_y, 5)
            })
        else:
            results.append({
                "donor": donor,
                "anchor_points_matched": 0,
                "mean_residual_um": None,
                "max_residual_um": None,
                "R2_X": None,
                "R2_Y": None
            })

    # Save to CSV
    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_CSV, "w", newline="") as f:
        fields = ["donor", "anchor_points_matched", "mean_residual_um", "max_residual_um", "R2_X", "R2_Y"]
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(results)

    print(f"✅ Generated {OUT_CSV}")
    for r in results:
        print(f"   {r['donor']:12s} : n={r['anchor_points_matched']}  | err={r['mean_residual_um']}µm  | R²_x={r['R2_X']}")

if __name__ == "__main__":
    main()
