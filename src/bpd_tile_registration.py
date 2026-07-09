#!/usr/bin/env python3
"""BPD Tile-to-PDL Registration

Assigns each whole-TMA BPD tile to its donor PDL ID by solving the
Xenium-lasso → SVS-pixel coordinate transform and performing
point-in-polygon containment tests.

Usage:
    python src/bpd_tile_registration.py

Outputs (under outputs/BPD_GSE297945/molecular_validation/):
    bpd_tile_pdl_assignments.csv     — per-tile PDL assignment table
    bpd_tile_registration_qc.csv     — per-PDL assignment summary stats
    registration_qc_slide1.png       — visual overlay of assignments
    registration_qc_slide2.png       — visual overlay of assignments
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.path import Path as MplPath
from matplotlib.patches import Polygon as MplPolygon
from matplotlib.collections import PatchCollection

# ---------------------------------------------------------------------------
# Selection-name → PDL-ID mapping
# Built from cross-referencing lasso selection names with cell_stats filenames
# ---------------------------------------------------------------------------
SELECTION_TO_PDL: dict[str, str] = {
    # Mapping derived from cell_stats file headers:
    #   PDLxxx_slideN_cell_stats.csv → #Selection name: <selection>
    # slide1 selections
    "s1_FL16_1_06_27_2024":       "PDL001",
    "s1_FL18_5_06_27_2024":       "PDL002",
    "s1_BL01122023_06_27_2024":   "PDL003",
    "s1_BL070523_06_27_2024":     "PDL004",
    # PDL005 has no slide1 core
    "s1_BL122822_06_27_2024":     "PDL007",
    "s1_4moCT27_06_27_2024":      "PDL008",
    "s1_BL091922.B_06_27_2024":   "PDL010",  # note: file says "s1_" prefix despite naming pattern
    "s2_BL091922.B_06_27_2024":   "PDL010",  # note: named s2_ but appears in slide1 lasso file
    "s1_BL04212023_06_27_2024":   "PDL011",
    "s1_BL04282023_06_27_2024":   "PDL012",
    "s1_BL092222_06_27_2024":     "PDL013",
    "s1_BL4172023_06_27_2024":    "PDL014",
    "s1_BL041822_06_27_2024":     "PDL016",
    # slide2 selections
    "s2_FL16_1_06_27_2024":       "PDL001",
    "s2_FL18_5_06_27_2024":       "PDL002",
    "s2_BL01122023_06_27_2024":   "PDL003",
    "s2_BL070523_06_27_2024":     "PDL004",
    "s2_BL10322_06_27_2024":      "PDL005",
    "s2_BL122822_06_27_2024":     "PDL007",
    "s2_4mo27_06_27_2024":        "PDL008",
    "s2_BL091922.B_06_27_2024":   "PDL010",
    "s2_BL04212023_06_27_2024":   "PDL011",
    "s2_BL04282023_06_27_2024":   "PDL012",
    "s2_BL092222_06_27_2024":     "PDL013",
    "s2_BL4172023_06_27_2024":    "PDL014",
    "s2_BL041822_06_27_2024":     "PDL016",
    "s2_BPD03_06_27_2024":        "PDL017",
}


def parse_lasso_file(path: str | Path) -> dict[str, list[tuple[float, float]]]:
    """Parse a Xenium Explorer lasso-coordinates CSV into selection → [(x,y)]."""
    selections: dict[str, list[tuple[float, float]]] = defaultdict(list)
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith("#") or line.startswith("Selection"):
                continue
            parts = line.split(",")
            if len(parts) >= 3:
                sel = parts[0]
                # Skip malformed rows (e.g. area comment lines parsed as data)
                if sel.startswith('"') or sel.startswith("'"):
                    continue
                x, y = float(parts[1]), float(parts[2])
                selections[sel].append((x, y))
    return dict(selections)


def discover_transform(
    selections: dict[str, list[tuple[float, float]]],
    tile_cx: np.ndarray,
    tile_cy: np.ndarray,
    mpp: float,
) -> tuple[float, float]:
    """Find the best (offset_x, offset_y) in SVS pixel space for the
    swapped-axis transform:  svs_x = xen_y/mpp + Ox,  svs_y = xen_x/mpp + Oy.

    Uses a coarse-to-fine grid search maximising tiles inside any polygon.
    """
    def count_inside(ox: float, oy: float) -> int:
        total = 0
        for pts in selections.values():
            svs_pts = np.array([(y / mpp + ox, x / mpp + oy) for x, y in pts])
            path = MplPath(svs_pts)
            total += path.contains_points(np.column_stack([tile_cx, tile_cy])).sum()
        return total

    # Coarse search
    best = (0.0, 0.0, 0)
    for ox in range(0, 30000, 1000):
        for oy in range(-5000, 10000, 1000):
            n = count_inside(ox, oy)
            if n > best[2]:
                best = (ox, oy, n)

    # Fine search around coarse best
    cox, coy = best[0], best[1]
    for ox_d in range(-1500, 1600, 100):
        for oy_d in range(-1500, 1600, 100):
            n = count_inside(cox + ox_d, coy + oy_d)
            if n > best[2]:
                best = (cox + ox_d, coy + oy_d, n)

    return best[0], best[1]


def xen_to_svs(
    xen_x: float, xen_y: float, mpp: float, offset_x: float, offset_y: float,
) -> tuple[float, float]:
    """Convert Xenium µm → SVS pixel (swapped-axis transform)."""
    return xen_y / mpp + offset_x, xen_x / mpp + offset_y


def assign_tiles(
    selections: dict[str, list[tuple[float, float]]],
    tile_cx: np.ndarray,
    tile_cy: np.ndarray,
    tile_ids: np.ndarray,
    mpp: float,
    offset_x: float,
    offset_y: float,
) -> pd.DataFrame:
    """Assign each tile to a PDL via point-in-polygon."""
    # Build polygon paths in SVS pixel space
    poly_paths: list[tuple[str, str, MplPath, np.ndarray]] = []
    for sel, pts in selections.items():
        pdl = SELECTION_TO_PDL.get(sel, "unknown")
        svs_pts = np.array([xen_to_svs(x, y, mpp, offset_x, offset_y) for x, y in pts])
        path = MplPath(svs_pts)
        poly_paths.append((sel, pdl, path, svs_pts))

    # Test each tile
    records = []
    for i in range(len(tile_cx)):
        matches = []
        for sel, pdl, path, _ in poly_paths:
            if path.contains_point((tile_cx[i], tile_cy[i])):
                matches.append((sel, pdl))
        if len(matches) == 0:
            records.append({
                "tile_id": tile_ids[i],
                "pdl_id": "unassigned",
                "selection": "",
                "status": "unassigned",
                "n_matches": 0,
            })
        elif len(matches) == 1:
            records.append({
                "tile_id": tile_ids[i],
                "pdl_id": matches[0][1],
                "selection": matches[0][0],
                "status": "assigned",
                "n_matches": 1,
            })
        else:
            # Ambiguous — multiple polygons contain the tile
            pdls = list(set(m[1] for m in matches))
            records.append({
                "tile_id": tile_ids[i],
                "pdl_id": pdls[0] if len(pdls) == 1 else "ambiguous",
                "selection": ";".join(m[0] for m in matches),
                "status": "assigned" if len(pdls) == 1 else "ambiguous",
                "n_matches": len(matches),
            })
    return pd.DataFrame(records)


def plot_registration_qc(
    slide_name: str,
    tile_df: pd.DataFrame,
    assignments: pd.DataFrame,
    selections: dict[str, list[tuple[float, float]]],
    mpp: float,
    offset_x: float,
    offset_y: float,
    out_path: Path,
) -> None:
    """Generate a QC overlay showing tile positions coloured by PDL assignment."""
    fig, ax = plt.subplots(1, 1, figsize=(16, 10))
    ax.set_title(f"BPD {slide_name} — Tile-to-PDL Registration QC", fontsize=14)
    ax.set_xlabel("SVS X (pixels)")
    ax.set_ylabel("SVS Y (pixels)")

    # Merge tile metadata with assignments
    assign_cols = assignments[["tile_id", "pdl_id", "status"]].copy()
    assign_cols = assign_cols.rename(columns={"pdl_id": "assigned_pdl", "status": "assign_status"})
    merged = tile_df.merge(assign_cols, on="tile_id", how="left")
    merged["assigned_pdl"] = merged["assigned_pdl"].fillna("unassigned")

    # Unique PDLs for colour mapping
    pdls = sorted(merged["assigned_pdl"].dropna().unique())
    colour_map = {}
    cmap = plt.cm.get_cmap("tab20", max(len(pdls), 1))
    for i, pdl in enumerate(pdls):
        if pdl in ("unassigned", "ambiguous"):
            colour_map[pdl] = "gray" if pdl == "unassigned" else "red"
        else:
            colour_map[pdl] = cmap(i)

    # Plot tiles as scatter
    for pdl in pdls:
        sub = merged[merged["assigned_pdl"] == pdl]
        ax.scatter(
            sub["x"].values + 224,
            sub["y"].values + 224,
            c=[colour_map.get(pdl, "gray")],
            s=4,
            alpha=0.6,
            label=f"{pdl} ({len(sub)})",
        )

    # Overlay lasso polygons
    for sel, pts in selections.items():
        pdl = SELECTION_TO_PDL.get(sel, "unknown")
        svs_pts = [xen_to_svs(x, y, mpp, offset_x, offset_y) for x, y in pts]
        poly = MplPolygon(svs_pts, closed=True, fill=False, edgecolor="black", linewidth=1.5, linestyle="--")
        ax.add_patch(poly)
        cx = np.mean([p[0] for p in svs_pts])
        cy = np.mean([p[1] for p in svs_pts])
        ax.text(cx, cy, pdl, fontsize=7, ha="center", va="center", fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.2", fc="white", alpha=0.8))

    ax.invert_yaxis()
    ax.set_aspect("equal")
    ax.legend(fontsize=6, ncol=3, loc="upper right", markerscale=3)
    fig.tight_layout()
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved QC plot: {out_path}")


def validate_with_transcripts(
    assignments: pd.DataFrame,
    tile_df: pd.DataFrame,
    slide: str,
    mpp: float,
    offset_x: float,
    offset_y: float,
    transcript_dir: Path,
) -> pd.DataFrame:
    """Quick sanity check: for each assigned PDL, load a small transcript sample
    and verify transcripts fall near the assigned tiles."""
    import gzip

    records = []
    assigned = assignments[assignments["status"] == "assigned"]
    for pdl in sorted(assigned["pdl_id"].unique()):
        # Find matching transcript file
        slide_num = slide.replace("slide", "")
        pattern = f"*_{pdl}_slide{slide_num}_transcripts.csv.gz"
        matches = list(transcript_dir.glob(pattern))
        if not matches:
            records.append({"pdl_id": pdl, "slide": slide, "transcript_file": "NOT_FOUND",
                            "n_transcripts_sampled": 0, "pct_near_tiles": 0})
            continue

        # Sample first 10k transcripts
        xs, ys = [], []
        with gzip.open(matches[0], "rt") as f:
            header = f.readline().strip().split(",")
            xi = header.index('"x_location"')
            yi = header.index('"y_location"')
            for i, line in enumerate(f):
                if i >= 10000:
                    break
                parts = line.strip().split(",")
                xs.append(float(parts[xi]))
                ys.append(float(parts[yi]))

        # Convert transcript coords to SVS space
        svs_tx = np.array([xen_to_svs(x, y, mpp, offset_x, offset_y) for x, y in zip(xs, ys)])

        # Check how many transcripts are within 500px of any assigned tile
        pdl_tiles = tile_df[tile_df["tile_id"].isin(assigned[assigned["pdl_id"] == pdl]["tile_id"])]
        tile_centers = np.column_stack([pdl_tiles["x"].values + 224, pdl_tiles["y"].values + 224])

        if len(tile_centers) == 0 or len(svs_tx) == 0:
            records.append({"pdl_id": pdl, "slide": slide, "transcript_file": matches[0].name,
                            "n_transcripts_sampled": len(xs), "pct_near_tiles": 0})
            continue

        # For each transcript, compute min distance to any tile center
        near_count = 0
        for tx, ty in svs_tx:
            dists = np.sqrt((tile_centers[:, 0] - tx) ** 2 + (tile_centers[:, 1] - ty) ** 2)
            if dists.min() < 1000:  # within ~500µm
                near_count += 1

        pct = near_count / len(svs_tx) * 100
        records.append({"pdl_id": pdl, "slide": slide, "transcript_file": matches[0].name,
                        "n_transcripts_sampled": len(xs), "pct_near_tiles": round(pct, 1)})

    return pd.DataFrame(records)


def main() -> None:
    parser = argparse.ArgumentParser(description="BPD Tile-to-PDL Registration")
    parser.add_argument("--tile-meta", default="outputs/BPD_GSE297945/whole_tma_inference/tiles/metadata.csv")
    parser.add_argument("--lasso-dir", default="data/GSE297945/lasso_files")
    parser.add_argument("--transcript-dir", default="data/GSE297945/molecular_validation/transcripts")
    parser.add_argument("--out-dir", default="outputs/BPD_GSE297945/molecular_validation")
    args = parser.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    lasso_dir = Path(args.lasso_dir)
    transcript_dir = Path(args.transcript_dir)

    # Load tile metadata
    print("Loading tile metadata...")
    tiles = pd.read_csv(args.tile_meta)
    mpp = tiles["native_mpp"].iloc[0]
    print(f"  {len(tiles)} tiles, native_mpp={mpp}")

    all_assignments = []
    all_qc = []
    transform_record = {}

    for slide, lasso_file in [
        ("slide1", "slide1_coordinates.csv"),
        ("slide2", "slide2_coordinates.csv"),
    ]:
        print(f"\n{'='*60}")
        print(f"Processing {slide}...")
        print(f"{'='*60}")

        slide_tiles = tiles[tiles["slide"] == slide].copy()
        tile_cx = slide_tiles["x"].values + 224  # tile center
        tile_cy = slide_tiles["y"].values + 224

        # Parse lasso polygons
        selections = parse_lasso_file(lasso_dir / lasso_file)
        print(f"  {len(selections)} lasso selections")
        for sel in sorted(selections.keys()):
            pdl = SELECTION_TO_PDL.get(sel, "???")
            print(f"    {sel} → {pdl} ({len(selections[sel])} vertices)")

        # Discover transform
        print("\n  Discovering coordinate transform (coarse-to-fine search)...")
        offset_x, offset_y = discover_transform(selections, tile_cx, tile_cy, mpp)
        print(f"  Transform: svs_x = xen_y / {mpp} + {offset_x}")
        print(f"             svs_y = xen_x / {mpp} + {offset_y}")

        transform_record[slide] = {"mpp": mpp, "offset_x_px": offset_x, "offset_y_px": offset_y}

        # Assign tiles
        print("\n  Assigning tiles to PDL cores...")
        assignments = assign_tiles(
            selections, tile_cx, tile_cy,
            slide_tiles["tile_id"].values, mpp, offset_x, offset_y,
        )

        n_assigned = (assignments["status"] == "assigned").sum()
        n_unassigned = (assignments["status"] == "unassigned").sum()
        n_ambiguous = (assignments["status"] == "ambiguous").sum()
        print(f"  Results: {n_assigned} assigned, {n_unassigned} unassigned, {n_ambiguous} ambiguous")
        print(f"  Assignment rate: {n_assigned / len(assignments) * 100:.1f}%")

        # Per-PDL summary
        pdl_counts = assignments[assignments["status"] == "assigned"]["pdl_id"].value_counts().sort_index()
        print("\n  Per-PDL tile counts:")
        for pdl, count in pdl_counts.items():
            print(f"    {pdl}: {count} tiles")

        # QC plot
        print("\n  Generating QC plot...")
        plot_registration_qc(
            slide, slide_tiles, assignments, selections,
            mpp, offset_x, offset_y,
            out_dir / f"registration_qc_{slide}.png",
        )

        # Transcript validation (quick sanity check)
        print("\n  Validating with transcript coordinates...")
        tx_qc = validate_with_transcripts(
            assignments, slide_tiles, slide, mpp, offset_x, offset_y, transcript_dir,
        )
        if not tx_qc.empty:
            for _, row in tx_qc.iterrows():
                status = "✅" if row["pct_near_tiles"] > 50 else "⚠️" if row["pct_near_tiles"] > 20 else "❌"
                print(f"    {status} {row['pdl_id']}: {row['pct_near_tiles']}% transcripts near tiles")

        # Accumulate
        assignments["slide"] = slide
        all_assignments.append(assignments)
        qc_row = {
            "slide": slide,
            "n_tiles": len(slide_tiles),
            "n_assigned": n_assigned,
            "n_unassigned": n_unassigned,
            "n_ambiguous": n_ambiguous,
            "assignment_rate_pct": round(n_assigned / len(slide_tiles) * 100, 1),
            "offset_x_px": offset_x,
            "offset_y_px": offset_y,
            "n_pdls": len(pdl_counts),
        }
        all_qc.append(qc_row)
        if not tx_qc.empty:
            all_qc[-1]["mean_transcript_proximity_pct"] = round(tx_qc["pct_near_tiles"].mean(), 1)

    # Save combined outputs
    combined = pd.concat(all_assignments, ignore_index=True)
    out_csv = out_dir / "bpd_tile_pdl_assignments.csv"
    combined.to_csv(out_csv, index=False)
    print(f"\n✅ Saved tile assignments: {out_csv} ({len(combined)} rows)")

    qc_df = pd.DataFrame(all_qc)
    qc_csv = out_dir / "bpd_tile_registration_qc.csv"
    qc_df.to_csv(qc_csv, index=False)
    print(f"✅ Saved registration QC: {qc_csv}")

    # Save transform parameters
    transform_path = out_dir / "bpd_xenium_to_svs_transforms.json"
    with open(transform_path, "w") as f:
        json.dump(transform_record, f, indent=2)
    print(f"✅ Saved transforms: {transform_path}")

    # Final summary
    print(f"\n{'='*60}")
    print("REGISTRATION SUMMARY")
    print(f"{'='*60}")
    total_assigned = combined[combined["status"] == "assigned"]
    total_unassigned = combined[combined["status"] == "unassigned"]
    print(f"Total tiles: {len(combined)}")
    print(f"Assigned: {len(total_assigned)} ({len(total_assigned)/len(combined)*100:.1f}%)")
    print(f"Unassigned: {len(total_unassigned)} ({len(total_unassigned)/len(combined)*100:.1f}%)")
    print(f"Unique PDLs: {sorted(total_assigned['pdl_id'].unique())}")


if __name__ == "__main__":
    main()
