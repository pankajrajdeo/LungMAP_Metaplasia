#!/usr/bin/env python3
"""
GSE297945 whole-TMA unassigned tiling.

This script mirrors the IPF full-slide tiling contract, but for the neonatal
TMA SVS files. It intentionally does not assign PDL/sample IDs because the
Xenium-to-H&E registration is not validated yet.

Output:
  outputs/BPD_GSE297945/whole_tma_inference/tiles/
    metadata.csv
    GSE297945_slide1/tile_{x}_{y}.png
    GSE297945_slide2/tile_{x}_{y}.png

The metadata keeps exact SVS coordinates so tiles can be assigned to PDL
polygons later, after registration is solved.
"""

from __future__ import annotations

import argparse
import csv
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage
import tifffile


PROJECT_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = PROJECT_ROOT / "data" / "GSE297945"

# GSE297945 H&E SVS files.
SVS_FILES = {
    "slide1": DATA_DIR / "GSE297945_20231201_Xen0005123_PedTMA1_B1.svs",
    "slide2": DATA_DIR / "GSE297945_20231201_Xen0005297_PedTMA1_A1.svs",
}

# Match the deployed IPF full-slide tile contract.
TILE_SIZE = 448
NATIVE_MPP = 0.5029
TARGET_MPP = 0.5
THUMB_LEVEL = 3

DEFAULT_OUT_DIR = PROJECT_ROOT / "outputs" / "BPD_GSE297945" / "whole_tma_inference" / "tiles"
DEFAULT_MIN_THUMB_MASK_FRAC = 0.005
DEFAULT_MIN_STAIN_FRAC = 0.08

# Thumbnail-coordinate windows used only as coverage hints so pale lassoed
# samples are not missed. They are not reported as PDL/sample assignments.
MANUAL_THUMB_POLYGONS: dict[str, dict[str, list[tuple[float, float]]]] = {
    "slide1": {
        "PDL013": [(620, 230), (1015, 230), (1050, 485), (720, 520), (570, 390)],
        "PDL008": [(1090, 250), (1450, 260), (1425, 515), (1085, 500)],
        "PDL014": [(1475, 270), (1955, 265), (1985, 520), (1510, 510)],
        "PDL001": [(285, 590), (720, 570), (760, 900), (305, 900)],
        "PDL003": [(760, 520), (1090, 505), (1125, 880), (720, 890), (700, 650)],
        "PDL016": [(1120, 560), (1515, 555), (1570, 890), (1095, 900)],
        "PDL011": [(1640, 545), (2075, 540), (2115, 890), (1660, 900)],
        "PDL007": [(330, 965), (650, 950), (665, 1365), (300, 1365)],
        "PDL010": [(800, 1030), (1135, 1030), (1145, 1395), (810, 1395)],
        "PDL004": [(1110, 900), (1510, 905), (1535, 1240), (1090, 1250)],
        "PDL012": [(1455, 920), (1810, 920), (1815, 1260), (1460, 1270)],
        "PDL002": [(1900, 900), (2535, 900), (2560, 1370), (1910, 1375)],
    },
    "slide2": {
        "PDL007": [(145, 220), (585, 225), (600, 555), (175, 555), (120, 420)],
        "PDL010": [(600, 245), (1080, 245), (1120, 550), (615, 555)],
        "PDL001": [(1085, 250), (1450, 250), (1440, 500), (1080, 500)],
        "PDL012": [(1465, 250), (1745, 245), (1750, 500), (1480, 505)],
        "PDL002": [(1900, 245), (2220, 245), (2250, 500), (1920, 510)],
        "PDL003": [(270, 610), (640, 600), (675, 940), (245, 940)],
        "PDL004": [(655, 560), (915, 555), (930, 900), (650, 900)],
        "PDL016": [(930, 560), (1390, 555), (1390, 900), (930, 900)],
        "PDL011": [(1575, 580), (1915, 580), (1920, 935), (1575, 935)],
        "PDL017": [(1915, 575), (2360, 575), (2365, 935), (1920, 935)],
        "PDL013": [(300, 980), (760, 970), (765, 1370), (290, 1380)],
        "PDL008": [(770, 970), (1250, 970), (1260, 1385), (760, 1385)],
        "PDL014": [(1260, 940), (1590, 925), (1600, 1370), (1270, 1380)],
        "PDL005": [(1605, 940), (2375, 925), (2380, 1390), (1610, 1390)],
    },
}


METADATA_FIELDS = [
    "tile_id",
    "donor",
    "gsm",
    "tma",
    "pdl_id",
    "assignment_status",
    "slide",
    "svs_file",
    "x",
    "y",
    "tile_native_px",
    "tile_output_px",
    "target_mpp",
    "native_mpp",
    "coverage_source",
    "thumb_mask_fraction",
    "thumb_he_mask_fraction",
    "thumb_lasso_window_fraction",
    "tile_stain_fraction",
    "tile_clean_foreground_fraction",
    "tile_largest_component_px",
    "tile_largest_component_touches_edge",
    "tile_largest_component_edge_fraction",
    "tile_largest_component_bbox_width",
    "tile_largest_component_bbox_height",
    "tile_dark_fraction",
    "tile_very_dark_fraction",
    "in_any_annotation",
    "overlap_annotation_labels",
    "overlap_supervised_class",
    "overlap_fraction_max",
    "filepath",
]

REJECTION_FIELDS = [
    "donor",
    "slide",
    "svs_file",
    "x",
    "y",
    "reject_reason",
    "coverage_source",
    "thumb_mask_fraction",
    "thumb_he_mask_fraction",
    "thumb_lasso_window_fraction",
    "tile_stain_fraction",
    "tile_clean_foreground_fraction",
    "tile_largest_component_px",
    "tile_largest_component_touches_edge",
    "tile_largest_component_edge_fraction",
    "tile_largest_component_bbox_width",
    "tile_largest_component_bbox_height",
    "tile_dark_fraction",
    "tile_very_dark_fraction",
]


def load_level(svs_path: Path, level: int) -> np.ndarray:
    with tifffile.TiffFile(str(svs_path)) as tif:
        arr = tif.pages[level].asarray()
    if arr.ndim == 2:
        arr = np.repeat(arr[:, :, None], 3, axis=2)
    if arr.shape[2] == 4:
        arr = arr[:, :, :3]
    return arr


def _otsu_threshold(gray: np.ndarray) -> int:
    """Return Otsu threshold for an 8-bit grayscale image."""
    hist, _ = np.histogram(gray.ravel(), bins=256, range=(0, 256))
    hist = hist.astype(float)
    total = hist.sum()
    sum_total = np.dot(np.arange(256), hist)
    sum_bg = 0.0
    weight_bg = 0.0
    best_thresh = 0
    best_var = 0.0
    for t in range(256):
        weight_bg += hist[t]
        if weight_bg == 0:
            continue
        weight_fg = total - weight_bg
        if weight_fg == 0:
            break
        sum_bg += t * hist[t]
        mean_bg = sum_bg / weight_bg
        mean_fg = (sum_total - sum_bg) / weight_fg
        var_between = weight_bg * weight_fg * (mean_bg - mean_fg) ** 2
        if var_between > best_var:
            best_var = var_between
            best_thresh = t
    return best_thresh


def build_tissue_mask(thumb_rgb: np.ndarray) -> np.ndarray:
    """Build a permissive thumbnail H&E mask."""
    rgb = thumb_rgb.astype(float)
    maxc = rgb.max(axis=2)
    minc = rgb.min(axis=2)
    sat = (maxc - minc) / (maxc + 1e-6)
    gray = (
        0.299 * rgb[:, :, 0]
        + 0.587 * rgb[:, :, 1]
        + 0.114 * rgb[:, :, 2]
    ).astype(np.uint8)
    otsu = _otsu_threshold(gray)
    mask = (gray < min(235, max(otsu + 20, 190))) & (sat > 0.025)
    mask = ndimage.binary_opening(mask, structure=np.ones((3, 3)), iterations=1)
    mask = ndimage.binary_closing(mask, structure=np.ones((5, 5)), iterations=1)
    return ndimage.binary_fill_holes(mask)


def detect_tissue_islands(thumb_rgb: np.ndarray, min_area: int = 3500) -> dict[str, np.ndarray]:
    """Detect visible H&E tissue islands while dropping slide-edge tape bands."""
    tissue = build_tissue_mask(thumb_rgb)
    tissue = ndimage.binary_opening(tissue, structure=np.ones((2, 2)), iterations=1)
    lab, n_components = ndimage.label(tissue)

    islands: list[tuple[int, float, float, np.ndarray]] = []
    for i in range(1, n_components + 1):
        mask = lab == i
        area = int(mask.sum())
        if area < min_area:
            continue
        ys, xs = np.nonzero(mask)
        width = xs.max() - xs.min() + 1
        height = ys.max() - ys.min() + 1
        if width > thumb_rgb.shape[1] * 0.35 and height < thumb_rgb.shape[0] * 0.08:
            continue
        islands.append((area, float(xs.mean()), float(ys.mean()), mask))

    islands_sorted = sorted(islands, key=lambda item: (round(item[2] / 250), item[1]))
    return {f"region_{i:02d}": mask for i, (_, _, _, mask) in enumerate(islands_sorted, 1)}


def tile_stain_fraction(arr: np.ndarray) -> float:
    return tile_foreground_metrics(arr)["foreground_fraction"]


def tile_foreground_metrics(arr: np.ndarray) -> dict[str, float | int | bool]:
    """Measure foreground tissue structure in a tile.

    A low foreground fraction can be valid for sparse lung edges, but only if
    the foreground forms a real contiguous tissue edge. Isolated central blobs
    and specks are usually debris.
    """
    rgb = arr.astype(np.float32)
    maxc = rgb.max(axis=2)
    minc = rgb.min(axis=2)
    sat = (maxc - minc) / (maxc + 1e-6)
    gray = 0.299 * rgb[:, :, 0] + 0.587 * rgb[:, :, 1] + 0.114 * rgb[:, :, 2]
    # Neonatal lung pieces can be very pale after Xenium + H&E. Count weak
    # eosin/hematoxylin signal as tissue so lassoed low-stain samples are not
    # silently dropped.
    foreground = ((gray < 240) & (sat > 0.012)) | (gray < 230)
    cleaned = ndimage.binary_opening(foreground, structure=np.ones((2, 2)), iterations=1)
    lab, n_components = ndimage.label(cleaned)

    largest_px = 0
    touches_edge = False
    edge_fraction = 0.0
    bbox_width = 0
    bbox_height = 0
    if n_components:
        sizes = np.bincount(lab.ravel())[1:]
        largest_label = int(sizes.argmax() + 1)
        largest = lab == largest_label
        largest_px = int(sizes.max())
        ys, xs = np.nonzero(largest)
        touches_edge = bool(
            xs.min() == 0
            or ys.min() == 0
            or xs.max() == arr.shape[1] - 1
            or ys.max() == arr.shape[0] - 1
        )
        bbox_width = int(xs.max() - xs.min() + 1)
        bbox_height = int(ys.max() - ys.min() + 1)
        edge_pixels = np.r_[largest[0, :], largest[-1, :], largest[:, 0], largest[:, -1]]
        edge_fraction = float(edge_pixels.mean())

    return {
        "foreground_fraction": float(foreground.mean()),
        "clean_foreground_fraction": float(cleaned.mean()),
        "largest_component_px": largest_px,
        "largest_component_touches_edge": touches_edge,
        "largest_component_edge_fraction": edge_fraction,
        "largest_component_bbox_width": bbox_width,
        "largest_component_bbox_height": bbox_height,
        "dark_fraction": float((gray < 80).mean()),
        "very_dark_fraction": float((gray < 50).mean()),
    }


def passes_sensitive_qc(
    arr: np.ndarray,
    metrics: dict[str, float | int | bool],
    min_stain_frac: float,
) -> bool:
    """QC tuned for pale TMA lung tissue, not only dense adult IPF sections."""
    mean_px = float(arr.mean())
    if mean_px < 20 or mean_px > 252:
        return False

    if float(metrics["dark_fraction"]) > 0.35 or float(metrics["very_dark_fraction"]) > 0.20:
        return False

    stain_frac = float(metrics["foreground_fraction"])
    if stain_frac < min_stain_frac:
        return False

    if float(metrics["clean_foreground_fraction"]) < 0.05:
        return False

    largest_px = int(metrics["largest_component_px"])
    if largest_px < 500:
        return False

    # Sparse tiles are useful only when they capture a real tissue edge/network.
    # If the signal is low and entirely internal, it is usually debris in the
    # lasso window rather than interpretable lung parenchyma.
    if stain_frac < 0.18 and not bool(metrics["largest_component_touches_edge"]):
        return False
    if stain_frac < 0.18 and largest_px < 12000:
        return False
    if (
        stain_frac < 0.18
        and int(metrics["largest_component_bbox_width"]) > arr.shape[1] * 0.85
        and int(metrics["largest_component_bbox_height"]) < arr.shape[0] * 0.28
        and float(metrics["largest_component_edge_fraction"]) > 0.18
    ):
        return False

    # Reject truly empty or badly blurred tiles, but keep sparse alveolar tissue.
    rgb = arr.astype(np.float32)
    gray = 0.299 * rgb[:, :, 0] + 0.587 * rgb[:, :, 1] + 0.114 * rgb[:, :, 2]
    kernel = np.array([[0, 1, 0], [1, -4, 1], [0, 1, 0]], dtype=np.float32)
    lap = ndimage.convolve(gray, kernel)
    if float(lap.var()) < 1.0 and stain_frac < 0.05:
        return False

    return True


def build_sensitive_he_mask(thumb_rgb: np.ndarray) -> np.ndarray:
    """Build the H&E tissue mask while excluding slide-edge tape/background."""
    islands = detect_tissue_islands(thumb_rgb)
    mask = np.zeros(thumb_rgb.shape[:2], dtype=bool)
    for island_mask in islands.values():
        mask |= island_mask
    if not mask.any():
        mask = build_tissue_mask(thumb_rgb)
    return mask


def build_manual_window_mask(slide: str, shape: tuple[int, int]) -> np.ndarray:
    """Rasterize curated thumbnail windows for lassoed samples as coverage hints."""
    h, w = shape
    img = Image.new("L", (w, h), 0)
    draw = ImageDraw.Draw(img)
    for coords in MANUAL_THUMB_POLYGONS.get(slide, {}).values():
        draw.polygon([(float(x), float(y)) for x, y in coords], fill=1)
    return np.asarray(img, dtype=bool)


def thumb_window_fraction(
    mask: np.ndarray,
    x: int,
    y: int,
    tile_native: int,
    down_x: float,
    down_y: float,
) -> float:
    tx0 = max(0, int(np.floor(x / down_x)))
    ty0 = max(0, int(np.floor(y / down_y)))
    tx1 = min(mask.shape[1], int(np.ceil((x + tile_native) / down_x)))
    ty1 = min(mask.shape[0], int(np.ceil((y + tile_native) / down_y)))
    if tx1 <= tx0 or ty1 <= ty0:
        return 0.0
    return float(mask[ty0:ty1, tx0:tx1].mean())


def plot_tile_qc(
    thumb: np.ndarray,
    tissue_mask: np.ndarray,
    rows: list[dict],
    slide: str,
    out_path: Path,
    down_x: float,
    down_y: float,
) -> None:
    fig, ax = plt.subplots(figsize=(18, 10), dpi=150)
    ax.imshow(thumb)

    overlay = np.zeros((*tissue_mask.shape, 4), dtype=float)
    overlay[tissue_mask, :] = (0.0, 0.65, 1.0, 0.20)
    ax.imshow(overlay)

    for row in rows:
        x = int(row["x"]) / down_x
        y = int(row["y"]) / down_y
        w = int(row["tile_native_px"]) / down_x
        h = int(row["tile_native_px"]) / down_y
        ax.add_patch(
            patches.Rectangle(
                (x, y),
                w,
                h,
                linewidth=0.25,
                edgecolor="#FFD400",
                facecolor="none",
                alpha=0.65,
            )
        )

    ax.set_title(f"GSE297945 {slide}: unassigned whole-TMA tiles ({len(rows):,})")
    ax.text(
        0.01,
        0.99,
        "blue = H&E/lasso coverage hint; yellow = saved tile",
        transform=ax.transAxes,
        va="top",
        ha="left",
        fontsize=9,
        color="#111111",
        bbox=dict(facecolor="white", edgecolor="#cccccc", alpha=0.85, pad=3),
    )
    ax.axis("off")
    fig.tight_layout()
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def tile_slide(
    slide: str,
    out_dir: Path,
    *,
    tile_size: int,
    target_mpp: float,
    min_thumb_mask_frac: float,
    min_stain_frac: float,
    max_tiles: int | None,
    dry_run: bool,
) -> list[dict]:
    svs_path = SVS_FILES[slide]
    donor = f"GSE297945_{slide}"
    if not svs_path.exists():
        raise FileNotFoundError(svs_path)

    print(f"\n{'=' * 70}")
    print(f"{slide}: {svs_path.name}")
    print(f"{'=' * 70}")

    print("  Loading thumbnail and coverage masks ...")
    thumb = load_level(svs_path, THUMB_LEVEL)
    he_mask = build_sensitive_he_mask(thumb)
    manual_window_mask = build_manual_window_mask(slide, thumb.shape[:2])
    tissue_mask = he_mask | manual_window_mask

    with tifffile.TiffFile(str(svs_path)) as tif:
        full_h, full_w = tif.pages[0].shape[:2]
    thumb_h, thumb_w = thumb.shape[:2]
    down_x = full_w / thumb_w
    down_y = full_h / thumb_h

    tile_native = int(round(tile_size * target_mpp / NATIVE_MPP))
    # The SVS is already essentially 0.5 um/px; keep the canonical 448 px
    # native crop so metadata and tile filenames match the IPF full-slide flow.
    if abs(tile_native - tile_size) <= 4:
        tile_native = tile_size

    candidate_positions: list[tuple[int, int, float, float, float, str]] = []
    for y in range(0, full_h - tile_native + 1, tile_native):
        for x in range(0, full_w - tile_native + 1, tile_native):
            frac = thumb_window_fraction(tissue_mask, x, y, tile_native, down_x, down_y)
            if frac >= min_thumb_mask_frac:
                he_frac = thumb_window_fraction(he_mask, x, y, tile_native, down_x, down_y)
                manual_frac = thumb_window_fraction(manual_window_mask, x, y, tile_native, down_x, down_y)
                if he_frac >= min_thumb_mask_frac and manual_frac >= min_thumb_mask_frac:
                    source = "he_mask+lasso_window"
                elif manual_frac >= min_thumb_mask_frac:
                    source = "lasso_window"
                else:
                    source = "he_mask"
                candidate_positions.append((x, y, frac, he_frac, manual_frac, source))

    print(f"  Image:      {full_w:,} x {full_h:,} px")
    print(f"  Thumbnail:  {thumb_w:,} x {thumb_h:,} px (downsample x={down_x:.2f}, y={down_y:.2f})")
    print(f"  Tile:       {tile_native}px native -> {tile_size}px output")
    print(f"  Candidates: {len(candidate_positions):,} grid tiles pass thumbnail tissue prefilter")

    if max_tiles is not None:
        candidate_positions = candidate_positions[:max_tiles]
        print(f"  Debug cap:  processing first {len(candidate_positions):,} candidates")

    donor_dir = out_dir / donor
    if not dry_run:
        donor_dir.mkdir(parents=True, exist_ok=True)

    print("  Loading full-resolution SVS page ...")
    full_rgb = load_level(svs_path, 0)

    rows: list[dict] = []
    rejects: list[dict] = []
    n_qc_fail = 0
    n_stain_fail = 0
    for i, (x, y, thumb_frac, he_frac, manual_frac, source) in enumerate(candidate_positions, 1):
        tile_arr = full_rgb[y : y + tile_native, x : x + tile_native]
        if tile_arr.shape[:2] != (tile_native, tile_native):
            continue

        fg_metrics = tile_foreground_metrics(tile_arr)
        stain_frac = float(fg_metrics["foreground_fraction"])
        if stain_frac < min_stain_frac:
            n_stain_fail += 1
            rejects.append(
                {
                    "donor": donor,
                    "slide": slide,
                    "svs_file": svs_path.name,
                    "x": x,
                    "y": y,
                    "reject_reason": "low_foreground_fraction",
                    "coverage_source": source,
                    "thumb_mask_fraction": round(float(thumb_frac), 4),
                    "thumb_he_mask_fraction": round(float(he_frac), 4),
                    "thumb_lasso_window_fraction": round(float(manual_frac), 4),
                    "tile_stain_fraction": round(float(stain_frac), 4),
                    "tile_clean_foreground_fraction": round(float(fg_metrics["clean_foreground_fraction"]), 4),
                    "tile_largest_component_px": int(fg_metrics["largest_component_px"]),
                    "tile_largest_component_touches_edge": bool(fg_metrics["largest_component_touches_edge"]),
                    "tile_largest_component_edge_fraction": round(float(fg_metrics["largest_component_edge_fraction"]), 4),
                    "tile_largest_component_bbox_width": int(fg_metrics["largest_component_bbox_width"]),
                    "tile_largest_component_bbox_height": int(fg_metrics["largest_component_bbox_height"]),
                    "tile_dark_fraction": round(float(fg_metrics["dark_fraction"]), 4),
                    "tile_very_dark_fraction": round(float(fg_metrics["very_dark_fraction"]), 4),
                }
            )
            continue

        if not passes_sensitive_qc(tile_arr, fg_metrics, min_stain_frac):
            n_qc_fail += 1
            rejects.append(
                {
                    "donor": donor,
                    "slide": slide,
                    "svs_file": svs_path.name,
                    "x": x,
                    "y": y,
                    "reject_reason": "sparse_internal_or_low_structure",
                    "coverage_source": source,
                    "thumb_mask_fraction": round(float(thumb_frac), 4),
                    "thumb_he_mask_fraction": round(float(he_frac), 4),
                    "thumb_lasso_window_fraction": round(float(manual_frac), 4),
                    "tile_stain_fraction": round(float(stain_frac), 4),
                    "tile_clean_foreground_fraction": round(float(fg_metrics["clean_foreground_fraction"]), 4),
                    "tile_largest_component_px": int(fg_metrics["largest_component_px"]),
                    "tile_largest_component_touches_edge": bool(fg_metrics["largest_component_touches_edge"]),
                    "tile_largest_component_edge_fraction": round(float(fg_metrics["largest_component_edge_fraction"]), 4),
                    "tile_largest_component_bbox_width": int(fg_metrics["largest_component_bbox_width"]),
                    "tile_largest_component_bbox_height": int(fg_metrics["largest_component_bbox_height"]),
                    "tile_dark_fraction": round(float(fg_metrics["dark_fraction"]), 4),
                    "tile_very_dark_fraction": round(float(fg_metrics["very_dark_fraction"]), 4),
                }
            )
            continue

        img = Image.fromarray(tile_arr.astype(np.uint8)).convert("RGB")
        if tile_native != tile_size:
            img = img.resize((tile_size, tile_size), Image.LANCZOS)

        tile_name = f"tile_{x}_{y}.png"
        rel_path = f"{donor}/{tile_name}"
        if not dry_run:
            img.save(donor_dir / tile_name)

        rows.append(
            {
                "tile_id": f"{donor}_tile_{x}_{y}",
                "donor": donor,
                "gsm": "unassigned",
                "tma": "PedTMA1",
                "pdl_id": "unassigned",
                "assignment_status": "unassigned_whole_tma",
                "slide": slide,
                "svs_file": svs_path.name,
                "x": x,
                "y": y,
                "tile_native_px": tile_native,
                "tile_output_px": tile_size,
                "target_mpp": target_mpp,
                "native_mpp": NATIVE_MPP,
                "coverage_source": source,
                "thumb_mask_fraction": round(float(thumb_frac), 4),
                "thumb_he_mask_fraction": round(float(he_frac), 4),
                "thumb_lasso_window_fraction": round(float(manual_frac), 4),
                "tile_stain_fraction": round(float(stain_frac), 4),
                "tile_clean_foreground_fraction": round(float(fg_metrics["clean_foreground_fraction"]), 4),
                "tile_largest_component_px": int(fg_metrics["largest_component_px"]),
                "tile_largest_component_touches_edge": bool(fg_metrics["largest_component_touches_edge"]),
                "tile_largest_component_edge_fraction": round(float(fg_metrics["largest_component_edge_fraction"]), 4),
                "tile_largest_component_bbox_width": int(fg_metrics["largest_component_bbox_width"]),
                "tile_largest_component_bbox_height": int(fg_metrics["largest_component_bbox_height"]),
                "tile_dark_fraction": round(float(fg_metrics["dark_fraction"]), 4),
                "tile_very_dark_fraction": round(float(fg_metrics["very_dark_fraction"]), 4),
                "in_any_annotation": False,
                "overlap_annotation_labels": "",
                "overlap_supervised_class": "",
                "overlap_fraction_max": 0.0,
                "filepath": rel_path,
            }
        )

        if i % 500 == 0:
            print(f"    processed {i:,}/{len(candidate_positions):,}; saved {len(rows):,}")

    del full_rgb

    print(f"  Saved:      {len(rows):,} tiles")
    print(f"  Rejected:   {n_stain_fail:,} low-stain, {n_qc_fail:,} QC")

    qc_dir = out_dir / "qc_overlays"
    if not dry_run:
        qc_dir.mkdir(parents=True, exist_ok=True)
        plot_tile_qc(
            thumb,
            tissue_mask,
            rows,
            slide,
            qc_dir / f"{slide}_whole_tma_unassigned_tiles.png",
            down_x,
            down_y,
        )

    return rows, rejects


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--slide", choices=["slide1", "slide2"], default=None)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--tile-size", type=int, default=TILE_SIZE)
    parser.add_argument("--target-mpp", type=float, default=TARGET_MPP)
    parser.add_argument("--min-thumb-mask-frac", type=float, default=DEFAULT_MIN_THUMB_MASK_FRAC)
    parser.add_argument("--min-stain-frac", type=float, default=DEFAULT_MIN_STAIN_FRAC)
    parser.add_argument("--max-tiles", type=int, default=None, help="Debug cap per slide")
    parser.add_argument("--dry-run", action="store_true", help="Run QC/counts without writing PNGs")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    out_dir = args.out_dir
    if not out_dir.is_absolute():
        out_dir = PROJECT_ROOT / out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    slides = [args.slide] if args.slide else ["slide1", "slide2"]

    t0 = time.time()
    all_rows: list[dict] = []
    all_rejects: list[dict] = []
    for slide in slides:
        rows, rejects = tile_slide(
            slide,
            out_dir,
            tile_size=args.tile_size,
            target_mpp=args.target_mpp,
            min_thumb_mask_frac=args.min_thumb_mask_frac,
            min_stain_frac=args.min_stain_frac,
            max_tiles=args.max_tiles,
            dry_run=args.dry_run,
        )
        all_rows.extend(rows)
        all_rejects.extend(rejects)

    if not args.dry_run:
        meta_path = out_dir / "metadata.csv"
        with meta_path.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=METADATA_FIELDS)
            writer.writeheader()
            writer.writerows(all_rows)
        print(f"\nMetadata: {meta_path}")

        rejects_path = out_dir / "qc_rejections.csv"
        with rejects_path.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=REJECTION_FIELDS)
            writer.writeheader()
            writer.writerows(all_rejects)
        print(f"QC rejects: {rejects_path}")

    print(f"Total tiles: {len(all_rows):,}")
    print(f"Total rejected candidates: {len(all_rejects):,}")
    if all_rows:
        import pandas as pd

        counts = pd.DataFrame(all_rows).groupby("donor").size()
        print("\nPer-slide counts:")
        for donor, count in counts.items():
            print(f"  {donor}: {count:,}")
    print(f"Elapsed: {(time.time() - t0) / 60:.1f} min")


if __name__ == "__main__":
    main()
