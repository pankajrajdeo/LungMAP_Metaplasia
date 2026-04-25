#!/usr/bin/env python3
"""GSE297945 whole-TMA prediction overlays.

This is intentionally separate from the IPF overlay code. GSE297945 is still
being interpreted at slide level, so plots use SVS thumbnails as background and
tile predictions as native-SVS-coordinate overlays without any PDL assignment.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PatchCollection
from matplotlib.patches import Patch
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd
import tifffile


PROJECT_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_DATA_DIR = PROJECT_ROOT / "data" / "GSE297945"
DEFAULT_PREDICTIONS_DIR = PROJECT_ROOT / "outputs" / "BPD_GSE297945" / "whole_tma_inference" / "predictions"
DEFAULT_OUT_DIR = PROJECT_ROOT / "outputs" / "BPD_GSE297945" / "whole_tma_inference" / "figures"

SVS_FILES = {
    "slide1": "GSE297945_20231201_Xen0005123_PedTMA1_B1.svs",
    "slide2": "GSE297945_20231201_Xen0005297_PedTMA1_A1.svs",
}

CLASS_COLORS = {
    "airway_epithelial_remodeling": "#d62728",
    "fibrotic_remodeling": "#ff7f0e",
    "normal_airway": "#1f77b4",
    "preserved_alveoli": "#2ca02c",
}

CLASS_LABELS = {
    "airway_epithelial_remodeling": "AER",
    "fibrotic_remodeling": "FR",
    "normal_airway": "Normal airway",
    "preserved_alveoli": "Preserved alveoli",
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

CLASS_CMAPS = {
    "airway_epithelial_remodeling": "Reds",
    "fibrotic_remodeling": "Oranges",
    "normal_airway": "Blues",
    "preserved_alveoli": "Greens",
}


def load_thumbnail(svs_path: Path, level: int) -> tuple[np.ndarray, float, float]:
    with tifffile.TiffFile(str(svs_path)) as tif:
        full_h, full_w = tif.pages[0].shape[:2]
        thumb = tif.pages[level].asarray()
    if thumb.ndim == 2:
        thumb = np.repeat(thumb[:, :, None], 3, axis=2)
    if thumb.shape[2] == 4:
        thumb = thumb[:, :, :3]
    thumb = thumb.astype(np.uint8)
    thumb_h, thumb_w = thumb.shape[:2]
    return thumb, full_w / thumb_w, full_h / thumb_h


def tile_rectangles(df: pd.DataFrame, downsample_x: float, downsample_y: float) -> list[mpatches.Rectangle]:
    rects: list[mpatches.Rectangle] = []
    for row in df.itertuples(index=False):
        width = float(row.tile_native_px) / downsample_x
        height = float(row.tile_native_px) / downsample_y
        rects.append(
            mpatches.Rectangle(
                (float(row.x) / downsample_x, float(row.y) / downsample_y),
                width,
                height,
            )
        )
    return rects


def plot_4class(
    slide: str,
    df_slide: pd.DataFrame,
    thumb: np.ndarray,
    downsample_x: float,
    downsample_y: float,
    model_label: str,
    out_path: Path,
) -> None:
    fig, ax = plt.subplots(figsize=(18, 10))
    ax.imshow(thumb)

    for cls, cls_df in df_slide.groupby("pred_class", sort=False):
        rects = tile_rectangles(cls_df, downsample_x, downsample_y)
        if not rects:
            continue
        collection = PatchCollection(
            rects,
            facecolor=CLASS_COLORS.get(cls, "#777777"),
            edgecolor="none",
            alpha=0.42,
        )
        ax.add_collection(collection)

    high_aer = df_slide[df_slide["prob_aer"] >= 0.7]
    if len(high_aer):
        outlines = PatchCollection(
            tile_rectangles(high_aer, downsample_x, downsample_y),
            facecolor="none",
            edgecolor="#7f0000",
            linewidth=0.45,
            alpha=0.95,
        )
        ax.add_collection(outlines)

    legend_items = [
        Patch(facecolor=color, edgecolor="none", alpha=0.55, label=CLASS_LABELS.get(cls, cls))
        for cls, color in CLASS_COLORS.items()
    ]
    if len(high_aer):
        legend_items.append(Patch(facecolor="none", edgecolor="#7f0000", label="AER prob >= 0.70"))

    ax.legend(handles=legend_items, loc="lower right", frameon=True, fontsize=9)
    ax.set_title(f"GSE297945 {slide}: {model_label} 4-class tile predictions", fontsize=16)
    ax.set_axis_off()
    fig.savefig(out_path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def plot_class_probability(
    slide: str,
    df_slide: pd.DataFrame,
    thumb: np.ndarray,
    downsample_x: float,
    downsample_y: float,
    pred_class: str,
    model_label: str,
    out_path: Path,
) -> None:
    label = CLASS_LABELS[pred_class]
    prob_col = CLASS_PROB_COLS[pred_class]
    fig, ax = plt.subplots(figsize=(18, 10))
    ax.imshow(thumb)

    rects = tile_rectangles(df_slide, downsample_x, downsample_y)
    probs = df_slide[prob_col].to_numpy(dtype=float)
    collection = PatchCollection(
        rects,
        cmap=matplotlib.colormaps[CLASS_CMAPS[pred_class]],
        edgecolor="none",
        alpha=0.72,
    )
    collection.set_array(probs)
    collection.set_clim(0.0, 1.0)
    ax.add_collection(collection)

    high_prob = df_slide[df_slide[prob_col] >= 0.7]
    if len(high_prob):
        outlines = PatchCollection(
            tile_rectangles(high_prob, downsample_x, downsample_y),
            facecolor="none",
            edgecolor="black",
            linewidth=0.45,
            alpha=0.9,
        )
        ax.add_collection(outlines)

    cbar = fig.colorbar(collection, ax=ax, fraction=0.024, pad=0.01)
    cbar.set_label(f"{label} probability")
    ax.set_title(f"GSE297945 {slide}: {model_label} {label} probability", fontsize=16)
    ax.set_axis_off()
    fig.savefig(out_path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def write_numeric_summaries(predictions: pd.DataFrame, out_dir: Path) -> None:
    class_counts = (
        predictions.groupby(["slide", "pred_class"])
        .size()
        .rename("n_tiles")
        .reset_index()
    )
    class_counts["fraction_tiles"] = class_counts["n_tiles"] / class_counts.groupby("slide")["n_tiles"].transform("sum")
    class_counts.to_csv(out_dir / "class_counts_by_slide.csv", index=False)

    rows: list[dict[str, float | int | str]] = []
    for slide, df_slide in predictions.groupby("slide", sort=True):
        for pred_class, prob_col in CLASS_PROB_COLS.items():
            probs = df_slide[prob_col]
            rows.append(
                {
                    "slide": slide,
                    "class": pred_class,
                    "class_label": CLASS_LABELS[pred_class],
                    "prob_col": prob_col,
                    "n_tiles": int(len(df_slide)),
                    "argmax_tiles": int((df_slide["pred_class"] == pred_class).sum()),
                    "argmax_fraction": float((df_slide["pred_class"] == pred_class).mean()),
                    "prob_ge_0_50": int((probs >= 0.50).sum()),
                    "prob_ge_0_70": int((probs >= 0.70).sum()),
                    "prob_ge_0_80": int((probs >= 0.80).sum()),
                    "prob_ge_0_90": int((probs >= 0.90).sum()),
                    "prob_median": float(probs.quantile(0.50)),
                    "prob_p75": float(probs.quantile(0.75)),
                    "prob_p90": float(probs.quantile(0.90)),
                    "prob_p95": float(probs.quantile(0.95)),
                    "prob_p99": float(probs.quantile(0.99)),
                    "prob_max": float(probs.max()),
                }
            )
    pd.DataFrame(rows).to_csv(out_dir / "class_probability_summary_by_slide.csv", index=False)

    for pred_class, prob_col in CLASS_PROB_COLS.items():
        tag = CLASS_TAGS[pred_class]
        top_tiles = (
            predictions.sort_values(prob_col, ascending=False)
            .head(100)
            .loc[:, ["slide", "tile_id", "x", "y", prob_col, "pred_class", "max_prob", "filepath"]]
        )
        top_tiles.to_csv(out_dir / f"top100_{tag}_tiles.csv", index=False)


def main() -> None:
    parser = argparse.ArgumentParser(description="Render GSE297945 slide-level prediction overlays.")
    parser.add_argument("--predictions-dir", default=str(DEFAULT_PREDICTIONS_DIR))
    parser.add_argument("--data-dir", default=str(DEFAULT_DATA_DIR))
    parser.add_argument("--out-dir", default=str(DEFAULT_OUT_DIR))
    parser.add_argument("--model-label", default="GenBio-PathFM")
    parser.add_argument("--thumb-level", type=int, default=3)
    args = parser.parse_args()

    predictions_dir = Path(args.predictions_dir)
    data_dir = Path(args.data_dir)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    pred_path = predictions_dir / "all_tile_predictions.csv"
    if not pred_path.exists():
        raise FileNotFoundError(pred_path)
    predictions = pd.read_csv(pred_path)
    write_numeric_summaries(predictions, out_dir)

    for slide, svs_name in SVS_FILES.items():
        svs_path = data_dir / svs_name
        if not svs_path.exists():
            raise FileNotFoundError(svs_path)
        df_slide = predictions[predictions["slide"] == slide].copy()
        if len(df_slide) == 0:
            continue

        thumb, downsample_x, downsample_y = load_thumbnail(svs_path, args.thumb_level)
        plot_4class(
            slide,
            df_slide,
            thumb,
            downsample_x,
            downsample_y,
            args.model_label,
            out_dir / f"{slide}_4class_heatmap.png",
        )
        for pred_class in CLASS_PROB_COLS:
            tag = CLASS_TAGS[pred_class]
            plot_class_probability(
                slide,
                df_slide,
                thumb,
                downsample_x,
                downsample_y,
                pred_class,
                args.model_label,
                out_dir / f"{slide}_{tag}_probability.png",
            )
        print(f"{slide}: wrote overlays for {len(df_slide):,} tiles")

    print(f"Done. Outputs saved under {out_dir}")


if __name__ == "__main__":
    main()
