"""Overlay GSE250346 pathologist annotations on per-sample registered H&E.

The pathologist's GeoJSON polygons in ``GSE250346_HE_annotations/<TMA>/<sample>/``
are drawn in the coordinate frame of the per-sample *registered* H&E image
(the ``.tif.gz`` files distributed per GSM on GEO), which is the same frame
used by the Xenium transcripts and by ``cells_partitioned_by_annotation.csv``
(``x_centroid``, ``y_centroid``).

They are NOT in the coordinate frame of the multi-sample ``IPFTMA*.svs.tiff``
slides in this repo, so you must point ``--image`` at the per-sample TIFF.

Examples
--------
    # Quick overlay PNG
    python overlay_annotations.py \
        --sample VUILD96MA \
        --tma IPFTMA1 \
        --image data/GSE250346/registered_tifs/GSM7990558_VUILD96MA.tif \
        --out data/GSE250346/overlays/VUILD96MA_overlay.png

    # Also write a per-annotation-type label mask (uint16 GeoTIFF)
    python overlay_annotations.py ... --mask-out VUILD96MA_mask.tif

    # Downsample for speed / smaller file
    python overlay_annotations.py ... --max-side 6000
"""

from __future__ import annotations

import argparse
import json
from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import tifffile
from matplotlib.patches import Patch
from PIL import Image
from shapely.affinity import scale as shp_scale
from shapely.geometry import shape as shp_shape

Image.MAX_IMAGE_PIXELS = None  

DATA_ROOT = Path(
    "/Users/rajlq7/Desktop/PhD_Projects_Oct_2025/LungMAP_Metaplasia/data/GSE250346"
)
ANN_ROOT = DATA_ROOT / "GSE250346_HE_annotations"


@dataclass
class Annotation:
    name: str         
    instance: str     
    geom: object      

    @property
    def annotation_type(self) -> str:
        return self.name


def load_annotations(tma: str, sample: str) -> list[Annotation]:
    """Load every .geojson in ``<ANN_ROOT>/<tma>_annotations/<sample>/``."""
    tma_key = tma if tma.endswith("_annotations") else f"{tma}_annotations"
    sample_dir = ANN_ROOT / tma_key / sample
    if not sample_dir.is_dir():
        raise FileNotFoundError(f"No annotation dir: {sample_dir}")

    anns: list[Annotation] = []
    for gj in sorted(sample_dir.glob("*.geojson")):
        with open(gj) as f:
            feat = json.load(f)
        props = feat.get("properties", {})
        name = props.get("name", gj.stem.rsplit("_", 1)[0])
        anns.append(
            Annotation(name=name, instance=gj.stem, geom=shp_shape(feat["geometry"]))
        )
    if not anns:
        raise RuntimeError(f"No GeoJSON files in {sample_dir}")
    return anns


def pick_level(path: Path, max_side: int) -> tuple[int, float, tuple[int, int, int]]:
    """Pick a pyramid level whose longest side <= max_side.

    Returns (level_index, downsample_factor_to_base, base_shape_HW).
    Coordinates in the GeoJSON are relative to the base level (level 0),
    so polygons must be divided by ``downsample_factor`` when plotted on
    the chosen level.
    """
    with tifffile.TiffFile(path) as tf:
        series = tf.series[0]
        levels = series.levels
        base_h, base_w = levels[0].shape[:2]
        chosen = 0
        for i, lv in enumerate(levels):
            h, w = lv.shape[:2]
            if max(h, w) <= max_side:
                chosen = i
                break
        else:
            chosen = len(levels) - 1
        lh, lw = levels[chosen].shape[:2]
        downsample = base_h / lh   
    return chosen, downsample, (base_h, base_w, 3)


def read_level(path: Path, level_idx: int) -> np.ndarray:
    with tifffile.TiffFile(path) as tf:
        img = tf.series[0].levels[level_idx].asarray()
    if img.ndim == 2:
        img = np.stack([img] * 3, axis=-1)
    if img.shape[-1] == 4:
        img = img[..., :3]
    return img


def maybe_downscale(
    img: np.ndarray, current_downsample: float, max_side: int
) -> tuple[np.ndarray, float]:
    """If the chosen pyramid level is still larger than ``max_side`` on the
    longest axis (common for non-pyramidal TIFFs that only have level 0),
    do an in-memory LANCZOS downscale and return the updated downsample
    factor so polygons stay aligned.
    """
    h, w = img.shape[:2]
    longest = max(h, w)
    if longest <= max_side:
        return img, current_downsample
    scale = max_side / longest
    new_w = int(round(w * scale))
    new_h = int(round(h * scale))
    resized = np.asarray(
        Image.fromarray(img).resize((new_w, new_h), Image.LANCZOS)
    )
    print(f"[info] in-memory resize {w}x{h} -> {new_w}x{new_h} "
          f"(additional {1/scale:.2f}x)")
    return resized, current_downsample / scale


def _build_palette(names: list[str]) -> dict[str, tuple[float, float, float, float]]:
    cmap = plt.cm.tab20
    uniq = sorted(set(names))
    return {n: cmap(i % 20) for i, n in enumerate(uniq)}


def render_overlay(
    img: np.ndarray,
    annotations: list[Annotation],
    downsample: float,
    out_path: Path,
    title: str,
    alpha: float = 0.35,
    edge_lw: float = 1.0,
    dpi: int = 150,
) -> None:
    """Render the H&E with translucent filled polygons + per-type legend."""
    palette = _build_palette([a.name for a in annotations])

    h, w = img.shape[:2]
    fig_w = min(24.0, w / dpi)
    fig_h = fig_w * h / w
    fig, ax = plt.subplots(figsize=(fig_w, fig_h), dpi=dpi)
    ax.imshow(img)

    for ann in annotations:
        geom = shp_scale(
            ann.geom, xfact=1.0 / downsample, yfact=1.0 / downsample, origin=(0, 0, 0)
        )
        polys = geom.geoms if geom.geom_type == "MultiPolygon" else [geom]
        face = palette[ann.name]
        for poly in polys:
            xs, ys = poly.exterior.xy
            ax.fill(xs, ys, color=face, alpha=alpha, linewidth=0)
            ax.plot(xs, ys, color=face, linewidth=edge_lw)
            for hole in poly.interiors:
                hx, hy = hole.xy
                ax.fill(hx, hy, color="white", alpha=alpha, linewidth=0)
                ax.plot(hx, hy, color=face, linewidth=edge_lw, linestyle=":")

    handles = [Patch(facecolor=c, edgecolor=c, alpha=alpha, label=n)
               for n, c in palette.items()]
    ax.legend(handles=handles, bbox_to_anchor=(1.02, 1.0), loc="upper left",
              fontsize=8, frameon=False)
    ax.set_title(title, fontsize=12)
    ax.set_xlim(0, w); ax.set_ylim(h, 0)
    ax.set_aspect("equal"); ax.axis("off")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, bbox_inches="tight", dpi=dpi)
    plt.close(fig)


def rasterize_mask(
    annotations: list[Annotation],
    base_shape_hw: tuple[int, int],
    out_path: Path,
    downsample: float = 1.0,
) -> dict[str, int]:
    """Rasterize polygons into a uint16 label mask at the chosen pyramid level.

    Returns the {annotation_type: integer_label} lookup used.
    """
    from rasterio.features import rasterize  

    base_h, base_w = base_shape_hw
    out_h = int(round(base_h / downsample))
    out_w = int(round(base_w / downsample))

    type_to_id = {n: i + 1 for i, n in enumerate(sorted({a.name for a in annotations}))}
    shapes = []
    for ann in annotations:
        g = shp_scale(ann.geom, xfact=1.0 / downsample, yfact=1.0 / downsample,
                      origin=(0, 0, 0))
        shapes.append((g.__geo_interface__, type_to_id[ann.name]))

    mask = rasterize(
        shapes, out_shape=(out_h, out_w), fill=0, dtype="uint16", all_touched=False
    )
    out_path.parent.mkdir(parents=True, exist_ok=True)
    tifffile.imwrite(out_path, mask, compression="zlib")
    return type_to_id


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--sample", required=True,
                   help="Sample dir name under the TMA annotations folder, "
                        "e.g. VUILD96MA")
    p.add_argument("--tma", required=True,
                   help="One of IPFTMA1..IPFTMA5 (with or without '_annotations').")
    p.add_argument("--image", required=True, type=Path,
                   help="Path to the decompressed per-sample registered H&E TIFF.")
    p.add_argument("--out", required=True, type=Path,
                   help="Output PNG path for the overlay figure.")
    p.add_argument("--mask-out", type=Path, default=None,
                   help="Optional output path for a uint16 label mask TIFF.")
    p.add_argument("--max-side", type=int, default=6000,
                   help="Cap longest image side when choosing pyramid level "
                        "(default 6000).")
    p.add_argument("--alpha", type=float, default=0.35)
    args = p.parse_args()

    annotations = load_annotations(args.tma, args.sample)
    print(f"[ok] loaded {len(annotations)} annotations for {args.sample}")
    type_counts: dict[str, int] = {}
    for a in annotations:
        type_counts[a.name] = type_counts.get(a.name, 0) + 1
    for t, c in sorted(type_counts.items(), key=lambda x: -x[1]):
        print(f"    {t:35s} {c}")

    if not args.image.exists():
        raise FileNotFoundError(args.image)
    level_idx, downsample, base_shape = pick_level(args.image, args.max_side)
    print(f"[ok] image base shape={base_shape[:2]}  chose level={level_idx}  "
          f"downsample={downsample:.2f}x")

    img = read_level(args.image, level_idx)
    img, downsample = maybe_downscale(img, downsample, args.max_side)
    render_overlay(
        img=img, annotations=annotations, downsample=downsample,
        out_path=args.out, title=f"{args.sample} ({args.tma}) — pathology overlay",
        alpha=args.alpha,
    )
    print(f"[ok] wrote overlay: {args.out}")

    if args.mask_out:
        lut = rasterize_mask(
            annotations=annotations, base_shape_hw=base_shape[:2],
            out_path=args.mask_out, downsample=downsample,
        )
        print(f"[ok] wrote mask:    {args.mask_out}")
        print("    labels:")
        for name, lab in lut.items():
            print(f"      {lab:>3d} = {name}")


if __name__ == "__main__":
    main()
