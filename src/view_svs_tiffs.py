"""View GSE250346 Aperio SVS-in-TIFF whole-slide images.

These files are pyramidal TIFFs exported from Aperio ScanScope (.svs wrapped as
.tiff). The full-resolution level is ~28k x 24k pixels (JPEG2000 tiles), so we
avoid loading it directly and instead render a downsampled pyramid level.

Outputs:
  - <out_dir>/<stem>_thumb.png    : small thumbnail for quick preview
  - <out_dir>/<stem>_level.png    : mid-resolution render (best for viewing)
  - <out_dir>/IPFTMA_overview.png : grid of all slides in one figure
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import tifffile
from PIL import Image

DEFAULT_FILES = [
    "IPFTMA1.svs.tiff",
    "IPFTMA2.svs.tiff",
    "IPFTMA3.svs.tiff",
    "IPFTMA4.svs.tiff",
    "IPFTMA5.svs.tiff",
]


def describe_tiff(path: Path) -> None:
    """Print the pyramid / series structure of an Aperio SVS-TIFF."""
    with tifffile.TiffFile(path) as tif:
        print(f"\n=== {path.name} ===")
        print(f"  pages : {len(tif.pages)}")
        for i, page in enumerate(tif.pages):
            desc = ""
            if "ImageDescription" in page.tags:
                desc = page.tags["ImageDescription"].value.splitlines()[0][:80]
            print(
                f"    page {i}: shape={page.shape} dtype={page.dtype} "
                f"compression={page.compression} | {desc}"
            )
        for i, series in enumerate(tif.series):
            levels = [lv.shape for lv in series.levels]
            print(f"  series {i}: name={series.name!r} levels={levels}")


def _pick_pyramid_level(series, max_side: int) -> int:
    """Return index of the first pyramid level whose longest side <= max_side.

    Falls back to the smallest level available if none satisfy the limit.
    """
    for idx, level in enumerate(series.levels):
        h, w = level.shape[:2]
        if max(h, w) <= max_side:
            return idx
    return len(series.levels) - 1


def read_slide(path: Path, max_side: int = 4000) -> np.ndarray:
    """Read an SVS-TIFF at a pyramid level no larger than ``max_side`` on the
    longest axis. Returns an (H, W, 3) uint8 RGB array.
    """
    with tifffile.TiffFile(path) as tif:
        series = tif.series[0]
        level_idx = _pick_pyramid_level(series, max_side)
        level = series.levels[level_idx]
        img = level.asarray()
    if img.ndim == 2:
        img = np.stack([img] * 3, axis=-1)
    if img.shape[-1] == 4:
        img = img[..., :3]
    return img


def save_thumbnail(img: np.ndarray, out_path: Path, max_side: int = 1024) -> None:
    """Downscale ``img`` so its longest side == ``max_side`` and save as PNG."""
    h, w = img.shape[:2]
    scale = max_side / max(h, w)
    if scale < 1:
        new_size = (int(round(w * scale)), int(round(h * scale)))
        thumb = Image.fromarray(img).resize(new_size, Image.LANCZOS)
    else:
        thumb = Image.fromarray(img)
    thumb.save(out_path, optimize=True)


def render_slide(path: Path, out_dir: Path, view_max_side: int = 4000) -> np.ndarray:
    """Render one slide to PNGs. Returns the rendered array (for grid figure)."""
    stem = path.name.replace(".svs.tiff", "")
    img = read_slide(path, max_side=view_max_side)
    view_png = out_dir / f"{stem}_view.png"
    thumb_png = out_dir / f"{stem}_thumb.png"

    Image.fromarray(img).save(view_png, optimize=True)
    save_thumbnail(img, thumb_png, max_side=1024)
    print(f"  -> {view_png.name}  ({img.shape[1]}x{img.shape[0]})")
    print(f"  -> {thumb_png.name}")
    return img


def make_overview(images: dict[str, np.ndarray], out_path: Path) -> None:
    """Create a single matplotlib figure showing all slides side-by-side."""
    n = len(images)
    cols = min(n, 3)
    rows = int(np.ceil(n / cols))
    fig, axes = plt.subplots(rows, cols, figsize=(6 * cols, 5 * rows))
    axes = np.atleast_1d(axes).ravel()
    for ax, (name, img) in zip(axes, images.items()):
        ax.imshow(img)
        ax.set_title(name, fontsize=12)
        ax.axis("off")
    for ax in axes[len(images):]:
        ax.axis("off")
    fig.tight_layout()
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"\nOverview figure: {out_path}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--data-dir",
        type=Path,
        default=Path(
            "/Users/rajlq7/Desktop/PhD_Projects_Oct_2025/LungMAP_Metaplasia/"
            "data/GSE250346"
        ),
        help="Directory containing the IPFTMA*.svs.tiff files.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=None,
        help="Where to write PNG renders (default: <data-dir>/rendered).",
    )
    parser.add_argument(
        "--max-side",
        type=int,
        default=4000,
        help="Longest-side pixel cap when picking pyramid level (default 4000).",
    )
    parser.add_argument(
        "--describe-only",
        action="store_true",
        help="Only print each file's pyramid structure, don't render PNGs.",
    )
    args = parser.parse_args()

    data_dir: Path = args.data_dir
    out_dir: Path = args.out_dir or (data_dir / "rendered")
    out_dir.mkdir(parents=True, exist_ok=True)

    files = [data_dir / name for name in DEFAULT_FILES]
    missing = [p for p in files if not p.exists()]
    if missing:
        raise FileNotFoundError(
            "Missing expected files:\n  " + "\n  ".join(str(p) for p in missing)
        )

    for path in files:
        describe_tiff(path)

    if args.describe_only:
        return

    rendered: dict[str, np.ndarray] = {}
    for path in files:
        print(f"\nRendering {path.name} ...")
        rendered[path.stem.replace(".svs", "")] = render_slide(
            path, out_dir, view_max_side=args.max_side
        )

    make_overview(rendered, out_dir / "IPFTMA_overview.png")
    print(f"\nAll renders written to: {out_dir}")


if __name__ == "__main__":
    main()
