"""Step 1 of the LungMAP Metaplasia Pipeline: Tile Extraction.

Extracts 448×448 tiles at **0.5 µm/px (~20× equivalent, 224 µm FOV)** from
the **per-sample registered H&E TIFFs** using pathologist-drawn GeoJSON
polygons as ground truth.

Why 448 @ 0.5 µm/px?
--------------------
All 8 benchmark models were trained at 0.5 µm/px (20×), confirmed against
the primary sources:

    Model         Native input   Training MPP   Reference
    -------------------------------------------------------------------------
    CONCH         448×448        0.5 µm/px      mahmoodlab/CONCH README
    CONCHv1.5     448×448        0.5 µm/px      MahmoodLab HF
    UNI2-h        224×224        0.5 µm/px      MahmoodLab UNI2-h HF card
    Virchow2      224×224        0.5 µm/px¹     Vorontsov et al. 2024 §5.1
    Prov-GigaPath 256×256        0.5 µm/px      Xu et al. Nature 2024
    H-optimus-1   224×224        0.5 µm/px      Bioptimus
    OpenMidnight  224×224        0.5 µm/px      Sophont / MedARC
    GenBio-PathFM 224×224        0.5 µm/px      GenBio AI HF

    ¹ multi-magnification trained (5/10/20/40×), 0.5 MPP dominant.

Extracting at 448×448 = the largest native size among all 8 → we always
**downsample** to each model's input via LANCZOS and never upsample.
Upsampling (the alternative: extract at 256, upscale to 448 for CONCH)
is pure interpolation and destroys the VLM zero-shot alignment that the
paper's CONCH story relies on.

FOV: 448 × 0.5 µm = 224 µm, big enough for whole airway cross-sections and
honeycomb cysts while retaining cellular detail for CONCH's text queries.

Override with ``--target-mpp`` (e.g. 1.0 for wider context) and
``--tile-size`` if needed, but the defaults are calibrated to the 8-model
benchmark.

Why per-sample and not the TMA slide?
-------------------------------------
The GeoJSON polygon coordinates are expressed in each donor's *registered*
H&E pixel frame (the single-core image stored in
``data/GSE250346/registered_tifs/GSM{#}_{sample}_registered_HE.tif(f)``). Those
coordinates are **not** compatible with the multi-sample TMA slides
(``IPFTMA{n}.svs.tiff``). An earlier version of this script read tiles from
the TMA slides with polygon coordinates from the registered frame and was
therefore silently cropping the wrong regions. See ``docs/7_Final_Execution_Plan.md``
(and its link to the archived plan) for the coordinate-frame correction history.

Prerequisites
-------------
1. ``python src/preprocessing/download_registered_he.py`` has been run and the
   per-sample registered TIFFs live under ``data/GSE250346/registered_tifs/``.
2. ``tifffile`` and ``shapely`` are installed.

Usage
-----
    conda activate lungmap
    python src/preprocessing/tile_extraction.py
    python src/preprocessing/tile_extraction.py --samples VUILD96MA,VUILD107MA
    python src/preprocessing/tile_extraction.py --out-dir tiles_v2

Output
------
    tiles/<class_name>/TMA{n}_<donor>_<label>_<geojson-stem>_tile_<i>.png
    tiles/metadata.csv  (tile_id, class, donor, tma, annotation, x, y, ...)

Class consolidation (4 classes total, see docs for rationale):
    - normal_airway:                small_airway + large_airway
    - preserved_alveoli:            normal_alveoli + minimally_remodeled_alveoli
    - fibrotic_remodeling:          fibrosis + severe_fibrosis + fibroblastic_focus
    - airway_epithelial_remodeling: remodeled_epithelium + goblet_cell_metaplasia
                                    + microscopic_honeycombing
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import tifffile
from PIL import Image
from shapely.affinity import translate
from shapely.geometry import box, shape

from sample_gsm_map import SAMPLES, SampleEntry, by_folder


Image.MAX_IMAGE_PIXELS = None   


PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
DATA_DIR = PROJECT_ROOT / "data" / "GSE250346"
ANNOTATION_DIR = DATA_DIR / "GSE250346_HE_annotations"
REGISTERED_DIR = DATA_DIR / "registered_tifs"
TILES_DIR = PROJECT_ROOT / "outputs" / "IPF_GSE250346" / "training" / "tiles_raw"

TILE_SIZE = 448            # CONCH native; clean ×2 downsample to 224 for Virchow/Hopt/OpenM
TARGET_MPP = 0.5           # µm/px. 20× — unanimous FM training MPP.
MIN_TISSUE_FRAC = 0.10     # ≥10% non-background pixels inside the annotation.
                           # Lowered from 0.50 because airspace-dominated morphology
                           # (normal alveoli, microscopic honeycombing) has ~15–25%
                           # solid-tissue fraction even on clearly valid tiles; a 0.50
                           # cutoff silently eliminated the two preserved_alveoli-only
                           # donors (VUHD038, VUHD113). The pathologist polygon is the
                           # real tissue gate; this threshold now only rejects near-
                           # pure-glass / TIFF-edge tiles, in line with
                           # CLAM / HEST / HistoQC conventions.
MIN_POLYGON_OVERLAP = 0.50 # ≥50% of tile area inside the polygon
                           # (relaxed from 0.6 because 448-tiles are 224 µm
                           # wide and the smallest metaplasia polygons are
                           # only ~290 µm across — 0.6 rejects all tiles).

DEFAULT_NATIVE_MPP = 0.2125  # Xenium-registered H&E native resolution


LABEL_MAP = {
    "small_airway": "normal_airway",
    "large_airway": "normal_airway",

    "normal_alveoli": "preserved_alveoli",
    "minimally_remodeled_alveoli": "preserved_alveoli",

    "fibrosis": "fibrotic_remodeling",
    "severe_fibrosis": "fibrotic_remodeling",
    "fibroblastic_focus": "fibrotic_remodeling",

    "remodeled_epithelium": "airway_epithelial_remodeling",
    "goblet_cell_metaplasia": "airway_epithelial_remodeling",
    "microscopic_honeycombing": "airway_epithelial_remodeling",
}

EXCLUDED_LABELS = {
    "artery", "venule", "muscularized_artery",
    "mixed_inflammation", "granuloma", "TLS",
    "epithelial_detachment", "epithelial_detatchment",     
    "airway_smooth_muscle", "ariway_smooth_muscle",        
    "advanced_remodeling",                                  
    "emphysema", "multinucleated_cell", "giant_cell",
    "remnant_alveoli", "interlobular_septum",
    "hyperplastic_aec",                                     
}


class RegisteredHE:
    """Thin wrapper around the per-sample registered TIFF that handles both
    pyramidal and single-level TIFFs.

    For pyramidal: read the full full-res page (series 0, page 0) as an array
    once (memmap if uncompressed, else in-memory); tile crops are numpy slices.
    We deliberately avoid level-skipping because the subsampled pages in these
    files are low-quality JPEGs that hurt model training.

    All public methods take coordinates in the same frame the GeoJSONs use
    (= full-resolution registered-H&E pixels).
    """

    def __init__(self, path: Path):
        self.path = path
        with tifffile.TiffFile(str(path)) as tf:
            page = tf.series[0].pages[0]
            self.height, self.width = page.shape[:2]
            try:
                self._arr = tifffile.memmap(str(path), series=0, level=0)
            except (ValueError, OSError):
                self._arr = tf.asarray(series=0, level=0)
            self.native_mpp = _resolution_to_mpp(page)

    def close(self):
        if hasattr(self._arr, "_mmap"):
            del self._arr

    def read_region(self, x: int, y: int, w: int, h: int) -> Image.Image:
        x1 = max(0, x)
        y1 = max(0, y)
        x2 = min(self.width, x + w)
        y2 = min(self.height, y + h)
        if x2 <= x1 or y2 <= y1:
            raise ValueError(f"Empty crop at ({x},{y})+({w},{h})")
        crop = np.asarray(self._arr[y1:y2, x1:x2])
        if crop.ndim == 2:
            crop = np.stack([crop] * 3, axis=-1)
        elif crop.shape[-1] == 4:
            crop = crop[..., :3]
        if crop.dtype != np.uint8:
            crop = np.clip(crop, 0, 255).astype(np.uint8)
        img = Image.fromarray(crop, mode="RGB")
        if (x2 - x1, y2 - y1) != (w, h):
            padded = Image.new("RGB", (w, h), (255, 255, 255))
            padded.paste(img, (x1 - x, y1 - y))
            img = padded
        return img


def _resolution_to_mpp(page) -> float:
    """Try to read microns-per-pixel from a tifffile page; fall back to default."""
    tags = page.tags
    try:
        unit = tags["ResolutionUnit"].value   
        xres = tags["XResolution"].value      
        xppu = xres[0] / xres[1] if isinstance(xres, tuple) else xres
        if unit == 3:                
            return 10_000.0 / xppu
        if unit == 2:                
            return 25_400.0 / xppu
    except (KeyError, ZeroDivisionError):
        pass
    desc = tags.get("ImageDescription")
    if desc is not None and isinstance(desc.value, str):
        for token in desc.value.split("|"):
            token = token.strip()
            if token.lower().startswith("mpp"):
                try:
                    return float(token.split("=")[-1])
                except ValueError:
                    pass
    return DEFAULT_NATIVE_MPP


def parse_annotation_label(filename: str) -> str:
    stem = Path(filename).stem
    parts = stem.rsplit("_", 1)
    if len(parts) == 2 and parts[1].isdigit():
        return parts[0]
    return stem


def load_geojson_polygon(path: Path):
    with open(path, "r") as f:
        data = json.load(f)
    if data.get("type") == "FeatureCollection":
        geom = data["features"][0]["geometry"]
    elif data.get("type") == "Feature":
        geom = data["geometry"]
    else:
        geom = data
    g = shape(geom)
    if g.is_empty:
        return g
    # Repair self-intersections / ring issues from hand-drawn tools (Shapely).
    return g.buffer(0)


def is_tissue_tile(arr: np.ndarray, threshold: float = MIN_TISSUE_FRAC) -> bool:
    if arr.ndim == 3:
        background = np.all(arr > 220, axis=2)
    else:
        background = arr > 220
    return (1.0 - background.sum() / background.size) >= threshold


def tissue_ok_under_annotation(
    arr: np.ndarray,
    polygon,
    x0: int,
    y0: int,
    threshold: float,
) -> bool:
    """True if enough non-bright pixels lie *inside the annotation* (tile ∩ polygon).

    Full-tile ``is_tissue_tile`` penalizes pale alveolar polygons where much of the
    square is lumen/outside annotation. Here we score tissue only on pixels whose
    centers fall inside ``polygon`` clipped to this native-res tile ``[x0,y0)``.
    Falls back to the full-tile rule if point-in-polygon is unavailable or too few
    in-annotation pixels exist.
    """
    h, w = arr.shape[:2]
    try:
        from shapely import contains_xy
    except ImportError:
        return is_tissue_tile(arr, threshold=threshold)

    tb = box(x0, y0, x0 + w, y0 + h)
    clip = polygon.intersection(tb)
    if clip.is_empty:
        return False
    clip = clip.buffer(0)
    if clip.is_empty or not clip.is_valid:
        return is_tissue_tile(arr, threshold=threshold)

    local = translate(clip, xoff=-float(x0), yoff=-float(y0))
    yy, xx = np.mgrid[0:h, 0:w].astype(np.float64)
    inside = contains_xy(local, xx, yy)
    n_in = int(inside.sum())
    if n_in < 64:
        return is_tissue_tile(arr, threshold=threshold)

    bg = np.all(arr > 220, axis=2)
    tissue = ~bg
    frac = float(tissue[inside].sum()) / float(n_in)
    return frac >= threshold


def find_registered_tif(entry: SampleEntry) -> Path | None:
    """Locate the downloaded registered-H&E TIFF for a sample, tolerating
    both ``.tif`` and ``.tiff`` extensions."""
    for ext in (".tif", ".tiff"):
        for cand in entry.candidate_filenames:
            p = REGISTERED_DIR / f"{entry.gsm}_{cand}_registered_HE{ext}"
            if p.exists():
                return p
    for p in REGISTERED_DIR.glob(
        f"{entry.gsm}_*_registered_HE.tif*"
    ):
        return p
    return None


def extract_tiles_from_polygon(
    he: RegisteredHE,
    polygon,
    tile_size: int,
    scale: float,
    min_overlap: float = MIN_POLYGON_OVERLAP,
    min_tissue: float = MIN_TISSUE_FRAC,
) -> list[tuple[Image.Image, int, int, float]]:
    """Yield non-overlapping tiles whose intersection with ``polygon`` is at
    least ``min_overlap`` of the tile area and whose tissue fraction is at
    least ``min_tissue``.

    ``scale`` = tile side in native pixels / tile_size (so scale>1 when we
    downsample to reach TARGET_MPP).
    """
    minx, miny, maxx, maxy = (int(v) for v in polygon.bounds)
    tile_native = int(round(tile_size * scale))
    out = []
    for y in range(miny, maxy, tile_native):
        for x in range(minx, maxx, tile_native):
            tbox = box(x, y, x + tile_native, y + tile_native)
            overlap = polygon.intersection(tbox).area / tbox.area
            if overlap < min_overlap:
                continue
            try:
                img = he.read_region(x, y, tile_native, tile_native)
            except ValueError:
                continue
            arr_nat = np.asarray(img)
            if not tissue_ok_under_annotation(
                arr_nat, polygon, x, y, min_tissue
            ):
                continue
            if tile_native != tile_size:
                img = img.resize((tile_size, tile_size), Image.LANCZOS)
            out.append((img, x, y, float(overlap)))
    return out


def select_cohort(samples_arg: str | None) -> list[SampleEntry]:
    if samples_arg:
        wanted = [s.strip() for s in samples_arg.split(",") if s.strip()]
        return [by_folder(w) for w in wanted]
    return list(SAMPLES)


def run(
    cohort: list[SampleEntry],
    out_dir: Path,
    *,
    target_mpp: float = TARGET_MPP,
    tile_size: int = TILE_SIZE,
    min_overlap: float = MIN_POLYGON_OVERLAP,
    min_tissue: float = MIN_TISSUE_FRAC,
) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    for cls in set(LABEL_MAP.values()):
        (out_dir / cls).mkdir(parents=True, exist_ok=True)

    metadata: list[dict] = []
    stats: dict[str, dict[str, int]] = defaultdict(
        lambda: {"polygons": 0, "tiles": 0})
    skipped_labels: dict[str, int] = defaultdict(int)
    missing_tif: list[str] = []

    for entry in cohort:
        print(f"\n{'─' * 60}")
        print(f"{entry.folder}  (TMA{entry.tma}, {entry.gsm}, {entry.status})")
        print(f"{'─' * 60}")
        tif_path = find_registered_tif(entry)
        if tif_path is None:
            print(f"  [skip] no registered-HE TIFF under {REGISTERED_DIR}")
            missing_tif.append(entry.folder)
            continue

        he = RegisteredHE(tif_path)
        scale = target_mpp / he.native_mpp
        tile_native = int(round(tile_size * scale))
        print(f"  TIFF:     {tif_path.name}")
        print(f"  size:     {he.width} x {he.height}")
        print(f"  MPP:      native={he.native_mpp:.4f}  target={target_mpp:.3f}  "
              f"(scale={scale:.2f}, native tile={tile_native}px → "
              f"{tile_size}px out)")

        ann_dir = ANNOTATION_DIR / f"IPFTMA{entry.tma}_annotations" / entry.folder
        if not ann_dir.is_dir():
            print(f"  [skip] no annotation folder: {ann_dir}")
            he.close()
            continue

        for gj in sorted(ann_dir.glob("*.geojson")):
            original_label = parse_annotation_label(gj.name)
            if original_label in LABEL_MAP:
                class_name = LABEL_MAP[original_label]
            elif original_label in EXCLUDED_LABELS:
                skipped_labels[original_label] += 1
                continue
            else:
                print(f"    ! unknown label {original_label!r} → skipped")
                skipped_labels[original_label] += 1
                continue
            try:
                polygon = load_geojson_polygon(gj)
            except Exception as e:
                print(f"    ! {gj.name}: {e}")
                continue
            if polygon.is_empty or not polygon.is_valid:
                print(f"    ! {gj.name}: invalid polygon")
                continue

            tiles = extract_tiles_from_polygon(
                he, polygon, tile_size, scale,
                min_overlap=min_overlap, min_tissue=min_tissue)
            stats[class_name]["polygons"] += 1
            stats[class_name]["tiles"] += len(tiles)

            if not tiles:
                print(f"    {gj.name} ({class_name}): 0 tiles")
                continue

            for i, (img, x, y, overlap) in enumerate(tiles):
                tile_id = (f"TMA{entry.tma}_{entry.folder}_{original_label}_"
                           f"{gj.stem}_tile_{i}")
                (out_dir / class_name / f"{tile_id}.png").parent.mkdir(
                    parents=True, exist_ok=True)
                img.save(out_dir / class_name / f"{tile_id}.png")
                metadata.append({
                    "tile_id": tile_id,
                    "class": class_name,
                    "original_label": original_label,
                    "donor": entry.folder,
                    "gsm": entry.gsm,
                    "tma": entry.tma,
                    "annotation_file": gj.name,
                    "x": x, "y": y,
                    "tile_native_px": tile_native,
                    "tile_output_px": tile_size,
                    "target_mpp": target_mpp,
                    "native_mpp": he.native_mpp,
                    "polygon_overlap": round(overlap, 4),
                    "filepath": str(
                        (out_dir / class_name / f"{tile_id}.png")
                        .relative_to(PROJECT_ROOT)),
                })
            print(f"    {gj.name} ({class_name}): {len(tiles)} tiles")

        he.close()

    meta_csv = out_dir / "metadata.csv"
    with open(meta_csv, "w", newline="") as f:
        fields = ["tile_id", "class", "original_label", "donor", "gsm", "tma",
                  "annotation_file", "x", "y", "tile_native_px",
                  "tile_output_px", "target_mpp", "native_mpp",
                  "polygon_overlap", "filepath"]
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(metadata)

    print(f"\n{'=' * 60}")
    print("EXTRACTION COMPLETE")
    print(f"{'=' * 60}")
    print(f"\nTotal tiles: {len(metadata)}")
    print(f"Metadata:    {meta_csv.relative_to(PROJECT_ROOT)}")
    print(f"\n  {'class':<32} {'polygons':>10} {'tiles':>10}")
    print(f"  {'-' * 54}")
    for cls in sorted(stats):
        s = stats[cls]
        print(f"  {cls:<32} {s['polygons']:>10} {s['tiles']:>10}")
    total_poly = sum(s["polygons"] for s in stats.values())
    print(f"  {'-' * 54}")
    print(f"  {'TOTAL':<32} {total_poly:>10} {len(metadata):>10}")
    if skipped_labels:
        print("\nExcluded label tallies:")
        for k, v in sorted(skipped_labels.items(), key=lambda x: -x[1]):
            print(f"  {k}: {v}")
    if missing_tif:
        print("\nDonors skipped (no registered-HE TIFF locally):")
        for d in missing_tif:
            print(f"  {d}")
        print("  → run `python src/preprocessing/download_registered_he.py` "
              "to fetch them.")


def main():
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--samples", default=None,
                   help="Restrict extraction to a comma-separated list of "
                        "annotation folder names (e.g. VUILD96MA,VUILD107MA).")
    p.add_argument("--out-dir", default=str(TILES_DIR),
                   help=f"Output directory (default: {TILES_DIR}).")
    p.add_argument("--target-mpp", type=float, default=TARGET_MPP,
                   help=f"Target microns/pixel for the output tiles "
                        f"(default: {TARGET_MPP} µm/px, ~20× — the training "
                        f"MPP of all 8 benchmark FMs). Use 1.0 for ~10× "
                        f"architectural context.")
    p.add_argument("--tile-size", type=int, default=TILE_SIZE,
                   help=f"Output tile side in pixels (default: {TILE_SIZE} — "
                        f"CONCH's native input; UNI2-h/GigaPath downsample to "
                        f"256, Virchow2/H-optimus/OpenMidnight downsample to "
                        f"224 at embed time).")
    p.add_argument("--min-overlap", type=float, default=MIN_POLYGON_OVERLAP,
                   help=f"Minimum tile ∩ polygon area / tile area "
                        f"(default: {MIN_POLYGON_OVERLAP}). Lower further "
                        f"(~0.3) if yield on rare classes is <30 tiles/donor.")
    p.add_argument("--min-tissue", type=float, default=MIN_TISSUE_FRAC,
                   help=f"Minimum tissue fraction (non-background) "
                        f"(default: {MIN_TISSUE_FRAC}).")
    args = p.parse_args()
    cohort = select_cohort(args.samples)
    out_dir = Path(args.out_dir)
    if not out_dir.is_absolute():
        out_dir = PROJECT_ROOT / out_dir
    if not REGISTERED_DIR.exists():
        print(f"ERROR: {REGISTERED_DIR} does not exist.\n"
              f"Run `python src/preprocessing/download_registered_he.py` first.",
              file=sys.stderr)
        sys.exit(2)
    run(cohort, out_dir,
        target_mpp=args.target_mpp,
        tile_size=args.tile_size,
        min_overlap=args.min_overlap,
        min_tissue=args.min_tissue)


if __name__ == "__main__":
    main()
