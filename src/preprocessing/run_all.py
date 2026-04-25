"""Run All Preprocessing Steps.

Runs the complete preprocessing pipeline in order:

    Step 0: Download per-sample registered H&E TIFFs from GEO (data/GSE250346/registered_tifs/)
    Step 1: Tile Extraction     (polygon-aligned crops in per-sample pixel space)
    Step 2: Tile Quality Control (remove black, white, blurry tiles)
    Optional: Stain Normalization (Macenko H&E, ablation only)

Usage:
    conda activate lungmap
    python src/preprocessing/run_all.py [options]

Common options:
    --skip-download       assume TIFFs already live under registered_tifs/
    --cohort {all,supervised}        which donors to fetch (default: all 45)
    --samples VUILD96MA,VUILD107MA   fetch/extract only these folders
    --keep-gz             keep .tif.gz alongside .tif (default: delete .gz)
    --target-mpp 0.5      Step 1 magnification (µm/px; default 0.5 = 20×)
    --skip-extraction     skip Step 1
    --skip-qc             skip Step 2
    --with-stain          also run Macenko stain normalization

Outputs:
    data/GSE250346/registered_tifs/    <- Step 0 output
    outputs/IPF_GSE250346/training/tiles_raw/        <- Step 1 output
    outputs/IPF_GSE250346/training/tiles/            <- Step 2 output (default embed input)
    outputs/IPF_GSE250346/training/tiles_normalized/ <- optional ablation output
"""

import argparse
import subprocess
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
PREPROC_DIR = Path(__file__).resolve().parent


def run_step(name: str, script: Path, extra: list[str] | None = None):
    print(f"\n{'#' * 60}\n# {name}\n{'#' * 60}\n")
    cmd = [sys.executable, str(script)]
    if extra:
        cmd.extend(extra)
    result = subprocess.run(cmd, cwd=str(PROJECT_ROOT))
    if result.returncode != 0:
        print(f"\nERROR: {name} failed with exit code {result.returncode}")
        sys.exit(result.returncode)
    print(f"\n[OK] {name} completed")


def main():
    p = argparse.ArgumentParser(description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--skip-download", action="store_true",
                   help="Skip Step 0 (download registered H&E TIFFs)")
    p.add_argument("--skip-extraction", action="store_true",
                   help="Skip Step 1 (tile extraction)")
    p.add_argument("--skip-qc", action="store_true",
                   help="Skip Step 2 (tile quality control)")
    p.add_argument("--with-stain", action="store_true",
                   help="Run Macenko stain normalization as an ablation")
    p.add_argument("--cohort", choices=("all", "supervised"), default="all",
                   help="Cohort for Step 0 (default: all 45 donors; 3 will be "
                        "reported as unavailable because no registered H&E "
                        "exists on GEO for them).")
    p.add_argument("--samples", default=None,
                   help="Comma-separated folder names to restrict Step 0+1 to")
    p.add_argument("--keep-gz", action="store_true",
                   help="Keep .tif.gz after decompression in Step 0 "
                        "(default: delete it to save ~500 MB/sample).")
    p.add_argument("--target-mpp", type=float, default=None,
                   help="Step 1 output resolution (µm/px). Default = tile_"
                        "extraction.py default (0.5 µm/px, ~20×).")
    p.add_argument("--min-overlap", type=float, default=None,
                   help="Step 1 min polygon overlap (default: 0.50).")
    args = p.parse_args()

    print("=" * 60)
    print("LungMAP Metaplasia - Full Preprocessing Pipeline")
    print("=" * 60)

    if not args.skip_download:
        extra = ["--cohort", args.cohort]
        if args.samples:
            extra += ["--samples", args.samples]
        if args.keep_gz:
            extra.append("--keep-gz")
        run_step(
            "Step 0: Download registered H&E TIFFs",
            PREPROC_DIR / "download_registered_he.py",
            extra,
        )
    else:
        print("\n[SKIP] Step 0: Download")

    if not args.skip_extraction:
        extra = []
        if args.samples:
            extra += ["--samples", args.samples]
        if args.target_mpp is not None:
            extra += ["--target-mpp", str(args.target_mpp)]
        if args.min_overlap is not None:
            extra += ["--min-overlap", str(args.min_overlap)]
        run_step(
            "Step 1: Tile Extraction",
            PREPROC_DIR / "tile_extraction.py",
            extra,
        )
    else:
        print("\n[SKIP] Step 1: Tile Extraction")

    if not args.skip_qc:
        run_step(
            "Step 2: Tile Quality Control",
            PREPROC_DIR / "tile_qc.py",
        )
    else:
        print("\n[SKIP] Step 2: Tile Quality Control")

    if args.with_stain:
        run_step(
            "Optional Step 3: Stain Normalization",
            PREPROC_DIR / "stain_normalize.py",
        )
    else:
        print("\n[SKIP] Optional Step 3: Stain Normalization")
        print("       Raw QC-passed tiles are the default model input.")

    print(f"\n{'=' * 60}\nPREPROCESSING COMPLETE\n{'=' * 60}")
    final_dir = "outputs/IPF_GSE250346/training/tiles_normalized" if args.with_stain else "outputs/IPF_GSE250346/training/tiles"
    embeds_dir = "outputs/IPF_GSE250346/training/embeddings_macenko" if args.with_stain else "outputs/IPF_GSE250346/training/embeddings"
    print(f"\nFinal tiles ready at: {PROJECT_ROOT / final_dir}")
    print("Next step:")
    print(f"  python src/embed_extraction.py <model_name> "
          f"--tiles-dir {final_dir} --embeds-dir {embeds_dir}")


if __name__ == "__main__":
    main()
