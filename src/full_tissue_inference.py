"""
Full-Tissue Inference + Candidate Regions (Script 3/4)

Loads tiles, extracts embeddings via foundation model, applies deployed tile
classifier, and groups high-probability tiles into candidate regions.

Usage:
    python src/full_tissue_inference.py \
      --model H-optimus-1 \
      --samples VUILD96MA
      # Path arguments use defaults mirroring the new modular structure (outputs/...)

Optional flags:
    --skip-embed    If embeddings already extracted, skip GPU pass
    --cleanup-tiles Delete tiles PNGs for donor after embedding
"""

from __future__ import annotations

import argparse
import io
import shutil
import sys
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
import requests
import torch
try:
    from huggingface_hub.errors import GatedRepoError
except ImportError:
    GatedRepoError = Exception  # fallback for older huggingface_hub versions
from PIL import Image
from scipy import ndimage
from scipy.stats import entropy
from tqdm import tqdm

# Add preprocessing dir to path so we can import models from embed_extraction
_SCRIPT_DIR = Path(__file__).resolve().parent
if str(_SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPT_DIR))

try:
    from embed_extraction import get_model_and_transform
except ImportError:
    print("WARNING: Could not import get_model_and_transform from embed_extraction.py. "
          "Make sure you run this script from the project root.", file=sys.stderr)
    sys.exit(1)

PROJECT_ROOT = Path(__file__).resolve().parent.parent

# Short names mapping for probability columns
CLS_TO_PROB_COL = {
    "airway_epithelial_remodeling": "prob_aer",
    "fibrotic_remodeling": "prob_fr",
    "normal_airway": "prob_na",
    "preserved_alveoli": "prob_pa",
}

REGION_FIELDS = [
    "region_id",
    "donor",
    "pred_class",
    "x_min",
    "y_min",
    "x_max",
    "y_max",
    "n_tiles",
    "mean_prob",
    "max_prob",
    "overlaps_annotation",
    "novel",
]

def load_deployment_model(model_dir: Path, model_name: str):
    prefix = model_name.replace("/", "_")
    
    scaler_path = model_dir / f"{prefix}_scaler.joblib"
    pca_path = model_dir / f"{prefix}_pca.joblib"
    clf_path = model_dir / f"{prefix}_classifier.joblib"
    le_path = model_dir / f"{prefix}_label_encoder.joblib"
    
    if not all(p.exists() for p in [scaler_path, pca_path, clf_path, le_path]):
        raise RuntimeError(f"Deployment artifacts for {model_name} not found in {model_dir}")
        
    scaler = joblib.load(scaler_path)
    pca = joblib.load(pca_path)
    clf = joblib.load(clf_path)
    le = joblib.load(le_path)
    return scaler, pca, clf, le


def normalize_endpoint(base_url: str) -> str:
    return base_url.rstrip("/")


def remote_load_model(base_url: str, model_name: str, timeout_s: int) -> dict:
    resp = requests.post(
        f"{normalize_endpoint(base_url)}/load_model",
        json={"model_name": model_name, "cleanup_previous_cache": True},
        timeout=timeout_s,
    )
    resp.raise_for_status()
    return resp.json()


def remote_embed_batch(base_url: str, batch_paths: list[Path], timeout_s: int) -> np.ndarray:
    files = []
    handles = []
    try:
        for path in batch_paths:
            handle = path.open("rb")
            handles.append(handle)
            files.append(("files", (path.name, handle, "image/png")))
        resp = requests.post(
            f"{normalize_endpoint(base_url)}/embed",
            files=files,
            timeout=timeout_s,
        )
        resp.raise_for_status()
        return np.load(io.BytesIO(resp.content))
    finally:
        for handle in handles:
            handle.close()


def resolve_tile_path(raw_path: str | Path, tiles_dir: Path) -> Path:
    """Resolve a tile path from metadata.

    Supports:
      - absolute paths
      - paths relative to `tiles_dir` (new metadata format)
      - paths relative to project root / tiles parent (older metadata format)
    """
    path = Path(raw_path)
    candidates = [path] if path.is_absolute() else [
        tiles_dir / path,
        PROJECT_ROOT / path,
        tiles_dir.parent / path,
    ]
    for candidate in candidates:
        if candidate.exists():
            return candidate
    return candidates[0]


def extract_candidate_regions(df: pd.DataFrame, donor: str) -> tuple[pd.DataFrame, list[dict]]:
    """Group spatially adjacent tiles into regions.
    
    Rules:
    - 8-neighbor connectivity
    - 1-tile gap bridging
    - >= 3 tiles
    - mean(prob_predicted_class) >= 0.7
    """
    if len(df) == 0:
        return df, []
        
    tile_size = df['tile_native_px'].iloc[0] if 'tile_native_px' in df.columns else 244
    
    min_x, min_y = df['x'].min(), df['y'].min()
    
    df = df.copy()
    df['grid_x'] = (df['x'] - min_x) // tile_size
    df['grid_y'] = (df['y'] - min_y) // tile_size
    
    width = int(df['grid_x'].max() + 1)
    height = int(df['grid_y'].max() + 1)
    
    regions_info = []
    df['region_id'] = ""
    
    for cls in df['pred_class'].unique():
        cls_df = df[df['pred_class'] == cls]
        prob_col = CLS_TO_PROB_COL.get(cls, f"prob_{cls}")
        coord_to_index = {
            (int(grid_x), int(grid_y)): idx
            for idx, grid_x, grid_y in zip(cls_df.index, cls_df['grid_x'], cls_df['grid_y'])
        }
        
        cls_grid = np.zeros((height, width), dtype=bool)
        cls_grid[cls_df['grid_y'].values, cls_df['grid_x'].values] = True
        
        # Dilate by 1 to bridge 1-tile gaps
        dilated = ndimage.binary_dilation(cls_grid, structure=np.ones((3, 3)))
        
        # Label connected components (8-neighbor)
        labeled, num_features = ndimage.label(dilated, structure=np.ones((3, 3)))
        
        # Mask back to only actual tiles
        actual_labeled = labeled * cls_grid
        
        for i in range(1, num_features + 1):
            region_mask = (actual_labeled == i)
            if not np.any(region_mask):
                continue
                
            region_indices = np.where(region_mask)
            y_coords = region_indices[0]
            x_coords = region_indices[1]
            
            # Recover exact tile members, not the Cartesian product of x/y coords.
            region_idx = [
                coord_to_index[(int(grid_x), int(grid_y))]
                for grid_y, grid_x in zip(y_coords.tolist(), x_coords.tolist())
            ]
            region_df = df.loc[region_idx]
            n_tiles = len(region_df)
            
            # Minimum 3 tiles
            if n_tiles < 3:
                continue
                
            # Mean probability >= 0.7
            mean_prob = region_df[prob_col].mean()
            if mean_prob < 0.7:
                continue
                
            # Valid region
            rid = f"{donor}_{cls}_{i}"
            df.loc[region_idx, 'region_id'] = rid
            
            x_min, x_max = int(region_df['x'].min()), int(region_df['x'].max() + tile_size)
            y_min, y_max = int(region_df['y'].min()), int(region_df['y'].max() + tile_size)
            
            overlaps_ann = bool(region_df['in_any_annotation'].any()) if 'in_any_annotation' in df.columns else False
            
            regions_info.append({
                'region_id': rid,
                'donor': donor,
                'pred_class': cls,
                'x_min': x_min, 'y_min': y_min, 'x_max': x_max, 'y_max': y_max,
                'n_tiles': n_tiles,
                'mean_prob': round(mean_prob, 4),
                'max_prob': round(region_df[prob_col].max(), 4),
                'overlaps_annotation': overlaps_ann,
                'novel': not overlaps_ann,
            })
            
    df = df.drop(columns=['grid_x', 'grid_y'])
    return df, regions_info


def main():
    parser = argparse.ArgumentParser(description="Full-Tissue Inference & Candidate Regions")
    parser.add_argument("--tiles-dir", default=str(PROJECT_ROOT / "outputs/IPF_GSE250346/full_tissue_inference/tiles"), help="Directory containing tiles & metadata.csv")
    parser.add_argument("--model-dir", default=str(PROJECT_ROOT / "outputs/IPF_GSE250346/training/models/tile_classifier"), help="Directory with .joblib artifacts")
    parser.add_argument("--output-dir", default=str(PROJECT_ROOT / "outputs/IPF_GSE250346/full_tissue_inference/predictions"), help="Outputs directory")
    parser.add_argument("--embeddings-dir", default=None, help="Optional directory containing cached per-donor embedding .npy files")
    parser.add_argument("--model", required=True, help="Foundation model name (e.g. H-optimus-1)")
    parser.add_argument("--samples", default=None, help="Comma-separated donors")
    parser.add_argument("--skip-embed", action="store_true", help="Skip embedding if .npy exists")
    parser.add_argument("--cleanup-tiles", action="store_true", help="Delete PNGs after embedding")
    parser.add_argument("--batch-size", type=int, default=32)
    parser.add_argument(
        "--remote-endpoint",
        default=None,
        help="FastAPI base URL for remote GPU embeddings (for example Colab + ngrok).",
    )
    parser.add_argument(
        "--remote-timeout-seconds",
        type=int,
        default=900,
        help="HTTP timeout for remote load/embed calls (default: 900).",
    )
    args = parser.parse_args()

    tiles_dir = Path(args.tiles_dir)
    model_dir = Path(args.model_dir)
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    embeds_dir = Path(args.embeddings_dir) if args.embeddings_dir else (out_dir / "embeddings")
    embeds_dir.mkdir(parents=True, exist_ok=True)

    if not (tiles_dir / "metadata.csv").exists():
        print(f"ERROR: {tiles_dir}/metadata.csv not found.")
        sys.exit(1)

    df_meta = pd.read_csv(tiles_dir / "metadata.csv")
    if args.samples:
        wanted = [s.strip() for s in args.samples.split(",")]
        df_meta = df_meta[df_meta["donor"].isin(wanted)].copy()

    donors = df_meta["donor"].unique()
    if len(donors) == 0:
        print("No tiles found for specified samples.")
        sys.exit(0)

    print(f"Loaded metadata: {len(df_meta)} tiles, {len(donors)} donors.")

    # Only load NN if we are doing embedding
    model_nn, transform, device = None, None, None
    scaler, pca, clf, le = None, None, None, None
    classes = []

    all_tile_preds = []
    all_regions = []
    summary = []
    
    scaler, pca, clf, le = load_deployment_model(model_dir, args.model)
    classes = list(le.classes_)
    remote_mode = bool(args.remote_endpoint)

    if remote_mode and args.skip_embed:
        print("Remote endpoint provided, but --skip-embed is set. Existing per-donor embeddings will be used when present.")
    if remote_mode and not args.skip_embed:
        print(f"Using remote embedding endpoint: {normalize_endpoint(args.remote_endpoint)}")
        remote_info = remote_load_model(args.remote_endpoint, args.model, args.remote_timeout_seconds)
        loaded = remote_info.get("loaded_model", args.model)
        device_name = remote_info.get("device", "unknown")
        print(f"Remote model ready: {loaded} on {device_name}")
    
    for donor in donors:
        print(f"\n--- Processing Donor: {donor} ---")
        df_donor = df_meta[df_meta["donor"] == donor].reset_index(drop=True)
        img_paths = [resolve_tile_path(p, tiles_dir) for p in df_donor["filepath"]]
        missing_paths = [str(path) for path in img_paths if not path.exists()]
        if missing_paths:
            preview = "\n".join(f"    - {path}" for path in missing_paths[:10])
            extra = "" if len(missing_paths) <= 10 else f"\n    ... {len(missing_paths) - 10} more"
            raise FileNotFoundError(
                f"Missing {len(missing_paths)} tile files for {donor}. "
                f"Refusing to substitute blank images.\n{preview}{extra}"
            )
        emb_file = embeds_dir / f"{donor}_{args.model}_embeddings.npy"
        
        # 3a. Extract Embeddings
        if args.skip_embed and emb_file.exists():
            print(f"  [Embed] Loading existing embeddings for {donor}")
            embeddings = np.load(emb_file)
            if len(embeddings) != len(df_donor):
                print(f"  ERROR: existing embedding size ({len(embeddings)}) != tile count ({len(df_donor)})")
                sys.exit(1)
        else:
            if remote_mode:
                print(f"  [Embed] Requesting embeddings from remote endpoint for {len(img_paths)} tiles...")
                embeddings = []
                for i in tqdm(range(0, len(img_paths), args.batch_size)):
                    batch_paths = img_paths[i : i + args.batch_size]
                    emb = remote_embed_batch(
                        args.remote_endpoint,
                        batch_paths,
                        args.remote_timeout_seconds,
                    )
                    if emb.shape[0] != len(batch_paths):
                        raise RuntimeError(
                            f"Remote endpoint returned {emb.shape[0]} embeddings for "
                            f"{len(batch_paths)} tiles."
                        )
                    embeddings.append(emb)
            else:
                if model_nn is None:
                    device = "cuda" if torch.cuda.is_available() else "cpu"
                    print(f"  [Embed] Loading {args.model} to {device}...")
                    try:
                        model_nn, transform = get_model_and_transform(args.model, device)
                    except GatedRepoError as exc:
                        raise SystemExit(
                            f"ERROR: Cannot load {args.model}. Hugging Face access is gated in this "
                            "environment. Use an approved HF_TOKEN-backed account or precompute "
                            "embeddings in an authorized environment and rerun with --skip-embed."
                        ) from exc
                
                print(f"  [Embed] Extracting {len(img_paths)} tiles...")
                embeddings = []
                
                with torch.inference_mode():
                    for i in tqdm(range(0, len(img_paths), args.batch_size)):
                        batch_paths = img_paths[i : i + args.batch_size]
                        batch_tensors = []
                        
                        for p in batch_paths:
                            try:
                                with Image.open(p) as img:
                                    batch_tensors.append(transform(img.convert("RGB")))
                            except Exception as exc:
                                raise RuntimeError(f"Failed to read tile image: {p}") from exc
                            
                        batch_tensor = torch.stack(batch_tensors).to(device)
                        
                        if args.model == "CONCH":
                            emb = model_nn.encode_image(batch_tensor, proj_contrast=False, normalize=False)
                        elif args.model == "Virchow2":
                            output = model_nn(batch_tensor)
                            emb = torch.cat([output[:, 0], output[:, 5:].mean(1)], dim=-1)
                        else:
                            emb = model_nn(batch_tensor)
                            if emb.ndim == 3:
                                emb = emb[:, 0, :]
                                
                        embeddings.append(emb.cpu().numpy())
                
            embeddings = np.concatenate(embeddings, axis=0)
            np.save(emb_file, embeddings)
            print(f"  [Embed] Saved to {emb_file.name}")
            
            if args.cleanup_tiles:
                d_dir = tiles_dir / donor
                if d_dir.exists():
                    shutil.rmtree(d_dir)
                    print(f"  [Embed] Deleted tile PNGs for {donor}")

        # 3b. Classification
        print(f"  [Predict] Running inference...")
        X_scaled = scaler.transform(embeddings)
        X_pca = pca.transform(X_scaled)
        probs = clf.predict_proba(X_pca)
        preds_idx = clf.predict(X_pca)
        
        df_donor['pred_class'] = le.inverse_transform(preds_idx)
        df_donor['max_prob'] = probs.max(axis=1)
        df_donor['entropy'] = entropy(probs, axis=1)
        
        # Assign 4-class probabilities
        for i, cls in enumerate(classes):
            col = CLS_TO_PROB_COL.get(cls, f"prob_{cls}")
            df_donor[col] = probs[:, i]
            
        # 3c. Group candidate regions
        print(f"  [Regions] Grouping candidate regions...")
        df_donor, regions_info = extract_candidate_regions(df_donor, donor)
        
        # Accumulate
        all_tile_preds.append(df_donor)
        all_regions.extend(regions_info)

        # Output per-donor CSVs
        df_donor.to_csv(out_dir / f"{donor}_tile_predictions.csv", index=False)
        pd.DataFrame(regions_info, columns=REGION_FIELDS).to_csv(
            out_dir / f"{donor}_candidate_regions.csv",
            index=False,
        )
            
        # Summary
        n_aer = (df_donor['pred_class'] == 'airway_epithelial_remodeling').sum()
        in_ann_col = 'in_any_annotation' if 'in_any_annotation' in df_donor.columns else None
        
        if in_ann_col:
            n_novel_aer = ((df_donor['pred_class'] == 'airway_epithelial_remodeling') & (~df_donor[in_ann_col])).sum()
        else:
            n_novel_aer = 0
            
        summary.append({
            'donor': donor,
            'n_tiles': len(df_donor),
            'n_predicted_aer': n_aer,
            'n_novel_aer': n_novel_aer,
            'fraction_remodeling': round(n_aer / len(df_donor), 4) if len(df_donor) > 0 else 0,
            'n_regions': len(regions_info)
        })
        print(f"  -> {n_aer} AER tiles, {n_novel_aer} novel AER tiles, {len(regions_info)} total candidate regions.")

    # Concat all donors
    if len(all_tile_preds) > 0:
        pd.concat(all_tile_preds).to_csv(out_dir / "all_tile_predictions.csv", index=False)
    pd.DataFrame(all_regions, columns=REGION_FIELDS).to_csv(
        out_dir / "all_candidate_regions.csv",
        index=False,
    )
    if len(summary) > 0:
        pd.DataFrame(summary).to_csv(out_dir / "summary.csv", index=False)
        
    print(f"\nAll DONE. Output saved to {out_dir}")

if __name__ == "__main__":
    main()
