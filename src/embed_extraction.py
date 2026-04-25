"""
Step 2 of the LungMAP Metaplasia Pipeline: Embedding Extraction

Loads the 448x448 @ 0.5 µm/px (~20x) tiles extracted in Step 1 and passes them
through frozen pathology foundation models to extract feature embeddings.
Saves outputs as .npy matrices.

Usage:
    conda activate lungmap
    python src/embed_extraction.py <model_name> \\
        --tiles-dir outputs/IPF_GSE250346/training/tiles --embeds-dir outputs/IPF_GSE250346/training/embeddings

Per-model input coverage (input tiles arrive at 448×448; each model's transform
resizes to its native input):

    Model         Native input   Resize from 448   Normalization source
    -------------------------------------------------------------------------
    CONCH         448×448        identity          Built-in CONCH transform
    CONCHv1.5     448×448        identity          ImageNet mean/std (bicubic)
    UNI2-h        224×224        2.00×  LANCZOS    timm resolve_data_config
    Virchow2      224×224        2.00×  LANCZOS    timm resolve_data_config
    Prov-GigaPath 256 short→224  LANCZOS+center    ImageNet mean/std (matches demo)
    H-optimus-1   224×224        2.00×  BILINEAR   Bioptimus custom mean/std
    OpenMidnight  224×224        2.00×  BILINEAR   ImageNet mean/std
    GenBio-PathFM 224×224        2.00×  BILINEAR   Custom pathology mean/std

All 8 models were pretrained at 0.5 µm/px (20x equivalent), which is our Step 1
TARGET_MPP. No model is fed an upsampled image.
"""

from __future__ import annotations

import os
import sys
import argparse
import numpy as np
import pandas as pd
from PIL import Image
from pathlib import Path
from tqdm import tqdm

from huggingface_hub import login



# ──────────────────────────────────────────────
# Configuration
# ──────────────────────────────────────────────

PROJECT_ROOT = Path(__file__).resolve().parent.parent
TILES_DIR = PROJECT_ROOT / "outputs" / "IPF_GSE250346" / "training" / "tiles"
MODELS_DIR = PROJECT_ROOT / "outputs" / "IPF_GSE250346" / "training" / "models"
EMBEDS_DIR = PROJECT_ROOT / "outputs" / "IPF_GSE250346" / "training" / "embeddings"   # tiles are now 448@0.5 MPP (~20x)

# Fallback token if env var not set
HF_TOKEN = os.environ.get("HF_TOKEN")
_HF_LOGIN_ATTEMPTED = False

# ──────────────────────────────────────────────
# Helper Functions
# ──────────────────────────────────────────────

def resolve_project_path(path_arg: str | Path) -> Path:
    """Resolve CLI paths relative to the project root unless absolute."""
    path = Path(path_arg)
    if path.is_absolute():
        return path
    return PROJECT_ROOT / path


def ensure_hf_login() -> None:
    """Authenticate with Hugging Face once per process if a token is available."""
    global _HF_LOGIN_ATTEMPTED
    if _HF_LOGIN_ATTEMPTED:
        return
    _HF_LOGIN_ATTEMPTED = True
    if HF_TOKEN:
        login(token=HF_TOKEN)


def load_tiles_and_metadata(tiles_dir: Path):
    """Load metadata and verify tile image paths."""
    metadata_path = tiles_dir / "metadata.csv"
    if not metadata_path.exists():
        raise FileNotFoundError(f"Missing {metadata_path}. Run tile extraction and QC first.")
    
    df = pd.read_csv(metadata_path)
    
    # Use filepath from metadata directly (set by preprocessing pipeline)
    if "filepath" in df.columns:
        df["filepath"] = df["filepath"].apply(Path)
    else:
        # Fallback: reconstruct paths
        df["filepath"] = df.apply(
            lambda row: tiles_dir / row["class"] / f"{row['tile_id']}.png",
            axis=1
        )
    
    # Filter to files that actually exist
    valid_mask = df["filepath"].apply(lambda p: p.exists())
    missing_count = (~valid_mask).sum()
    if missing_count > 0:
        print(f"WARNING: {missing_count} tiles in metadata are missing from disk")
    
    df = df[valid_mask].reset_index(drop=True)
    return df


def get_model_and_transform(model_name: str, device: str):
    """Load model weights from HuggingFace Hub using tool-specific workflows."""
    import torch
    import torchvision.transforms as T
    import timm

    ensure_hf_login()
    
    # Define common transforms for standard timm models
    imagenet_mean = (0.485, 0.456, 0.406)
    imagenet_std = (0.229, 0.224, 0.225)
    
    if model_name == "CONCH":
        # CONCH requires its custom open_clip fork
        from conch.open_clip_custom import create_model_from_pretrained
        model, transform = create_model_from_pretrained('conch_ViT-B-16', "hf_hub:MahmoodLab/conch", hf_auth_token=HF_TOKEN)
        
    elif model_name == "CONCHv1_5":
        # CONCH v1.5 upgraded to ViT-Large (1024 dim) and 448x448 img size native.
        # It dropped the 'visual.' wrapper, breaking open_clip backward compat.
        from huggingface_hub import hf_hub_download
        
        local_ckpt = hf_hub_download("MahmoodLab/conchv1_5", "pytorch_model_vision.bin", token=HF_TOKEN)
        ckpt = torch.load(local_ckpt, map_location="cpu")
        
        # Strip 'trunk.' prefix
        mapped_ckpt = {}
        for k, v in ckpt.items():
            mapped_ckpt[k.replace('trunk.', '') if k.startswith('trunk.') else k] = v
            
        model = timm.create_model(
            'vit_large_patch16_384', 
            pretrained=False, 
            num_classes=0, 
            img_size=448, 
            dynamic_img_size=True
        )
        model.load_state_dict(mapped_ckpt, strict=False)
        
        # CONCHv1.5 was pretrained at 448x448 — feeding 224 here (previous bug)
        # silently degraded zero-shot retrieval. Our Step 1 tiles are already
        # 448x448 so this is typically an identity op; the Resize is kept as a
        # safety net for any non-448 input.
        transform = T.Compose([
            T.Resize((448, 448), interpolation=T.InterpolationMode.BICUBIC),
            T.ToTensor(),
            T.Normalize(mean=imagenet_mean, std=imagenet_std)
        ])
        
    elif model_name == "UNI2-h":
        from timm.data import resolve_data_config
        from timm.data.transforms_factory import create_transform
        
        timm_kwargs = {
            'img_size': 224, 
            'patch_size': 14, 
            'depth': 24,
            'num_heads': 24,
            'init_values': 1e-5, 
            'embed_dim': 1536,
            'mlp_ratio': 2.66667*2,
            'num_classes': 0, 
            'no_embed_class': True,
            'mlp_layer': timm.layers.SwiGLUPacked, 
            'act_layer': torch.nn.SiLU, 
            'reg_tokens': 8, 
            'dynamic_img_size': True
        }
        model = timm.create_model("hf-hub:MahmoodLab/UNI2-h", pretrained=True, **timm_kwargs)
        transform = create_transform(**resolve_data_config(model.pretrained_cfg, model=model))
        
    elif model_name == "Virchow2":
        from timm.data import resolve_data_config
        from timm.data.transforms_factory import create_transform
        
        model = timm.create_model(
            "hf-hub:paige-ai/Virchow2", 
            pretrained=True, 
            mlp_layer=timm.layers.SwiGLUPacked, 
            act_layer=torch.nn.SiLU
        )
        transform = create_transform(**resolve_data_config(model.pretrained_cfg, model=model))
        
    elif model_name == "OpenMidnight":
        # OpenMidnight is a finetuned DINOv2 ViT-G loaded via torch.hub
        from huggingface_hub import hf_hub_download
        
        # Download checkpoint
        ckpt_path = hf_hub_download(repo_id="SophontAI/OpenMidnight", filename="teacher_checkpoint_load.pt", token=HF_TOKEN)
        
        # Load base DINOv2 ViT-G architecture (no pretrained weights)
        model = torch.hub.load('facebookresearch/dinov2', 'dinov2_vitg14_reg', pretrained=False)
        
        # Load OpenMidnight weights with pos_embed override (392 → 224 resolution)
        checkpoint = torch.load(ckpt_path, map_location="cpu")
        pos_embed = checkpoint["pos_embed"]
        model.pos_embed = torch.nn.parameter.Parameter(pos_embed)
        model.load_state_dict(checkpoint)
        
        transform = T.Compose([
            T.Resize((224, 224)),
            T.ToTensor(),
            T.Normalize(mean=imagenet_mean, std=imagenet_std)
        ])
        
    elif model_name == "GigaPath":
        # Prov-GigaPath (Microsoft, Nature 2024) — tile encoder only
        model = timm.create_model("hf_hub:prov-gigapath/prov-gigapath", pretrained=True)
        transform = T.Compose([
            T.Resize(256, interpolation=T.InterpolationMode.BICUBIC),
            T.CenterCrop(224),
            T.ToTensor(),
            T.Normalize(mean=imagenet_mean, std=imagenet_std)
        ])
        
    elif model_name == "H-optimus-1":
        # H-optimus-1 (Bioptimus, 1.1B params) — custom normalization
        model = timm.create_model(
            "hf-hub:bioptimus/H-optimus-1", 
            pretrained=True, 
            init_values=1e-5, 
            dynamic_img_size=False
        )
        transform = T.Compose([
            T.Resize((224, 224)),
            T.ToTensor(),
            T.Normalize(
                mean=(0.707223, 0.578729, 0.703617), 
                std=(0.211883, 0.230117, 0.177517)
            )
        ])

    elif model_name == "GenBio-PathFM":
        # GenBio-PathFM (GenBio AI, 1.1B params, JEDI pretrained)
        # Uses HuggingFace AutoModel with custom code — NOT a timm model.
        from transformers import AutoModel
        model = AutoModel.from_pretrained(
            "genbio-ai/genbio-pathfm", trust_remote_code=True)
        transform = T.Compose([
            T.Resize((224, 224)),
            T.ToTensor(),
            T.Normalize(
                mean=(0.697, 0.575, 0.728),
                std=(0.188, 0.240, 0.187)
            )
        ])

    else:
        raise ValueError(f"Unknown model: {model_name}")
    
    model = model.to(device)
    model.eval()
    return model, transform


# ──────────────────────────────────────────────
# Main execution
# ──────────────────────────────────────────────

ALL_MODELS = ["CONCH", "CONCHv1_5", "UNI2-h", "Virchow2", "OpenMidnight", "GigaPath", "H-optimus-1", "GenBio-PathFM"]

def run_single_model(
    model_name: str,
    batch_size: int = 32,
    tiles_dir: Path = TILES_DIR,
    embeds_dir: Path = EMBEDS_DIR,
    force: bool = False,
):
    """Extract embeddings for a single model, then cleanup weights."""
    
    embeds_dir.mkdir(parents=True, exist_ok=True)
    
    print(f"\nLoading metadata...")
    df = load_tiles_and_metadata(tiles_dir)
    num_tiles = len(df)
    print(f"  Found {num_tiles} tiles across {df['class'].nunique()} classes")
    
    # Always refresh labels and metadata (tile count may have changed after QC)
    np.save(embeds_dir / "labels.npy", df["class"].values)
    df.to_csv(embeds_dir / "embedding_metadata.csv", index=False)
    print("  Saved standardized label array and metadata")

    out_file = embeds_dir / f"{model_name}_embeddings.npy"
    if out_file.exists() and not force:
        existing = np.load(out_file, mmap_mode="r")
        if len(existing) != num_tiles:
            raise ValueError(
                f"Existing embeddings for {model_name} have {len(existing)} rows, "
                f"but metadata has {num_tiles}. Re-run with --force to overwrite."
            )
        print(f"✅ Embeddings already exist for {model_name}: {out_file}")
        return
    
    # Setup device
    import torch
    device = "cpu"
    if torch.cuda.is_available(): device = "cuda"
    print(f"\nSetting up model: {model_name} on {device.upper()}")
    
    model, transform = get_model_and_transform(model_name, device)
    
    print("\nExtracting embeddings...")
    embeddings = []
    
    with torch.inference_mode():
        for i in tqdm(range(0, num_tiles, batch_size)):
            batch_df = df.iloc[i : i + batch_size]
            
            batch_tensors = []
            for path in batch_df["filepath"]:
                img = Image.open(path).convert("RGB")
                batch_tensors.append(transform(img))
            
            batch_tensor = torch.stack(batch_tensors).to(device)
            
            if model_name == "CONCH":
                emb = model.encode_image(batch_tensor, proj_contrast=False, normalize=False)
            elif model_name == "Virchow2":
                output = model(batch_tensor)
                class_token = output[:, 0]
                patch_tokens = output[:, 5:]
                emb = torch.cat([class_token, patch_tokens.mean(1)], dim=-1)
            else:
                emb = model(batch_tensor)
                if emb.ndim == 3:
                    emb = emb[:, 0, :]
                
            embeddings.append(emb.cpu().numpy())
    
    embeddings = np.concatenate(embeddings, axis=0)
    print(f"\nSuccessfully extracted shape: {embeddings.shape}")
    
    np.save(out_file, embeddings)
    print(f"Saved to: {out_file}")
    
    # Free model from memory
    del model
    import gc
    gc.collect()
    
    # Disk cleanup
    import shutil
    hf_cache = Path(os.path.expanduser("~/.cache/huggingface/hub"))
    
    model_repo_map = {
        "CONCH": "MahmoodLab/conch",
        "CONCHv1_5": "MahmoodLab/conchv1_5",
        "UNI2-h": "MahmoodLab/UNI2-h",
        "Virchow2": "paige-ai/Virchow2",
        "OpenMidnight": "SophontAI/OpenMidnight",
        "GigaPath": "prov-gigapath/prov-gigapath",
        "H-optimus-1": "bioptimus/H-optimus-1",
        "GenBio-PathFM": "genbio-ai/genbio-pathfm"
    }
    
    repo_name = model_repo_map.get(model_name)
    if repo_name:
        folder_name = "models--" + repo_name.replace("/", "--")
        cache_dir = hf_cache / folder_name
        
        if cache_dir.exists():
            print(f"\n[Disk Cleanup] Deleting model weights: {cache_dir}")
            shutil.rmtree(cache_dir, ignore_errors=True)
            print("Cleanup complete. 50GB disk limit preserved.")
        else:
            print(f"\n[Disk Cleanup] Cache directory not found: {cache_dir}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("model", choices=ALL_MODELS + ["all"],
                        help="Model name or 'all' to run every model sequentially")
    parser.add_argument("--batch-size", type=int, default=32)
    parser.add_argument("--tiles-dir", default=str(TILES_DIR),
                        help="Tile directory containing metadata.csv (default: outputs/IPF_GSE250346/training/tiles)")
    parser.add_argument("--embeds-dir", default=str(EMBEDS_DIR),
                        help="Output directory for embeddings (default: outputs/IPF_GSE250346/training/embeddings)")
    parser.add_argument("--force", action="store_true",
                        help="Overwrite existing embeddings for the selected model(s)")
    args = parser.parse_args()
    tiles_dir = resolve_project_path(args.tiles_dir)
    embeds_dir = resolve_project_path(args.embeds_dir)
    
    if HF_TOKEN:
        login(token=HF_TOKEN)
    else:
        print("WARNING: HF_TOKEN not set. Models may fail to load if not fully cached locally.")
    
    if args.model == "all":
        print("=" * 60)
        print("SEQUENTIAL EXTRACTION: ALL 8 MODELS")
        print("=" * 60)
        print(f"Tiles dir:  {tiles_dir}")
        print(f"Embeds dir: {embeds_dir}")
        
        for i, model_name in enumerate(ALL_MODELS, 1):
            print(f"\n{'#' * 60}")
            print(f"# [{i}/{len(ALL_MODELS)}] {model_name}")
            print(f"{'#' * 60}")
            
            try:
                run_single_model(
                    model_name,
                    batch_size=args.batch_size,
                    tiles_dir=tiles_dir,
                    embeds_dir=embeds_dir,
                    force=args.force,
                )
            except Exception as e:
                print(f"\n❌ ERROR on {model_name}: {e}")
                print("Continuing to next model...\n")
                continue
        
        print(f"\n{'=' * 60}")
        print("ALL MODELS COMPLETE")
        print(f"{'=' * 60}")
        
        # Summary
        for m in ALL_MODELS:
            f = embeds_dir / f"{m}_embeddings.npy"
            status = "✅" if f.exists() else "❌"
            print(f"  {status} {m}")
    else:
        print(f"Tiles dir:  {tiles_dir}")
        print(f"Embeds dir: {embeds_dir}")
        run_single_model(
            args.model,
            batch_size=args.batch_size,
            tiles_dir=tiles_dir,
            embeds_dir=embeds_dir,
            force=args.force,
        )


if __name__ == "__main__":
    main()
