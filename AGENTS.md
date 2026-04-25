# AI Agent Instructions for LungMAP Metaplasia

Welcome. You are operating inside the LungMAP Metaplasia spatial pathology codebase. Follow these directives strictly to protect data integrity, execution determinism, and modular file systems when completing tasks.

## 1. Project Architecture & Output Modularity (CRITICAL)
This project enforces a strict, dataset-aware modular output structure to prevent directory collisions between pediatric/neonatal BPD TMA cohorts and adult IPF datasets.
- **NEVER** write or save pipeline artifacts (extracted PNG tiles, model `.npy` predictions, heatmap images, or embedding metadata) flatly to the repository root directory (e.g., do not resurrect legacy structures like `tiles_clean/`, `embeddings_20x_raw/`, or `figures_fullslide/`).
- **ALWAYS** scope generated workflow assets to the `outputs/` hierarchy, explicitly branching by dataset and phase: 
  - *Example (IPF Training):* `outputs/IPF_GSE250346/training/tiles/`
  - *Example (IPF Inference):* `outputs/IPF_GSE250346/full_tissue_inference/predictions/`
  - *Example (BPD TMAs):* `outputs/BPD_GSE297945/whole_tma_inference/figures/`
- Inference and Tiling scripts in `src/` leverage `argparse` defaults natively bound to these structured `outputs/...` pathways. Rely on these sensible defaults without manually injecting hardcoded paths unless specifically modifying test workflows.

## 2. Remote / GPU Execution Environments
- Heavy operations involving the 8 foundation embedding models (e.g., GenBio-PathFM, H-optimus-1, CONCH) should run on a GPU-backed environment, either locally or through the Colab/remote integrations in `notebooks/*.ipynb` and `src/remote_embedding_client.py`. Do not accidentally launch long embedding jobs on local CPU.
- Notebook paths and string matching logic should mirror the local `outputs/...` architecture. When changing paths in local scripts, update the matching notebook cells and README/docs examples in the same change.

## 3. Data Safety & Memory Footprints
- **Do NOT track or commit Whole Slide Images:** Never force commit multi-gigabyte binaries such as `.svs`, `.ndpi`, or registered H&E `.tif` files into git. Ensure `.gitignore` policies are rigorously upheld before staging data directories.
- Avoid adding new code that reads complete gigapixel tissue files directly into RAM. Prefer `tifffile`, memory-maps (`mmap`), and chunked coordinate generators such as the `RegisteredHE` abstraction in `src/preprocessing/tile_extraction.py`. If you touch an existing full-page reader, either keep its scope bounded or refactor it to chunked access.

## 4. Coding Conventions & Syntax
- Standardize your modifications using modern Python 3.10+ typing hints (using syntax like `-> list[dict]`, `str | Path`, rather than `from typing import Union`).
- When adding or modifying visualization scripts, set `matplotlib.use("Agg")` before importing `matplotlib.pyplot` unless the script is explicitly interactive.
- Do not perform mass renaming of core pipeline python scripts. Many internal `.md` execution plans and Jupyter notebooks tightly link to these specific script names.

## 5. Metadata Path Rebasing
- `metadata.csv` artifacts often drift when synchronized between cloud compute and local clusters. Do not trust stored absolute filepaths without checking/rebasing them. If parsing or repairing localizations for `metadata.csv` files, reuse or mirror the `classifier_training.localize_filepaths()` strategy, which resolves both legacy cloud markers and current modular `outputs/...` paths.
