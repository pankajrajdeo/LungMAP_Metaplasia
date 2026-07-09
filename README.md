# LungMAP Metaplasia

Code for tile-level computational pathology analysis of LungMAP spatial lung
datasets. The project trains and evaluates morphology classifiers on registered
H&E images, then connects predicted histology regions back to Xenium spatial
transcriptomics for molecular validation.

The repository is intentionally code/docs only. Raw whole-slide images,
registered H&E TIFFs, Xenium transcript tables, RDS files, tiles, embeddings,
model checkpoints, predictions, and generated figures are not tracked in Git.

## Project Scope

The current workflow focuses on two public LungMAP-related cohorts:

| Cohort | Dataset | Role |
|---|---|---|
| Adult IPF | `GSE250346` | Primary supervised training and IPF molecular validation |
| Pediatric BPD | `GSE297945` | Cross-disease deployment and BPD molecular validation |

For the IPF cohort, expert-drawn H&E annotation polygons are consolidated into
four supervised classes:

- `normal_airway`
- `preserved_alveoli`
- `fibrotic_remodeling`
- `airway_epithelial_remodeling`

Foundation-model embeddings are extracted from H&E tiles and used to train
lightweight classifier heads. Downstream validation maps tile predictions into
the Xenium coordinate frame to quantify marker enrichment.

## Repository Layout

```text
src/
  preprocessing/
    download_registered_he.py     # download published registered H&E TIFFs
    tile_extraction.py            # extract supervised IPF tiles from polygons
    tile_qc.py                    # artifact and tissue-fraction QC
    tissue_mask_qc.py             # geometric edge-risk annotation
    sample_gsm_map.py             # sample/GSM/registered-H&E mapping
  embed_extraction.py             # frozen foundation-model embeddings
  classifier_training.py          # subject-held-out classifier benchmark
  final_model_training.py         # final calibrated model training
  full_tissue_tiling.py           # full registered-H&E tiling
  full_tissue_inference.py        # full-tissue inference
  prediction_overlay.py           # IPF prediction overlays
  validate_xenium_signatures.py   # IPF Xenium transcript validation
  bpd_tile_registration.py        # BPD lasso/Xenium-to-SVS registration
  bpd_molecular_validation.py     # BPD marker enrichment validation
notebooks/
  embed_extraction_colab.ipynb    # GPU embedding extraction
  remote_embedding_api_colab.ipynb
docs/
  project notes, execution plans, and biological interpretation
AGENTS.md                        # agent/development constraints
```

Generated assets should be written under the dataset-scoped `outputs/`
hierarchy used by the scripts, for example:

```text
outputs/IPF_GSE250346/training/tiles/
outputs/IPF_GSE250346/training/embeddings/
outputs/IPF_GSE250346/full_tissue_inference/
outputs/BPD_GSE297945/whole_tma_inference/
outputs/BPD_GSE297945/molecular_validation/
```

## Data Policy

Do not commit data or generated analysis artifacts. The `.gitignore` excludes:

- `data/`
- `outputs/`
- `misc/`
- raw slides: `.svs`, `.ndpi`, `.tif`, `.tiff`, OME-TIFF
- Xenium/molecular assets: `.rds`, `.h5`, `.h5ad`, compressed archives
- generated tiles, embeddings, predictions, figures, logs, and model weights

Expected local data locations:

```text
data/GSE250346/
  GSE250346_HE_annotations/
  registered_tifs/
  molecular_validation/

data/GSE297945/
  lasso_files/
  molecular_validation/
```

The scripts create missing output directories as needed. Keep the folder layout
consistent because coordinate-frame assumptions are dataset-specific.

## Environment

Python 3.10+ is recommended.

Core dependencies used across the pipeline:

```bash
pip install numpy pandas pillow tifffile shapely scikit-learn scipy matplotlib seaborn tqdm joblib requests
```

Embedding extraction also requires PyTorch and model-specific packages:

```bash
pip install torch torchvision timm transformers huggingface_hub
```

Some foundation models are gated or require Hugging Face authentication. Set
`HF_TOKEN` in your shell or notebook environment when running embedding jobs.
Heavy embedding jobs should run on a GPU-backed machine or Colab, not local CPU.

## Workflow

### 1. Download Registered IPF H&E

The IPF pathologist polygons are in the per-sample registered-H&E coordinate
frame, not the multi-sample TMA slide frame. Start from the registered H&E TIFFs:

```bash
python src/preprocessing/download_registered_he.py --cohort all
```

This writes TIFFs under `data/GSE250346/registered_tifs/`, which is ignored by
Git.

### 2. Extract Supervised Tiles

```bash
python src/preprocessing/tile_extraction.py
python src/preprocessing/tile_qc.py
```

Default outputs are under:

```text
outputs/IPF_GSE250346/training/tiles_raw/
outputs/IPF_GSE250346/training/tiles/
```

### 3. Extract Foundation-Model Embeddings

GPU execution is strongly preferred:

```bash
python src/embed_extraction.py all \
  --tiles-dir outputs/IPF_GSE250346/training/tiles \
  --embeds-dir outputs/IPF_GSE250346/training/embeddings
```

For Colab, use `notebooks/embed_extraction_colab.ipynb`.

### 4. Train and Evaluate Classifiers

```bash
python src/classifier_training.py \
  --embeds-dir outputs/IPF_GSE250346/training/embeddings \
  --results-dir outputs/IPF_GSE250346/training/results_cv \
  --level both
```

### 5. Run Full-Tissue Inference

```bash
python src/full_tissue_tiling.py
python src/final_model_training.py
python src/full_tissue_inference.py
python src/prediction_overlay.py
```

### 6. Validate Against Xenium

Download only the molecular-validation tier you need:

```bash
python src/download_xenium_validation_data.py --tier ipf-pilot
python src/download_xenium_validation_data.py --tier ipf-representative
python src/download_xenium_validation_data.py --tier bpd
python src/download_xenium_validation_data.py --tier bpd-samples
```

Then run the validation scripts:

```bash
python src/validate_xenium_signatures.py
python src/bpd_tile_registration.py
python src/bpd_molecular_validation.py
```

## Coordinate-Frame Notes

For IPF, supervised tiling must use per-sample registered H&E TIFFs. The
multi-sample TMA `.svs.tiff` files are not compatible with the GeoJSON polygon
coordinates.

For BPD, the lasso files and transcript coordinates are mapped onto whole-TMA
SVS pixel space using the transform logic in `src/bpd_tile_registration.py`.

When moving metadata between machines, do not trust absolute file paths. Rebase
tile paths using the local output root before running embedding or inference
steps.

## Development Notes

- Use `matplotlib.use("Agg")` in non-interactive visualization scripts.
- Keep generated artifacts under `outputs/<dataset>/<phase>/`.
- Do not read entire gigapixel slides into RAM unless the file is explicitly
  small enough; prefer chunked reads, `tifffile`, and memory maps.
- Keep notebooks aligned with script path defaults when changing output layout.
- Review `AGENTS.md` before making pipeline-level changes.
