# LungMAP Metaplasia

> [!NOTE]
> 🤖 **Developing with AI Assistants?** Please review our [AGENTS.md](AGENTS.md) directive file for strict constraints on directory modularity, code syntax conventions, and compute environments before modifying the codebase.

Tile-level classification of IPF histology patterns (fibrotic remodeling, airway
epithelial remodeling, preserved alveoli, normal airway) from expert-annotated
H&E whole-slide images, with downstream spatial validation against Xenium
transcriptomics.

**Cohort:** GSE250346 · 45 annotated sample folders / 35 biological subjects ·
712 pathologist polygons across 25 tissue types → consolidated to 4 supervised
classes. Current coordinate-correct run: 42 usable folders / 32 subjects, 177
tile-yielding polygons.

**Input:** per-sample registered H&E TIFFs (one per donor, aligned to the
pathologist GeoJSON pixel frame). 42/45 donors have a published registered
TIFF on GEO; the remaining 3 TMA5 donors are flagged in
`src/preprocessing/sample_gsm_map.py`.

**Foundation models (frozen):** CONCH, CONCHv1.5, UNI2-h, Virchow2,
OpenMidnight, Prov-GigaPath, H-optimus-1, GenBio-PathFM — all trained at
0.5 µm/px (20×).

---

## Pipeline

Source of truth: [`docs/7_Final_Execution_Plan.md`](docs/7_Final_Execution_Plan.md).

```
Step 0  src/preprocessing/download_registered_he.py  → per-sample TIFFs
Step 1  src/preprocessing/tile_extraction.py         → 448×448 tiles @ 0.5 µm/px
Step 2  src/embed_extraction.py                      → 8× FM embeddings
Step 3  src/classifier_training.py                   → subject-held-out probes
Step 4  evaluation                                  → benchmark + OOF predictions
Step 5  spatial validation vs Xenium (to be written)
```

Run the preprocessing end-to-end:

```bash
python src/preprocessing/run_all.py --cohort all
```

Step 2 (embedding extraction) has both a local CLI and a Colab GPU notebook:

- **Local:** `python src/embed_extraction.py all --tiles-dir outputs/IPF_GSE250346/training/tiles --embeds-dir outputs/IPF_GSE250346/training/embeddings`
- **Colab (GPU):** [`notebooks/embed_extraction_colab.ipynb`](notebooks/embed_extraction_colab.ipynb) — mounts Drive, copies `outputs/IPF_GSE250346/training/tiles/` to local SSD, reads `HF_TOKEN` from Colab secrets, runs all 8 foundation models, writes `*_embeddings.npy` + `labels.npy` + `embedding_metadata.csv` back to Drive.

Step 3 (subject-held-out classifier benchmark) uses existing embeddings:

```bash
python src/classifier_training.py \
  --embeds-dir outputs/IPF_GSE250346/training/embeddings \
  --results-dir outputs/IPF_GSE250346/training/results_cv \
  --level both
```

---

## Repo layout

```
docs/                   project plan, dataset docs, progress reports
src/preprocessing/      Step 0 (download) + Step 1 (tiling) + QA overlays
src/embed_extraction.py Step 2 (foundation model embeddings)
src/classifier_training.py Step 3 (classifier head training)
data/GSE250346/         annotations (GeoJSONs) + download manifest
  └─ registered_tifs/   target dir for Step 0 (gitignored, ~30–60 GB when populated)
```

---

## Data not in this repo

The following are **not** committed (too large, or derivable):

| Artifact | Size | How to get it |
|---|---|---|
| `cells_partitioned_by_annotation.csv` | 134 MB | GEO GSE250346 supplementary |
| `IPFTMA[1-5].svs.tiff` | ~3–6 GB each | GEO GSE250346 supplementary |
| Per-sample `*_registered_HE.tif` | ~500 MB × 42 | `python src/preprocessing/download_registered_he.py` |
| Xenium spatial data (IPF/BPD) | — | cluster / GEO |
| Tiles, embeddings, classifier checkpoints | — | regenerate via `src/` scripts |

Tiered molecular-validation downloads are handled by:

```bash
# First-pass IPF validation for the 30 high-confidence novel AER tiles.
python src/download_xenium_validation_data.py --tier ipf-pilot

# Representative IPF add-on covering all 4 classes and all 10 source labels.
python src/download_xenium_validation_data.py --tier ipf-representative

# Full IPF four-class validation assets for all 42 tiled samples.
python src/download_xenium_validation_data.py --tier ipf-full

# BPD processed RDS + lasso files; excludes transcript/slide/RAW tars.
python src/download_xenium_validation_data.py --tier bpd

# BPD per-PDL sample transcript CSVs for gene-level validation.
python src/download_xenium_validation_data.py --tier bpd-samples

# Optional full slide-level Xenium Explorer outputs for BPD registration work.
python src/download_xenium_validation_data.py --tier bpd-slides

# Optional raw BPD archive only if per-sample raw transcripts are needed.
python src/download_xenium_validation_data.py --tier bpd-raw

# Resolve URLs and sizes without downloading.
python src/download_xenium_validation_data.py --tier ipf-full --tier bpd --dry-run
```

Downloaded molecular assets are written under `data/GSE250346/molecular_validation/`
or `data/GSE297945/molecular_validation/` and are gitignored.

---

## Status

Current local run (April 25, 2026):

- 42/45 registered H&E TIFFs are local; `TILD028LA`, `TILD167LA`, and `VUHD049` are unavailable on GEO.
- `outputs/IPF_GSE250346/training/tiles/metadata.csv` contains 2,534 QC-passed tiles from 177 in-class polygons.
- All eight embedding matrices exist in `outputs/IPF_GSE250346/training/embeddings/`.
- Subject-held-out benchmark results are in `outputs/IPF_GSE250346/training/results_cv/`; best polygon-level model is `H-optimus-1` with balanced accuracy `0.8799 ± 0.0487` and airway-remodeling F1 `0.7167 ± 0.1701`.
- Focused IPF Xenium pilot assets are staged locally under
  `data/GSE250346/molecular_validation/`: the six transcript CSVs covering the
  30 high-confidence novel AER tiles, the corrected Seurat RDS, and HE
  annotations.
- The representative IPF raw-transcript add-on is staged locally under
  `data/GSE250346/molecular_validation/transcripts/`: six additional transcript
  CSVs covering all 4 collapsed classes and all 10 source pathologist labels
  without downloading all 42 IPF samples.
- BPD molecular-validation assets are staged locally under
  `data/GSE297945/molecular_validation/`: processed RDS, lasso archive, and all
  34 per-PDL sample transcript CSVs. The optional BPD full-slide Xenium Explorer
  tarballs and `GSE297945_RAW.tar` remain deferred.
- The remaining large optional molecular download is `--tier ipf-full` if full
  IPF transcript-overlay validation is needed for all 42 tiled samples, not
  just the pilot plus representative samples.
