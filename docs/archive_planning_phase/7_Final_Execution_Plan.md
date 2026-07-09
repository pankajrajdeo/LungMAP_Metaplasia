# LungMAP Metaplasia — Final Execution Plan

> **Date:** April 14, 2026 · **Last updated:** April 22, 2026 (subject-held-out benchmark)
> **Author:** Pankaj Rajdeo (CCHMC, Salomonis Lab)
> **PI:** Nathan Salomonis
> **Next milestone:** April 26, 2026 (LungMAP Group 1 meeting)
> **Status:** PHASES 0-4 COMPLETE LOCALLY; XENIUM VALIDATION DEFERRED

This document consolidates all prior planning (docs 1–6) into a single, actionable execution plan. No more planning. Build.

---

## ⚠️ Coordinate-frame correction (Apr 21, 2026)

An earlier version of this plan ran tile extraction directly on the multi-sample TMA slides (`IPFTMA{n}.svs.tiff`). The pathologist GeoJSON polygons are in the **per-sample registered H&E pixel frame** (one image per donor), not the TMA frame, so every tile cropped under that approach was silently misaligned.

**Fix (now baked into the pipeline):**

1. A new **Step 0** downloads each donor's `GSM{#}_{sample}_registered_HE.tif(f)` from GEO into `data/GSE250346/registered_tifs/`.
2. `src/preprocessing/tile_extraction.py` reads those per-sample TIFFs (via `tifffile`, supports both pyramidal and non-pyramidal files) instead of the TMA SVS.
3. `src/overlay_annotations.py` draws polygons on the per-sample TIFFs.
4. **3 TMA5 donors** (`TILD028LA`, `TILD167LA`, `VUHD049`) have no registered TIFF published on GEO and are skipped by the downloader; if we need them later, crop from the TMA is still an option but requires manual registration.

The 5 `IPFTMA{n}.svs.tiff` files are kept for TMA-level visualization only — they are **not inputs to training** anymore.

---

## One-Sentence Summary

Train tile/polygon classifiers on a consolidated subset of expert-annotated IPF polygons (42 usable sample folders · 32 biological subjects · 177 tile-yielding polygons in 4 supervised classes) using per-sample registered H&E TIFFs and **8** frozen pathology foundation models, then validate detections against Xenium spatial transcriptomics from the same pixel frame once those files are staged.

---

## What You Have Right Now

| Asset | Location | Status |
|---|---|---|
| 5 IPF TMA H&E images (visualization only) | `data/GSE250346/IPFTMA[1-5].svs.tiff` | ✅ Downloaded |
| **Per-sample registered H&E TIFFs** (primary input) | `data/GSE250346/registered_tifs/GSM*_*_registered_HE.tif[f]` | ✅ 42/45 downloaded; 3 unavailable on GEO |
| 712 pathologist polygons (25 tissue types) across 45 donor folders | `data/GSE250346/GSE250346_HE_annotations/` | ✅ Downloaded |
| Sample ↔ GSM ↔ registered-HE filename map | `src/preprocessing/sample_gsm_map.py` | ✅ Includes `subject_id` grouping for leakage-safe CV |
| 2,534 QC-passed 20× tiles | `outputs/IPF_GSE250346/training/tiles/metadata.csv` | ✅ Generated from 177 in-class polygons |
| 8 foundation-model embedding matrices | `outputs/IPF_GSE250346/training/embeddings/` | ✅ Generated |
| Subject-held-out classifier benchmark | `outputs/IPF_GSE250346/training/results_cv/` | ✅ Generated with OOF predictions |
| 790,935-row cell-to-annotation mapping | `cells_partitioned_by_annotation.csv` | ⬜ Not staged locally in this workspace |
| 2 BPD TMA H&E images | `data/GSE297945/PedTMA1_[A1,B1].svs` | ✅ Downloaded |
| BPD lasso files (core boundaries, NOT annotations) | `data/GSE297945/lasso_files/` | ✅ Downloaded |
| Xenium spatial data (IPF) | On cluster or GEO | ⬜ Need to locate |
| Xenium spatial data (BPD) | `/data/salomonis2/.../GSE297945_BPD_Xenium` | ✅ On cluster |
| Path2Mech prototype | `Path2Mech/` | ✅ Built (needs real data) |

### The annotations in detail

Your training signal comes from the IPF pathologist polygons. The current consolidation (see `docs/IPF_Dataset_Available_Assets_and_Label_Consolidation.md` for the full table):

| Consolidated class | Original labels merged | Cells in annotated regions |
|---|---|---|
| `normal_airway` | small_airway + large_airway | 53,489 |
| `preserved_alveoli` | normal_alveoli + minimally_remodeled_alveoli | 211,590 |
| `fibrotic_remodeling` | fibrosis + severe_fibrosis + fibroblastic_focus | 213,809 |
| `airway_epithelial_remodeling` | remodeled_epithelium + goblet_cell_metaplasia + microscopic_honeycombing | 98,786 |
| *(17 other labels)* | artery, venule, emphysema, mixed_inflammation, TLS, granuloma, advanced_remodeling, hyperplastic_aec, … | excluded from supervised v1 |

> [!WARNING]
> **Effective sample size ≠ cell count.** `remodeled_epithelium` contributes 51,957 cells but only ~9 independent polygons from a limited number of donors. Statistical power is driven by polygon/donor count, not cell count. Report metrics with donor-level uncertainty.

> **No `squamous_metaplasia` label exists.** `goblet_cell_metaplasia` (2 polygons) + `remodeled_epithelium` (9 polygons) + `microscopic_honeycombing` (bronchiolar-lined honeycomb cysts) are merged into a single **`airway_epithelial_remodeling`** class. Squamous sub-classification remains a pathologist review question (doc 5).

### Realistic first classifier target

**4 classes** — what the annotations actually support:

| Class | Source labels | Expected tile yield |
|---|---|---|
| `normal_airway` | small_airway + large_airway | High |
| `preserved_alveoli` | normal_alveoli + minimally_remodeled_alveoli | Very high |
| `fibrotic_remodeling` | fibrosis + severe_fibrosis + fibroblastic_focus | Very high |
| `airway_epithelial_remodeling` | remodeled_epithelium + goblet_cell_metaplasia + microscopic_honeycombing | Medium (⚠️ few polygons) |

This is NOT "metaplasia detection" yet. It is **remodeling-state classification**. Squamous metaplasia detection requires the pathologist to sub-label the `airway_epithelial_remodeling` regions first.

---

## Foundation Models (4 core + 4 extended)

8 models in total: 4 core (CONCH, UNI2-h, Virchow2, OpenMidnight) + 4 extended (CONCHv1.5, Prov-GigaPath, H-optimus-1, GenBio-PathFM). All eight were trained at **0.5 µm/px (20× equivalent)** with 224–256 px tiles — see the per-model table.

| Model | Role | Params | Embed dim | Access |
|---|---|---|---|---|
| **CONCH** | Zero-shot baseline + supervised | 86M | 512 | Gated |
| **CONCHv1.5** | Updated VLM encoder (ViT-L) | ~307M | 1024 | Gated |
| **UNI2-h** | Lead supervised encoder | 681M | 1536 | Gated |
| **Virchow2** | Independent comparison | 632M | 2560 | Gated |
| **OpenMidnight** | Open reproducibility baseline | 1.1B | 1536 | Open |
| **Prov-GigaPath** | Community hospital data (Nature 2024) | 1.1B | 1536 | Gated |
| **H-optimus-1** | Third independent lab (Bioptimus) | 1.1B | 1536 | Gated |
| **GenBio-PathFM** | GenBio AI pathology FM | ~1.1B | HF model card | Gated |

Full justification: [6_Foundation_Model_Comparison.md](./6_Foundation_Model_Comparison.md)

---

## The Pipeline — 6 Steps

```
  ┌──────────────────────────────────────────────────────────────────────────┐
  │                            THE PIPELINE                                  │
  │                                                                          │
  │  STEP 0: DOWNLOAD ─→ STEP 1: TILE ─→ STEP 2: EMBED ─→ STEP 3: TRAIN ─→ │
  │                                                                          │
  │  ─→ STEP 4: EVALUATE ─→ STEP 5: VALIDATE (Xenium)                       │
  └──────────────────────────────────────────────────────────────────────────┘
```

### Step 0: Download Per-Sample Registered H&E TIFFs

**Input:** `src/preprocessing/sample_gsm_map.py` (45 donor folders ↔ GSM IDs)
**Output:** `data/GSE250346/registered_tifs/GSM{#}_{sample}_registered_HE.tif[f]` (+ `download_manifest.json`)

```
  python src/preprocessing/download_registered_he.py [--cohort all|supervised]
                                                     [--samples VUILD96MA,...]
                                                     [--dry-run] [--remove-gz]
```

**What it does:**
- For every donor in the chosen cohort, resolve the GEO FTP supplementary URL (falling back from explicit filename candidates to a regex-listed directory scrape, since TMA4 folders use `MF/LF` while GEO filenames use `MA/LA`, and some files use `.tiff.gz` instead of `.tif.gz`).
- Stream-download with a progress bar, then `gzip`-decompress into place.
- Emit `download_manifest.json` recording the exact URL, local path, and outcome per sample.

**Cohort flag:**
- `all` (default): every annotation folder (45 donors). The 3 TMA5 donors whose registered H&E is not published on GEO (`TILD028LA`, `TILD167LA`, `VUHD049`) are recorded as `action: "unavailable"` in the manifest rather than logged as a failure, and are transparently skipped by Step 1.
- `supervised`: donors whose polygons contain ≥1 label in `LABEL_MAP`. On this cohort this is also 45 — every donor has at least one supervised polygon — so the two modes produce identical download lists today. `supervised` only differs if future label changes drop donors.

**Disk budget:** 42 donors × ~300 MB–1.5 GB (gzip) → ~30–60 GB on disk. Use `--remove-gz` after decompression if tight.

### Step 1: Tile Extraction (per-sample, coordinate-frame-correct)

**Input:** `data/GSE250346/registered_tifs/*.tif[f]` + GeoJSON polygons
**Output:** Labeled tile dataset under `tiles/`

```
  python src/preprocessing/tile_extraction.py [--samples VUILD96MA,...]
                                              [--out-dir tiles]
```

**What it does — for each donor:**
1. Locate `GSM{#}_{sample_alias}_registered_HE.tif[f]` (handles both `.tif`/`.tiff`).
2. Open with `tifffile` (memmap when uncompressed, full-load otherwise) — single code path for both pyramidal and non-pyramidal TIFFs.
3. Read `microns-per-pixel` from the TIFF tags when available (defaults to 0.2125 µm/px, the Xenium-registered resolution).
4. Compute the native tile side = `TILE_SIZE × TARGET_MPP / native_mpp` (at defaults: `448 × 0.5 / 0.2125 ≈ 1054` native px → LANCZOS-resized to 448×448 output). Iterate a non-overlapping grid over the polygon's bounding box; keep tiles with ≥50% polygon overlap and ≥10% tissue fraction (see *Quality gates* below for why the tissue gate is 0.10 and not 0.50).
5. Write `tiles/<class>/TMA{n}_<donor>_<label>_<geojson-stem>_tile_<i>.png` + a unified `tiles/metadata.csv` (tile_id, class, donor, gsm, tma, annotation_file, x, y, native_mpp, polygon_overlap, filepath).

```
  tiles/
  ├── airway_epithelial_remodeling/
  │   ├── TMA1_VUILD96MA_remodeled_epithelium_remodeled_epithelium_1_tile_0.png
  │   └── ...
  ├── fibrotic_remodeling/
  ├── normal_airway/
  └── preserved_alveoli/
```

**Key decisions (evidence-based against the 8 benchmark FMs' primary sources):**

- **Magnification — `TARGET_MPP = 0.5 µm/px` (~20×).** Unanimous across CONCH / CONCHv1.5 / UNI2-h / Virchow2 / Prov-GigaPath / H-optimus-1 / OpenMidnight / GenBio-PathFM per their HF cards and papers. The Xenium-registered H&E is at 0.2125 µm/px, so Step 1 downsamples ×2.35 before writing.
- **Tile size — `TILE_SIZE = 448` px.** This is CONCH's native input and the **largest** native input across the 8 models. Each model downsamples from 448 to its native size at embed time via LANCZOS — we never upsample, so no information is fabricated. Extracting at 256 and upscaling to 448 for CONCH would destroy the VLM zero-shot alignment the paper story depends on.
  - CONCH / CONCHv1.5: 448 → 448 (identity)
  - UNI2-h: 448 → 224 (LANCZOS 2.0×)
  - Prov-GigaPath: 448 → 256 (LANCZOS + center crop to 224)
  - Virchow2 / H-optimus-1 / OpenMidnight / GenBio-PathFM: 448 → 224 (LANCZOS 2.0×, clean)
- **FOV per tile — 448 × 0.5 = 224 µm.** Fits whole airway cross-sections and honeycomb cysts (200–500 µm) without cropping them; still fine enough that CONCH can resolve goblet/squamous cell morphology for zero-shot text queries.
- **Sampling:** Non-overlapping grid (no tile double-counting).
- **Quality gates:** ≥10% tissue fraction *and* ≥50% polygon overlap.
  - *Polygon-overlap gate* was **relaxed from 0.6 to 0.5** because 448-tiles span 224 µm while the smallest metaplasia polygons (`goblet_cell_metaplasia`, 2 polygons) are only ~290 µm across — a 60% gate rejects every tile in them. 50% still guarantees the majority of tile content is the labeled class. `--min-overlap` is CLI-configurable; drop to ~0.3 only if even the relaxed default yields <30 tiles/donor for the rare class.
  - *Tissue-fraction gate* was **relaxed from 0.50 to 0.10** after a diagnostic run showed that the two preserved-alveoli-only donors `VUHD038` and `VUHD113` produced **zero** tiles — every candidate tile had a measured tissue fraction of 0.06–0.39, never above 0.40. This is expected biology: healthy alveolar parenchyma at 0.5 µm/px is 60–80% airspace, so even morphologically perfect `normal_alveoli` / `microscopic_honeycombing` tiles sit at ~15–25% solid-tissue pixels. A 0.50 cutoff silently biases the cohort against the entire `preserved_alveoli` class and drops 2/42 donors. The 0.10 cutoff still rejects near-pure-glass / TIFF-edge tiles (which is what the gate is actually for, since the pathologist polygon is the real tissue mask) and aligns with non-neoplastic H&E preprocessing conventions in **CLAM** (Lu et al., *Nat. Biomed. Eng.* 2021), **HistoQC** (Janowczyk et al., *JCO CCI* 2019), and **HEST-1k** (Jaume et al., 2024), which all use adaptive (Otsu-in-HSV) tissue detection rather than a fixed 50% solid-tissue rule. The black-tile (`<20` mean RGB), near-pure-white (`>230` mean RGB), and blur (`laplacian var <10`) artifact filters in `tile_qc.py` are unchanged.
- **No unannotated-tissue class.** Unlabelled regions would be a noisy garbage bucket.
- **Label consolidation** — see table above.

### Step 2: Embedding Extraction

**Input:** All labeled tiles from Step 1
**Output:** 4 embedding matrices (one per model)

```python
# Pseudocode — same for all 4 models
for model in [CONCH, UNI2h, Virchow2, OpenMidnight]:
    embeddings = []
    for tile in all_tiles:
        img = preprocess(tile, model.input_size)  # resize/normalize
        emb = model.encode(img)                    # frozen forward pass
        embeddings.append(emb)
    save(f"embeddings_{model.name}.npy", embeddings)
    save(f"labels.npy", all_labels)
```

**Per-model specifics (all trained at 0.5 µm/px — same as our tiles; resize from the stored 448×448):**

| Model | Native input | Resize factor from 448 | Preprocessing | Output dim | Notes |
|---|---|---|---|---|---|
| CONCH | 448×448 | 1.00× (identity) | CONCH transforms | 512 | Also extract text embeddings for zero-shot — keep at native 448 |
| CONCHv1.5 | 448×448 | 1.00× (identity) | CONCH transforms | 1024 | Updated VLM encoder |
| UNI2-h | 224×224 | 2.00× LANCZOS | timm resolve_data_config | 1536 | Use [CLS] token |
| Prov-GigaPath | 256×256 | 1.75× LANCZOS | GigaPath transforms | 1536 | Native 256 input |
| Virchow2 | 224×224 | 2.00× LANCZOS | DINOv2 transforms | 2560 (CLS+mean concat) | Multi-magnification trained |
| H-optimus-1 | 224×224 | 2.00× LANCZOS | DINOv2 transforms | 1536 | Bioptimus |
| OpenMidnight | 224×224 | 2.00× LANCZOS | DINOv2 transforms | 1536 | [CLS] token; open access |

**GPU requirements:** Single A100 (40GB). Batch inference, ~5-10 min per model for a few thousand tiles. No training of the foundation model itself.

### Step 3: Classifier Training

**Input:** Embedding matrices + labels
**Output:** Trained classifiers (one per model)

```
  For each model's embeddings:
    1. Split by SUBJECT (not by tile or sample folder) — prevents leakage
       between multiple cores from the same biological donor
       
    2. Train classifier on frozen embeddings:
       - Primary: Logistic Regression (sklearn)
       - Secondary: Small MLP (2-layer, 256 hidden units)
       
    3. Class imbalance handling:
       - Use class weights inversely proportional to frequency
       - OR oversample minority classes (goblet_cell_metaplasia has only 1,650 cells)
```

**Critical rule:** SUBJECT-held-out splits. Tiles from the same biological subject must all be in the same split, including paired `MA/LA/MF/LF` cores and replicate suffixes (`VUILD102LA`/`VUILD102MA`, `TILD117MF`/`TILD117LF`/`TILD117MA2`, `VUHD116A`/`VUHD116B`). No tile-level random splitting.

Current command:

```bash
python src/classifier_training.py \
  --embeds-dir outputs/IPF_GSE250346/training/embeddings \
  --results-dir outputs/IPF_GSE250346/training/results_cv \
  --level both
```

### Step 4: Evaluation

**Input:** Test-set predictions
**Output:** Per-class metrics, comparison table

```
  For each model:
    - Balanced accuracy
    - Per-class F1 score
    - Per-class AUROC
    - Confusion matrix
    
  CONCH bonus:
    - Zero-shot accuracy (text queries, no training)
    - Compare zero-shot vs. linear probe
```

**Zero-shot text queries for CONCH:**

| Query text | Expected match |
|---|---|
| "squamous metaplasia" | remodeled_epithelium, goblet_cell_metaplasia tiles |
| "goblet cell metaplasia" | goblet_cell_metaplasia tiles |
| "remodeled epithelium" | remodeled_epithelium tiles |
| "fibrotic tissue" | fibrosis tiles |
| "normal alveolar tissue" | normal_alveoli tiles |
| "normal airway epithelium" | normal_airway tiles |

**Current subject-held-out polygon-level results** (`outputs/IPF_GSE250346/training/results_cv/classifier_benchmark_results.csv`):

| Model | Mode | Balanced Acc | F1 (airway remodeling) | F1 (fibrosis) | F1 (normal airway) | Macro AUROC |
|---|---|---|---|---|---|---|
| H-optimus-1 | Linear probe | 0.8799 ± 0.0487 | 0.7167 ± 0.1701 | 0.9296 ± 0.0885 | 0.8993 ± 0.0989 | 0.9796 ± 0.0121 |
| Virchow2 | Linear probe | 0.8668 ± 0.0694 | 0.6888 ± 0.1972 | 0.9624 ± 0.0473 | 0.8068 ± 0.1712 | 0.9690 ± 0.0196 |
| UNI2-h | Linear probe | 0.8550 ± 0.0771 | 0.6554 ± 0.2213 | 0.9097 ± 0.1251 | 0.8454 ± 0.1480 | 0.9710 ± 0.0178 |
| OpenMidnight | Linear probe | 0.8539 ± 0.0420 | 0.6602 ± 0.1167 | 0.9436 ± 0.0581 | 0.8190 ± 0.1307 | 0.9658 ± 0.0176 |
| CONCH | Linear probe | 0.8364 ± 0.0418 | 0.6356 ± 0.1254 | 0.9319 ± 0.0420 | 0.7885 ± 0.1596 | 0.9569 ± 0.0190 |
| GigaPath | Linear probe | 0.8271 ± 0.0347 | 0.5838 ± 0.1007 | 0.9272 ± 0.0678 | 0.8402 ± 0.1885 | 0.9711 ± 0.0175 |
| CONCHv1.5 | Linear probe | 0.6278 ± 0.0749 | 0.3628 ± 0.2086 | 0.6552 ± 0.1032 | 0.6356 ± 0.1340 | 0.8426 ± 0.0635 |

### Step 5: Spatial Cross-Validation (Xenium)

**Input:** Best model's tile-level predictions (in per-sample registered-H&E pixels) + Xenium cell data (`cells_partitioned_by_annotation.csv` + optional Seurat RDS)
**Output:** Molecular validation figures

This is the paper's main novelty — proving that AI-flagged regions have the expected molecular signature.

> [!NOTE]
> **Registration is now trivial.** Because we tile from the per-sample registered H&E, tile `(x, y)` coordinates are in the **same pixel frame** that `cells_partitioned_by_annotation.csv` uses for `x_centroid` / `y_centroid`. The risky H&E↔Xenium alignment step that was flagged in earlier revisions of this plan is resolved: for any predicted tile bounding box, cell membership is a direct `(x, y) ∈ box` test per donor.

```
  For each tile predicted as "airway_epithelial_remodeling":
    1. Bounding box is already in the per-sample registered H&E pixel frame.
    2. Intersect with cells_partitioned_by_annotation.csv rows for the same
       `sample` (donor) where `x_centroid`,`y_centroid` fall inside the box.
    3. Aggregate expression per predicted region (region-level, not cell-level)
       from the corrected Seurat RDS or transcripts.csv:
         - HIGH expected:  KRT5, KRT14, KRT6A, TP63
         - LOW expected:   FOXJ1, MUC5AC, SCGB1A1
    4. Compare to tiles predicted as "normal_airway" on the same donor:
         - Wilcoxon rank-sum test (region-level)
         - Spearman correlation between prediction confidence and marker expression
    5. Figures:
         - AI prediction overlay on the donor's registered H&E
         - KRT5 expression heatmap on the same image
         - Scatter: AI confidence vs. marker expression
         - Violin plots: marker expression by predicted class
```

---

## Execution Timeline

### Phase 0: Source-Data Correctness (April 21) — 1 day

| Task | Time | Dependency |
|---|---|---|
| Validate `sample_gsm_map.py` against annotation folder listing (45/45) | done | — |
| Dry-run `download_registered_he.py` to confirm 42 of 45 donors resolve | done | — |
| Download supervised cohort registered TIFFs (~30 GB) | 2–4 hrs | Network |
| QC on 5 donors: run `overlay_annotations.py --samples …` and eyeball | 1 hr | Downloads complete |

### Phase 1: Setup (April 14–16) — 3 days

| Task | Time | Dependency |
|---|---|---|
| Request HuggingFace access (CONCH, UNI2-h, Virchow2) | 15 min | None |
| Download OpenMidnight weights | 30 min | None |
| Set up conda environment (`timm`, `torch`, `tifffile`, `shapely`, `huggingface_hub`) | 1 hr | None |
| Rewrite `tile_extraction.py` to read per-sample registered TIFFs | done (Apr 21) | Phase 0 |
| Run `python src/preprocessing/run_all.py --skip-download` to extract + QC tiles | 2 hrs | Script ready |
| Inspect extracted tiles — quality, class balance, donor coverage | 1 hr | Tiles extracted |

### Phase 2: Embedding + Training (April 17–20) — 4 days

| Task | Time | Dependency |
|---|---|---|
| Write embedding extraction script (model-agnostic) | 3 hrs | Environment ready |
| Extract OpenMidnight embeddings (start here — no access wait) | 1 hr | Tiles + OpenMidnight weights |
| Extract CONCH embeddings (once approved) | 1 hr | HuggingFace approval |
| Extract UNI2-h embeddings (once approved) | 1 hr | HuggingFace approval |
| Extract Virchow2 embeddings (once approved) | 1 hr | HuggingFace approval |
| Train classifiers (all 4 models) | 2 hrs | All embeddings |
| CONCH zero-shot evaluation | 2 hrs | CONCH embeddings |
| Generate comparison table + confusion matrices | 2 hrs | All classifiers trained |

### Phase 3: Spatial Validation (April 21–23) — 3 days

| Task | Time | Dependency |
|---|---|---|
| Locate and load IPF Xenium data | 2 hrs | Cluster access |
| Sanity-check tile (x,y) ↔ `cells_partitioned_by_annotation.csv` lookup on 3 donors | 1 hr | Tiles extracted. (No full H&E↔Xenium registration needed — both live in the same pixel frame; we're just confirming the coordinate read.) |
| Map tile coordinates to Xenium cell rows per donor | 2 hrs | Sanity check passed |
| Compute region-level marker expression at predicted regions | 2 hrs | Coordinate mapping |
| Statistical tests (Wilcoxon, Spearman) | 2 hrs | Expression data |
| Generate spatial overlay figures | 4 hrs | All data ready |

### Phase 4: Presentation (April 24–25) — 2 days

| Task | Time |
|---|---|
| Build 5-6 slides for April 26 meeting | 4 hrs |
| Email team with preliminary results | 30 min |
| Prepare answers for anticipated questions | 1 hr |
| Buffer for unexpected issues | remaining |

---

## Presentation Plan (April 26)

6 slides:

1. **Pipeline Architecture** — The 6-step pipeline diagram (Step 0 download → Step 5 spatial validation). "Here is how we go from GEO raw data to molecular validation."

2. **Foundation Model Benchmark** — 4-model comparison table. "We evaluated 4 state-of-the-art tile encoders on 712 expert-annotated regions."

3. **CONCH Zero-Shot Results** — Can a vision-language model detect remodeled epithelium with no training? Text query results + heatmaps.

4. **Supervised Classification Results** — Per-class F1/AUROC across all 4 models. Which model best distinguishes remodeled epithelium from normal tissue?

4. **Deployment: Full-Tissue Discovery Pipeline** — A tile-level classifier (H-optimus-1 or GenBio-PathFM) is trained on all labeled tiles and deployed to scan all 42 registered H&E TIFFs. It groups adjacent high-probability 'airway_epithelial_remodeling' tiles into unannotated candidate regions.
5. **Spatial Cross-Validation** — The money slide. AI-flagged remodeled regions show elevated KRT5/KRT14 and reduced FOXJ1/MUC5AC in Xenium data. Overlay figures.

6. **Next Steps** — Pathologist review of `remodeled_epithelium` regions for squamous metaplasia sub-classification. BPD transfer. Cross-disease validation plan.

---

## What Happens After April 26

### Short-term (May 2026)

| Action | Dependency |
|---|---|
| Send pathologist annotation request (doc 5) to Lida Hariri | PI approval at April 26 meeting |
| Pathologist reviews 10-15 `remodeled_epithelium` regions for squamous metaplasia | Hariri availability |
| Apply best model to BPD H&E (zero training, transfer test) | April 26 results |
| If transfer fails → request BPD sparse annotations from pathologist | BPD transfer results |

### Medium-term (June–August 2026)

| Action | Dependency |
|---|---|
| Cross-disease validation: COPD, CF, T21 (if H&E data available) | LungMAP data access |
| Full Aim 2 niche characterization on validated regions | Aim 1 results + team coordination |
| Multi-modal classifier (H&E embeddings + Xenium features) | Aim 2 results |
| Paper draft: methods + Aim 1 results | All above |

### Paper framing

> **Not this:** "Benchmarking pathology foundation models for metaplasia detection"

> **This:** "Paired computational pathology and spatial transcriptomics identifies epithelial remodeling states in chronic lung disease"

The foundation model benchmark is a **methods component**, not the paper. The paper is about the biological insight: what H&E morphology + Xenium spatial data together reveal about lung remodeling across diseases.

---

## Risk Register

| Risk | Likelihood | Impact | Mitigation |
|---|---|---|---|
| HuggingFace access delayed >48 hrs | Medium | Low | Start with OpenMidnight (open access). Pipeline works the same |
| Too few `airway_epithelial_remodeling` polygons (~20 total across merged labels) | High | Medium | Already merged labels + added microscopic_honeycombing. If still too few, train binary: `airway_epithelial_remodeling` vs. `everything_else`. Report confidence intervals honestly |
| 3 TMA5 donors have no registered H&E on GEO (`TILD028LA`, `TILD167LA`, `VUHD049`) | Confirmed | Low | Downloader marks them `"unavailable"` in the manifest and Step 1 skips them. Out of 45 donors, we lose 2 `airway_epithelial_remodeling` contributors (both in TMA5 less-affected) and one control — not catastrophic. Fallback if needed: request the TIFFs directly from the Banovich lab |
| ~~Spatial registration fails (H&E ↔ Xenium coordinate mismatch)~~ | Resolved | — | Not a risk anymore: tile (x, y) is in the same pixel frame as `cells_partitioned_by_annotation.csv` (`x_centroid`, `y_centroid`) once we tile from the per-sample registered H&E |
| Effective N is small despite large cell counts | High | Medium | Report results at polygon/donor level, not cell level. Use bootstrap CIs. Be transparent in the paper |
| Classifier overfits (small donor count per class) | Medium | Medium | Donor-held-out CV catches this. Use strong regularization. Report confidence intervals |
| CONCH zero-shot fails on metaplasia | Medium | Low | This is a FINDING, not a failure. "Zero-shot fails → supervised needed" is a valid result |
| Team doesn't show progress at April 26 | High | Low | Your computational results are independently presentable. Advisor already supports this path |

---

## File Organization

All generated tiles, embeddings, predictions, and figures must live under dataset-scoped **`outputs/`** paths (see repo [`AGENTS.md`](../../AGENTS.md)). Do not write pipeline artifacts to the repository root.

```
LungMAP_Metaplasia/
├── docs/
│   ├── 7_Final_Execution_Plan.md             # Stub linking here + current narrative
│   ├── 9_Complete_Project_Story.md           # Canonical end-to-end story (newer)
│   └── archive_planning_phase/               # Historical planning docs (1–8)
│       ├── 1_Biology_and_Project_Explained.md
│       ├── …
│       └── 7_Final_Execution_Plan.md          # THIS DOCUMENT (full plan)
│
├── data/
│   ├── GSE250346/                             # IPF: TMAs, annotations, registered_tifs/
│   └── GSE297945/                             # BPD: slides, lasso_files, molecular_validation/
│
├── outputs/                                   # All workflow artifacts (required layout)
│   ├── IPF_GSE250346/
│   │   ├── training/                          # tiles/, embeddings/, results_cv/
│   │   ├── full_tissue_inference/             # predictions/, figures/, tiles/
│   │   └── molecular_validation/              # validation CSVs, plots/, tissue_overlays/
│   ├── BPD_GSE297945/
│   │   ├── whole_tma_inference/               # predictions/, figures/, tiles/
│   │   └── molecular_validation/              # registration + BPD marker enrichment
│   └── cross_disease_umap/                    # shared_latent_space/ (optional)
│
├── src/
│   ├── preprocessing/                         # download, tile_extraction, overlays, run_all
│   ├── embed_extraction.py                    # Step 2
│   ├── classifier_training.py               # Steps 3–4
│   ├── validate_xenium_signatures.py        # Step 5 IPF: ipf-anchor, ipf-tiles
│   ├── generate_convergence_figures.py
│   ├── generate_tissue_convergence_overlays.py
│   ├── bpd_tile_registration.py             # BPD tile → PDL assignment
│   ├── bpd_molecular_validation.py         # BPD Xenium marker counts / enrichment
│   ├── cross_disease_umap.py
│   └── download_xenium_validation_data.py
│
├── data/GSE250346/registered_tifs/           # Step 0 output (per-sample H&E)
│   └── download_manifest.json
└── AGENTS.md
```

---

## Summary

| Question | Answer |
|---|---|
| What am I building? | A tile-level full-tissue discovery pipeline trained on pathologist annotations using robust foundation model embeddings |
| Which models? | CONCH, CONCHv1.5, UNI2-h, Virchow2, OpenMidnight, GigaPath, H-optimus-1, GenBio-PathFM |
| What training data? | 2,534 QC-passed tiles from 177 in-class polygons across **42** usable sample folders / **32** biological subjects |
| How do I split? | By subject for evaluation (OOF results), then train on ALL tiles for deployment |
| What do I present April 26? | Subject-held-out benchmark + full-tissue inference overlays finding novel remodeling |
| What's the paper about? | Paired computational pathology scanning + spatial transcriptomics reveals remodeling states |
| What do I do today? | Test the 4 deployment scripts (`final_model_training.py`, `full_tissue_tiling.py`, `full_tissue_inference.py`, `prediction_overlay.py`) on Colab GPU |
