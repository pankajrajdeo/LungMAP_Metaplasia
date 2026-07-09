# IPF dataset (GSE250346) — available assets, pathologist labels, and supervised consolidation

> **Purpose:** Single reference artifact for what the IPF cohort contains, what each file is, the full pathologist vocabulary, and how it collapses to four supervised classes for tile extraction.  
> **Consolidation source of truth:** `src/preprocessing/tile_extraction.py` — `LABEL_MAP` and `EXCLUDED_LABELS`  
> **Cell counts:** `data/GSE250346/GSE250346_HE_annotations/cells_partitioned_by_annotation.csv` / `data/DATA_MANIFEST.md` (sums below reconcile to **790,934** cells across the 25 named labels; manifest text cites **790,935** rows — treat as ~791k.)

---

## Cohort and citation

| Field | Value |
|--------|--------|
| **GEO** | [GSE250346](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE250346) |
| **Paper** | Vannan et al., *Nature Genetics* 2025 — spatial transcriptomics and distal lung remodeling in IPF |
| **Design** | Five tissue microarray (TMA) H&E whole-slide images + per-sample **registered** H&E TIFFs + Xenium spatial transcriptomics; pathologist polygons on the per-sample registered H&E pixel frame |
| **Donors / cores** | 45 IPF samples with polygon annotations (712 polygons total across TMAs 1–5). **42 usable** for tiling: 3 TMA5 donors have no registered H&E published on GEO (`TILD028LA`, `TILD167LA`, `VUHD049`) |

---

## What is available (local vs cluster)

### On this machine (`data/GSE250346/`)

| Asset | Path / pattern | What it is |
|--------|----------------|------------|
| **Per-sample registered H&E** ★ | `registered_tifs/GSM*_<donor>_registered_HE.tif` (after Step 0) | Single-sample H&E aligned to the Xenium DAPI coordinate frame. **Same pixel space as GeoJSON polygons and as `x_centroid, y_centroid` in the cell CSV.** This is the correct input to Step 1 tile extraction. 42 of 45 available on GEO. |
| **TMA whole-slide images** | `IPFTMA1.svs.tiff` … `IPFTMA5.svs.tiff` | Pyramid TIFFs of each TMA (grid of patient cores per slide). **Not** in the annotation coordinate frame — kept only for QA/context, not tiling. |
| **Pathologist regions** | `GSE250346_HE_annotations/IPFTMA{n}_annotations/<donor_id>/*.geojson` | One file per drawn region: polygon geometry in the **per-sample registered H&E pixel space** + `properties.name` = label. **712** GeoJSON files. |
| **Cell ↔ region bridge** | `GSE250346_HE_annotations/cells_partitioned_by_annotation.csv` | One row per Xenium cell: which polygon it falls in, H&E `(x_centroid, y_centroid)` **in the same registered frame as the TIFFs**, `tma`, cell type, CNiche/TNiche, etc. |
| **Sample ↔ GSM index** | `src/preprocessing/sample_gsm_map.py` | Canonical folder → GSM → TMA → status → candidate filenames map; also lists the 3 donors that have no registered H&E on GEO. |
| **Gene-name / Xenium readme** | `RDS_README.txt` | Describes Xenium outputs, **corrected vs preprint gene swaps** (use corrected Seurat/transcripts for expression). |

### Typical use

- **Supervised tiles:** `download_registered_he.py` → per-sample TIFF → `tile_extraction.py` (polygons on matching TIFF) → PNG tiles under class subfolders of `outputs/IPF_GSE250346/training/tiles_raw/`, then QC to `outputs/IPF_GSE250346/training/tiles/` (see `AGENTS.md` and `src/preprocessing/tile_qc.py`).
- **Molecular validation:** Predicted tile (x, y) ↔ same cells in `cells_partitioned_by_annotation.csv` (same pixel frame) ↔ expression (cluster RDS or transcript files). No separate registration step required.

### Not stored locally (usually on cluster / GEO)

| Asset | Role |
|--------|------|
| Seurat `…CORRECTED…082024.rds` | Expression matrix + metadata |
| `output-XETG…tar.gz`, `transcripts.csv.gz` | Raw or processed Xenium outputs |
| Large `RAW.tar` / TMA5 archives | Full instrument payloads |

---

## All pathologist labels (25 types)

These are the `annotation_type` values in the Banovich mapping. Counts are **cells assigned to that label** (not polygons).

| # | Label | Cells | Notes |
|---|--------|-------|--------|
| 1 | fibrosis | 197,225 | Fibrotic parenchyma |
| 2 | minimally_remodeled_alveoli | 128,173 | Near-normal alveolar reference |
| 3 | normal_alveoli | 83,417 | Alveolar reference |
| 4 | advanced_remodeling | 64,853 | Severe remodeling (excluded from supervised merge — few polygons, ambiguous) |
| 5 | remodeled_epithelium | 51,957 | Airway / epithelial remodeling target |
| 6 | microscopic_honeycombing | 45,179 | Cystic / honeycomb change → merged to airway epithelial remodeling in code |
| 7 | mixed_inflammation | 36,217 | Excluded |
| 8 | emphysema | 32,434 | Excluded |
| 9 | small_airway | 31,680 | → `normal_airway` |
| 10 | remnant_alveoli | 23,832 | Excluded |
| 11 | large_airway | 21,809 | → `normal_airway` |
| 12 | severe_fibrosis | 14,482 | → `fibrotic_remodeling` |
| 13 | muscularized_artery | 10,632 | Excluded |
| 14 | TLS | 9,690 | Excluded |
| 15 | artery | 8,999 | Excluded |
| 16 | hyperplastic_aec | 7,992 | Excluded (reactive alveolar repair; not grouped with airway metaplasia in current map) |
| 17 | interlobular_septum | 7,148 | Excluded |
| 18 | granuloma | 5,733 | Excluded |
| 19 | venule | 4,052 | Excluded |
| 20 | fibroblastic_focus | 2,102 | → `fibrotic_remodeling` |
| 21 | goblet_cell_metaplasia | 1,650 | → `airway_epithelial_remodeling` |
| 22 | airway_smooth_muscle | 1,375 | Excluded (+ typo variant in data) |
| 23 | epithelial_detachment | 192 | Excluded (+ typo variant in data) |
| 24 | giant_cell | 85 | Excluded |
| 25 | multinucleated_cell | 26 | Excluded |
| | **Sum** | **790,934** | |

**Typo keys handled in code (not separate rows above):** `epithelial_detatchment`, `ariway_smooth_muscle` — counted under the canonical labels in practice when parsing filenames / CSV.

---

## Label consolidation tree — 25 original → 4 supervised + 15 excluded

```
╔═══════════════════════════════════════════════════════════════════════════════════════════════════════════════╗
║         LABEL CONSOLIDATION TREE  ·  25 original → 4 supervised classes  +  15 excluded                     ║
║         Source: src/preprocessing/tile_extraction.py  ·  LABEL_MAP + EXCLUDED_LABELS                        ║
╠═══════════════════════════════════════════════════════════════════════════════════════════════════════════════╣
║  CONSOLIDATED CLASS (LABEL_MAP)     CELLS       ORIGINAL LABELS                           CELLS             ║
╠═══════════════════════════════════════════════════════════════════════════════════════════════════════════════╣
║                                                          ┌─── small_airway                31,680            ║
║  normal_airway                       53,489  ────────────┤                                                  ║
║                                                          └─── large_airway                21,809            ║
╠═══════════════════════════════════════════════════════════════════════════════════════════════════════════════╣
║                                                          ┌─── minimally_remodeled_alveoli 128,173           ║
║  preserved_alveoli                  211,590  ────────────┤                                                  ║
║                                                          └─── normal_alveoli              83,417            ║
╠═══════════════════════════════════════════════════════════════════════════════════════════════════════════════╣
║                                                          ┌─── fibrosis                   197,225            ║
║  fibrotic_remodeling                213,809  ────────────┼─── severe_fibrosis             14,482            ║
║                                                          └─── fibroblastic_focus           2,102            ║
╠═══════════════════════════════════════════════════════════════════════════════════════════════════════════════╣
║                                                          ┌─── remodeled_epithelium        51,957            ║
║  airway_epithelial_remodeling        98,786  ────────────┼─── microscopic_honeycombing    45,179  ◄─ added  ║
║                                                          └─── goblet_cell_metaplasia       1,650            ║
╠═══════════════════════════════════════════════════════════════════════════════════════════════════════════════╣
║  SUPERVISED TOTAL                   577,674  10 labels → 4 classes   (73.1% of 790,934 cells)               ║
╠═══════════════════════════════════════════════════════════════════════════════════════════════════════════════╣
║  EXCLUDED  (EXCLUDED_LABELS)  ─ ─ ─ ─ ─ ─ ─ ─ ─ ─ ─ ─ ─ ─ ─ ─ ─ ─ ─ ─ ─ ─ ─ ─ ─ ─ ─ ─ ─ ─ ─ ─ ─ ─ ─   ║
║                                                                                                             ║
║  Structural / ambiguous remodeling                                                                          ║
║    advanced_remodeling           64,853   ← only ~5 polygons; label deemed ambiguous                        ║
║    remnant_alveoli               23,832                                                                     ║
║    interlobular_septum            7,148                                                                     ║
║                                                                                                             ║
║  Inflammation / immune                                                                                      ║
║    mixed_inflammation            36,217                                                                     ║
║    granuloma                      5,733                                                                     ║
║    TLS                            9,690                                                                     ║
║                                                                                                             ║
║  Emphysema / destruction                                                                                    ║
║    emphysema                     32,434                                                                     ║
║                                                                                                             ║
║  Vascular                                                                                                   ║
║    muscularized_artery           10,632                                                                     ║
║    artery                         8,999                                                                     ║
║    venule                         4,052                                                                     ║
║                                                                                                             ║
║  Alveolar (reactive, not airway metaplasia)                                                                 ║
║    hyperplastic_aec               7,992   ← reactive alveolar repair; different biology                    ║
║                                                                                                             ║
║  Airway / epithelial (too small / structural)                                                               ║
║    airway_smooth_muscle           1,375   [includes typo: ariway_smooth_muscle]                            ║
║    epithelial_detachment            192   [includes typo: epithelial_detatchment]                          ║
║                                                                                                             ║
║  Rare morphology                                                                                            ║
║    giant_cell                        85                                                                     ║
║    multinucleated_cell               26                                                                     ║
╠═══════════════════════════════════════════════════════════════════════════════════════════════════════════════╣
║  EXCLUDED TOTAL                     213,260  15 labels excluded        (27.0% of 790,934 cells)             ║
╠═══════════════════════════════════════════════════════════════════════════════════════════════════════════════╣
║  GRAND TOTAL                        790,934  25 labels                                                      ║
╚═══════════════════════════════════════════════════════════════════════════════════════════════════════════════╝
```

### Key design choice (airway_epithelial_remodeling)

- **`microscopic_honeycombing`** (45,179 cells) is merged into **`airway_epithelial_remodeling`**, not left unmapped.  
- **Rationale (code comment):** bronchiolar-type epithelium lining honeycomb cysts — aligns with the airway-centric remodeling bucket.  
- **Effect:** `airway_epithelial_remodeling` cell total **51,957 + 1,650 + 45,179 = 98,786** (~**+84%** vs merging only remodeled + goblet).

### Class balance (by cell counts in annotated regions)

| Consolidated class | Cells | Share of supervised (577,674) |
|--------------------|-------|----------------------------------|
| fibrotic_remodeling | 213,809 | 37.0% |
| preserved_alveoli | 211,590 | 36.7% |
| airway_epithelial_remodeling | 98,786 | 17.1% |
| normal_airway | 53,489 | 9.3% |

**Caveat:** Cell counts **≠** independent training samples. Effective *N* for generalization is driven by **donors and polygons** (e.g. remodeling still has few polygons despite many cells). Use donor-held-out splits and report polygon-level uncertainty where relevant.

---

## Machine-readable map (duplicate of code)

For scripts and reviewers, the same logic in plain form:

**`LABEL_MAP` (supervised)**

| Original label | Consolidated class |
|----------------|-------------------|
| small_airway, large_airway | normal_airway |
| normal_alveoli, minimally_remodeled_alveoli | preserved_alveoli |
| fibrosis, severe_fibrosis, fibroblastic_focus | fibrotic_remodeling |
| remodeled_epithelium, goblet_cell_metaplasia, microscopic_honeycombing | airway_epithelial_remodeling |

**`EXCLUDED_LABELS`**

`artery`, `venule`, `muscularized_artery`, `mixed_inflammation`, `granuloma`, `TLS`, `epithelial_detachment`, `epithelial_detatchment`, `airway_smooth_muscle`, `ariway_smooth_muscle`, `advanced_remodeling`, `emphysema`, `multinucleated_cell`, `giant_cell`, `remnant_alveoli`, `interlobular_septum`, `hyperplastic_aec`

---

*Last aligned with `tile_extraction.py`, `sample_gsm_map.py`, and `DATA_MANIFEST.md` — update this file when `LABEL_MAP`, exclusions, or the registered-HE availability list changes.*
