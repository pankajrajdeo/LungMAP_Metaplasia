# Pathologist Annotation Request — LungMAP Metaplasia Project

> **Prepared by:** Pankaj Rajdeo, Salomonis Lab, CCHMC
> **PI:** Nathan Salomonis
> **Date:** April 2026
> **Estimated pathologist time:** 3-5 hours total across all cohorts

---

## 1. Purpose

We are building an AI model to detect epithelial remodeling states (squamous metaplasia, goblet cell metaplasia, and related changes) in lung tissue from H&E images. We have a **training set** from IPF (expert-annotated by the Banovich lab, published in *Nature Genetics* 2025). We need **small validation sets** across other lung diseases to demonstrate cross-disease generalizability.

We are NOT asking for exhaustive whole-slide annotation. We need **sparse expert-reviewed Regions of Interest (ROIs)** — targeted polygon annotations around examples of specific tissue features.

---

## 2. Harmonized Label Schema

Please use these labels when annotating. They are designed to be comparable across all lung diseases and age groups.

### Primary labels (required)

| Label | Definition | Example morphology |
|---|---|---|
| `normal_airway` | Intact pseudostratified columnar epithelium with ciliated cells | Orderly ciliated cells lining a bronchiole |
| `normal_alveoli` | Thin-walled air sacs with intact AT1/AT2 cells | Delicate septa, no fibrosis |
| `squamous_metaplasia` | Stratified squamous epithelium replacing normal airway lining | Flat, layered cells, possible keratinization |
| `goblet_cell_metaplasia` | Excess goblet (mucus-producing) cells in abnormal locations | Goblet cells in peripheral airways or alveolar regions |
| `remodeled_epithelium` | Epithelium that is abnormal but doesn't fit squamous or goblet metaplasia specifically | Hyperplastic, disorganized, or transitional epithelium |
| `fibrosis` | Excessive collagen / connective tissue deposition | Dense pink (eosinophilic) matrix, loss of air spaces |

### Secondary labels (if observed)

| Label | Definition |
|---|---|
| `hyperplastic_aec` | Hyperplastic alveolar epithelial cells (reactive AT2) |
| `inflammation` | Dense immune cell infiltration |
| `honeycomb_change` | Cystic remodeling with fibrosis |
| `arrested_alveolarization` | Simplified, enlarged alveoli (primarily BPD) |
| `artifact` | Tissue folding, tears, or staining artifacts — mark to exclude |

### Label hierarchy

```
  normal
  ├── normal_airway
  └── normal_alveoli
  
  epithelial_remodeling (the broad class)
  ├── squamous_metaplasia
  ├── goblet_cell_metaplasia
  ├── remodeled_epithelium (other/ambiguous)
  └── hyperplastic_aec
  
  stromal_remodeling
  ├── fibrosis
  └── honeycomb_change
  
  other
  ├── inflammation
  ├── arrested_alveolarization
  └── artifact
```

---

## 3. What We Need Per Disease

### A. IPF (GSE250346) — EXISTING ANNOTATIONS + TARGETED REVIEW

We already have 712 expert-annotated polygons from the Banovich lab pathologist across 45 samples and 25 tissue types. These serve as our **training set**. However, the existing labels include `remodeled_epithelium` (9 polygons, 26 donors) and `goblet_cell_metaplasia` (2 polygons, 6 donors) but do NOT include `squamous_metaplasia` as a distinct label.

**Important request:** Please review **10-15 of the existing `remodeled_epithelium` regions** and indicate whether any show features of `squamous_metaplasia` specifically (stratified squamous cells, keratinization). This refinement is critical — our project focuses on metaplasia, but the current label set does not distinguish squamous from other epithelial remodeling. Even confirming that none of the existing regions are squamous is valuable, as it tells us squamous metaplasia may be rare in this IPF cohort.

**Estimated time:** ~1 hour to review 10-15 pre-annotated regions on screen.

---

### B. BPD (GSE297945) — PRIORITY

**H&E images available:** `PedTMA1_A1.svs` and `PedTMA1_B1.svs` (17 infant samples across 2 TMA slides)

**Request:** 15-25 annotated ROIs total, covering:

| Label | Target ROIs | Notes |
|---|---|---|
| `normal_airway` | 3-5 | Intact neonatal airway epithelium |
| `normal_alveoli` | 3-5 | Normal-appearing alveoli for the developmental stage |
| `squamous_metaplasia` | Annotate if present | **May be rare or absent in neonates — confirming absence is itself informative** |
| `goblet_cell_metaplasia` | Annotate if present | **May be rare — absence is useful data** |
| `remodeled_epithelium` | 3-5 | **The safe fallback label.** Any abnormal epithelium that doesn't clearly fit squamous or goblet categories. Preferentially use this over forcing a specific metaplasia call. |
| `fibrosis` | 2-3 | If present |
| `arrested_alveolarization` | 2-3 | Characteristic BPD feature — important for disease-specific context |

> **Note to pathologist:** Neonatal lung tissue may not exhibit the same metaplastic changes seen in adult IPF. We expect `squamous_metaplasia` and `goblet_cell_metaplasia` to be uncommon in BPD. If these lesions are absent, please document that in a brief note — the absence is scientifically meaningful and helps us calibrate transfer expectations. `remodeled_epithelium` should be used for any epithelial abnormality that doesn't fit a specific metaplasia subtype.

**Expected time:** ~1-2 hours

---

### C. COPD — IF H&E DATA AVAILABLE

**Status:** We need to identify/obtain H&E slides. Possible sources:
- LungMAP consortium
- CCHMC pathology archive (adult cases if available)
- Public datasets (GTEx lung, TCGA adjacent normal)

**Request (once slides available):** 10-15 annotated ROIs:

| Label | Target ROIs |
|---|---|
| `normal_airway` | 2-3 |
| `squamous_metaplasia` | As many as present (common in COPD) |
| `goblet_cell_metaplasia` | As many as present (common in COPD) |
| `remodeled_epithelium` | 2-3 |
| `fibrosis` | 2-3 |

**Expected time:** ~1 hour

---

### D. CF and T21 — LOWER PRIORITY

**Status:** Need to identify H&E data sources within LungMAP.

**Request (once available):** 5-10 annotated ROIs per disease, same label schema.

**Expected time:** ~30-45 minutes each

---

## 4. Annotation Tool and Format

### Recommended tool: QuPath

- **Download:** https://qupath.github.io/ (free, open-source)
- **Why:** Standard in digital pathology, supports SVS/TIFF, exports GeoJSON

### Step-by-step

1. Open the H&E image in QuPath
2. Use the **Polygon** or **Freehand** drawing tool
3. Draw a region around the tissue feature
4. In the annotation panel, set the **Classification** to the label name (e.g., `squamous_metaplasia`)
5. Repeat for all ROIs
6. Export: `File → Export → GeoJSON` (this matches the format of the existing IPF annotations)

### Important notes

- **Draw tight boundaries** around the feature, not the entire field of view
- **Multiple disconnected regions** of the same type → draw separate polygons, we'll handle grouping
- **Ambiguous regions** → label as `remodeled_epithelium` — this is the safe fallback for any abnormal epithelium that doesn't clearly fit squamous or goblet metaplasia
- **Absence is data** → if you scan a slide and find no squamous or goblet metaplasia, a brief note saying so is as useful as a positive annotation
- **No annotation needed** for regions you're uncertain about — skip them rather than guess

---

## 5. Delivery

Please send the exported GeoJSON files (one per slide) to Pankaj Rajdeo at [email].

### File naming convention

```
  [Disease]_[SampleID]_annotations.geojson
  
  Examples:
    BPD_PDL001_annotations.geojson
    BPD_PDL003_annotations.geojson
    COPD_sample1_annotations.geojson
```

---

## 6. Timeline

| Phase | When | What |
|---|---|---|
| **Phase 1** | April 26 meeting | Present IPF pilot results, request pathologist time |
| **Phase 2** | May 2026 | BPD annotation (priority) |
| **Phase 3** | May-June 2026 | COPD/CF/T21 annotation (if data available) |

---

## 7. Context for the Pathologist

This annotation effort supports a computational pathology study within the LungMAP3 consortium. The goal is to train AI models that can screen large H&E slide collections for epithelial remodeling states. The existing Banovich lab annotations (712 polygons, 25 tissue types) demonstrated that expert-annotated regions can be used for supervised learning. Your annotations will provide the cross-disease validation needed to show the model generalizes beyond IPF.

**The clinical motivation:** Squamous metaplasia is increasingly recognized as a marker of disease progression across multiple lung conditions, but systematic screening is impractical without computational assistance. Your annotations help bridge the gap between expert pathology knowledge and scalable AI-based detection.

**Impact:** Your name will appear in the acknowledgments (or as a co-author if the annotation contribution is substantial) of the resulting publication.
