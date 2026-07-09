# Your Data — First-Principles Explanation

> **Archived planning doc:** Image paths below reference `images/*.png` relative to this folder; those assets are not shipped in this repository — figures may show as broken unless you restore PNGs under `docs/archive_planning_phase/images/`. Pipeline outputs belong under dataset-scoped `outputs/...` per [`../../AGENTS.md`](../../AGENTS.md).

> **For:** Pankaj Rajdeo (CCHMC)
> **Location:** `data/` directory in your LungMAP_Metaplasia project

---

## Table of Contents
1. [What is GEO?](#1-what-is-geo)
2. [Your Two Datasets](#2-your-two-datasets)
3. [What is a TMA?](#3-what-is-a-tma--tissue-microarray)
4. [What is H&E?](#4-what-is-he--the-photographs-of-tissue)
5. [What is Xenium?](#5-what-is-xenium--the-molecular-map)
6. [The Paired Magic](#6-the-paired-magic--same-tissue-two-views)
7. [What Are the Pathologist Annotations?](#7-what-are-the-pathologist-annotations--the-gold)
8. [File-by-File Walkthrough](#8-file-by-file-walkthrough)
9. [How Does This Connect to Your Project?](#9-how-does-this-connect-to-your-project)

---

## 1. What is GEO?

**GEO (Gene Expression Omnibus)** is basically **Google Drive for biology data**, run by the NIH.

When scientists do experiments involving gene expression, they are **required** by journals to upload their raw data to GEO before publishing their paper. This means anyone in the world can download and re-analyze their data.

![How GEO works — researchers deposit data, computational scientists download and reuse it](images/geo_explained.png)

**How it's organized:**
- **GSE** = a "Series" = one complete project/study (e.g., `GSE250346`)
- **GSM** = a "Sample" = one individual sample within the study (e.g., `GSM7990532` = one patient's tissue)

Think of it like Google Drive:
```
  GSE250346 (shared folder = the whole study)
    ├── GSM7990532 (subfolder = Patient 1's data)
    ├── GSM7990533 (subfolder = Patient 2's data)
    ├── ...
    └── Supplementary files (the processed results, images, annotations)
```

**You downloaded data from two GSE projects. Both are from the Banovich Lab at TGen (Translational Genomics Research Institute).**

---

## 2. Your Two Datasets

You have data from two separate published studies. Both used the exact same technology (Xenium spatial transcriptomics + H&E imaging) on lung tissue, but studied different diseases in different age groups:

### Dataset 1: GSE250346 — IPF (Adult Lungs)

| | |
|---|---|
| **Disease** | **Idiopathic Pulmonary Fibrosis (IPF)** — adult lungs where the tissue is progressively scarring and stiffening |
| **Patients** | 35 unique adult lungs (healthy donors + IPF patients from Vanderbilt University) |
| **Paper** | Vannan et al., *Nature Genetics* 2025 |
| **What they found** | Used spatial transcriptomics to map how lung tissue remodels during fibrosis — identified molecular neighborhoods ("niches") and ranked tissue regions from "barely affected" to "severely remodeled" |
| **Why it matters to you** | This dataset has **pathologist-drawn annotations** labeling 25 tissue features including `goblet_cell_metaplasia`. This is your primary training dataset. |

### Dataset 2: GSE297945 — BPD (Neonatal Lungs)

| | |
|---|---|
| **Disease** | **Bronchopulmonary Dysplasia (BPD)** — premature infant lungs that were injured before they finished developing |
| **Patients** | 17 infant lungs from the Human Infant Lung Repository at Vanderbilt |
| **Paper** | Mallapragada et al., *Am J Physiol Lung* 2025 |
| **What they found** | Created a spatial atlas of neonatal lung injury, developing severity scores along a continuum rather than binary "disease vs. control" |
| **Why it matters to you** | Provides a second disease cohort (pediatric) to show your method generalizes across age and disease. No pathologist region annotations, but has H&E images and computational niches. |

**Together these give you:** adult fibrotic lungs + infant injured lungs with paired imaging and molecular data — two completely different conditions with the thread of epithelial remodeling connecting them.

---

## 3. What is a TMA (Tissue Microarray)?

Your H&E image files are **TMA** images. Here's what that means:

Normally, looking at tissue under a microscope means one patient per slide. That's slow. A **Tissue Microarray** is a shortcut:

![How a TMA is constructed from multiple patient tissue blocks](images/tma_construction.png)

```
  THE TMA IDEA:

  Instead of:  1 patient → 1 slide → 1 image
  They do:     35 patients → punch small cores → arrange on 1 slide → 1 image

  Result: A single glass slide with a GRID of tiny tissue circles,
         each circle from a different patient
```

**What this means for your files:**

| File | What it actually is |
|---|---|
| `IPFTMA1.svs.tiff` | A high-resolution scan of TMA slide #1 with ~7 patient cores arranged in a grid |
| `IPFTMA2.svs.tiff` | TMA slide #2 with ~9 patient cores |
| `IPFTMA3.svs.tiff` | TMA slide #3 with ~4 patient cores |
| `IPFTMA4.svs.tiff` | TMA slide #4 with ~8 patient cores |
| `IPFTMA5.svs.tiff` | TMA slide #5 with ~17 patient cores (the biggest one at 214 MB) |
| `PedTMA1_A1.svs` | Pediatric TMA slide A with 17 infant cores |
| `PedTMA1_B1.svs` | Pediatric TMA slide B — **technical replicate** of slide A (same cores, second section) |

So when you open `IPFTMA1.svs.tiff`, you don't see one patient's lung — you see a grid of small circles, each circle being a small punch of tissue from a different patient.

**SVS/TIFF format:** This is the standard format for whole-slide digital pathology images. They're pyramidal (stored at multiple zoom levels) so you can zoom from the full slide down to individual cells. Libraries like OpenSlide and LazySlide can read them.

---

## 4. What is H&E (The Photographs of Tissue)?

**H&E = Hematoxylin & Eosin stain.** It's the most common stain in pathology — the "default" way to look at tissue.

- **Hematoxylin (H)** stains cell nuclei **purple/blue** (it binds to DNA)
- **Eosin (E)** stains everything else **pink** (proteins, cytoplasm, connective tissue)

```
  What you see in an H&E image:

  Purple dots = cell nuclei (where the DNA is)
  Pink areas  = cell bodies, connective tissue, muscle
  White spaces = air spaces (alveoli, airways)
  Thick pink  = collagen/fibrosis (scar tissue)
```

A pathologist trained for years can look at an H&E image and identify:
- "This area is normal alveoli" (thin pink walls, lots of white space)
- "This area is fibrosis" (dense pink, no air spaces)
- "This area has metaplasia" (wrong cell type in the wrong place)

**Your H&E images (the `.svs.tiff` and `.svs` files) are these pathologist-grade photographs of tissue.** This is what your AI model (CONCH/UNI/Virchow) will look at.

---

## 5. What is Xenium (The Molecular Map)?

**Xenium** is a technology made by 10x Genomics. It detects **individual RNA molecules** inside intact tissue, keeping track of **where** each molecule is.

Think of it this way:

```
  H&E tells you:   "There are cells here and they look like THIS"
  Xenium tells you: "These cells are expressing THESE specific genes"
```

Xenium works by:
1. Taking a thin tissue section (right next to the one used for H&E)
2. Attaching fluorescent probes that bind to specific gene transcripts
3. Imaging the tissue to locate every single probe

The result: a table with millions of rows, each row saying:
```
  "Gene KRT5 was detected at position x=1234, y=5678"
  "Gene FOXJ1 was detected at position x=1240, y=5682"
```

From those positions, they computationally define cells and figure out which genes each cell expresses. Then they can classify what type of cell it is (epithelial, immune, mesenchymal, etc.) and which molecular neighborhood ("niche") it belongs to.

**Your Xenium data (transcript CSVs, embeddings, niche assignments) captures this molecular information.** It's on the cluster and GEO — you'll use it later for cross-validation.

---

## 6. The Paired Magic — Same Tissue, Two Views

Here's the key insight that makes the Banovich data special:

![H&E shows morphology (what tissue looks like), Xenium shows molecular activity (what genes are active) — from the same tissue section](images/paired_he_xenium_explained.png)

The Banovich lab took each tissue block and cut **two adjacent thin slices** from it:
- **Slice 1** → stained with H&E → scanned as a `.svs` image
- **Slice 2** → run through the Xenium instrument → transcript data

Because these slices are adjacent (5 micrometers apart), they show essentially the **same tissue**. The spatial coordinates align.

**Why this matters for YOUR project:**

```
  YOUR PIPELINE:

  Step 1: AI model looks at H&E image
          → "I think this region is metaplastic" (prediction)

  Step 2: Check the Xenium data at the same coordinates
          → "Is KRT5 (metaplasia marker) actually high here?"
          → If YES = prediction confirmed ✓
          → If NO  = prediction was wrong ✗

  This is molecular validation of visual predictions.
  Almost nobody does this. It's your paper's main novelty.
```

---

## 7. What Are the Pathologist Annotations? (The Gold)

This is the most valuable asset you have. A trained pathologist at Vanderbilt looked at the IPF H&E images and **drew polygons** around specific tissue features.

![How pathologist annotations overlay on tissue — colored polygons marking different tissue types](images/geojson_annotation_overlay.png)

### What they did:

1. The pathologist opened each H&E image in a viewer
2. They drew shapes (polygons) around regions they could identify
3. They labeled each polygon with a name:  `fibrosis`, `normal_alveoli`, `remodeled_epithelium`, `goblet_cell_metaplasia`, etc.
4. Each polygon was saved as a **GeoJSON file** (a standard geometry format with x/y coordinates)

### What you have:

**712 polygon files** across **45 samples** covering **25 tissue features** and **790,935 cells mapped to annotations**

```
  Example: You have a file called:
  
    VUILD107MA/goblet_cell_metaplasia_1.geojson
    
  This means:
    - Patient: VUILD107MA (an IPF patient, "more affected" region)
    - Feature: goblet cell metaplasia (the thing you're studying!)
    - Instance: #1 (the first metaplastic region found in this patient)
    
  Inside the file: a list of x,y coordinates forming a polygon
  boundary on the H&E image
```

### The cell mapping CSV

There's also a file called `cells_partitioned_by_annotation.csv` (790,935 rows) that tells you **for every cell** detected by Xenium:

```
  "Cell aaaaaacg-1 in sample VUHD116A is inside the 
   normal_alveoli_2 region, at position (1663, 82),
   belongs to cellular niche C8, transcript niche T4,
   is a SMCs/Pericytes cell, in the Mesenchymal lineage,
   on TMA1"
```

**This is a ready-made training dataset.** Each cell already has:
- Its **spatial position** on the H&E image
- Which **pathologist annotation** it belongs to (your training label)
- Its **cell type** (bioinformatically determined)
- Its **niche** (C1-C11 for cellular, T1-T11 for transcript)
- Its **lineage** (Epithelial, Endothelial, Mesenchymal, Immune)

### The label distribution

| Label | Cells | What it means |
|---|---|---|
| fibrosis | 197,225 | Dense scar tissue — thick collagen replacing normal lung |
| minimally_remodeled_alveoli | 128,173 | Near-normal air sacs, slightly affected |
| normal_alveoli | 83,417 | Healthy air sacs — your negative control |
| advanced_remodeling | 64,853 | Severely damaged tissue |
| **remodeled_epithelium** | **51,957** | **Airway lining that has changed — your primary target** |
| microscopic_honeycombing | 45,179 | End-stage fibrosis with cyst-like spaces |
| mixed_inflammation | 36,217 | Immune cell infiltration |
| emphysema | 32,434 | Destroyed air sacs (opposite of fibrosis) |
| small_airway | 31,680 | Small breathing tubes — where metaplasia happens |
| large_airway | 21,809 | Big breathing tubes |
| severe_fibrosis | 14,482 | Very dense scarring |
| **hyperplastic_aec** | **7,992** | **Alveolar cells growing abnormally** |
| **goblet_cell_metaplasia** | **1,650** | **🎯 METAPLASIA — the exact thing you're studying** |
| ... and 12 more types | ... | (arteries, venules, granulomas, etc.) |

---

## 8. File-by-File Walkthrough

Here is exactly what every file in your `data/` directory is:

### `data/GSE250346/` — IPF (Adult Lungs)

```
GSE250346/
├── IPFTMA1.svs.tiff          ← Photo of glass slide with 7 adult lung
├── IPFTMA2.svs.tiff             tissue cores. Open with OpenSlide.
├── IPFTMA3.svs.tiff             Each is 50-214 MB because they're 
├── IPFTMA4.svs.tiff             high-resolution microscopy scans.
├── IPFTMA5.svs.tiff          
│
├── RDS_README.txt             ← Documentation explaining all files
│                                 (includes gene name correction table)
├── registered_tifs/           ← 42 per-sample H&E images in the Xenium
│                                 coordinate frame
├── molecular_validation/      ← Focused validation download:
│   ├── GSE250346_Seurat_GSE250346_CORRECTED_SEE_RDS_README_082024.rds
│   ├── GSE250346_HE_annotations.tar.gz
│   └── transcripts/           ← Six transcript CSVs for the 30
│                                 high-confidence novel AER targets
│
└── GSE250346_HE_annotations/
    ├── cells_partitioned_by_annotation.csv    ← THE KEY FILE
    │     790,935 rows. Each row = one cell.
    │     Columns: sample, cell_id, annotation_type,
    │     x_centroid, y_centroid, CNiche, TNiche,
    │     cell_type, lineage, sublineage, tma
    │
    ├── IPFTMA1_annotations/     ← Pathologist polygons for TMA 1
    │   ├── VUHD116A/            ← Patient VUHD116A (healthy donor)
    │   │   ├── normal_alveoli_2.geojson
    │   │   ├── normal_alveoli_3.geojson
    │   │   └── small_airway_1.geojson
    │   ├── VUHD116B/            ← Patient VUHD116B (healthy donor)
    │   │   ├── artery_1.geojson
    │   │   ├── minimally_remodeled_alveoli_1.geojson
    │   │   └── ...
    │   └── VUILD107MA/          ← IPF patient (more affected)
    │       ├── goblet_cell_metaplasia_1.geojson  ← !!
    │       ├── fibrosis_1.geojson
    │       ├── remodeled_epithelium_1.geojson
    │       └── ...
    │
    ├── IPFTMA2_annotations/     ← Polygons for TMA 2
    ├── IPFTMA3_annotations/     ← Polygons for TMA 3
    ├── IPFTMA4_annotations/     ← Polygons for TMA 4
    └── IPFTMA5_annotations/     ← Polygons for TMA 5
```

### `data/GSE297945/` — BPD (Neonatal Lungs)

```
GSE297945/
├── PedTMA1_A1.svs             ← Photo of glass slide with 17 infant
├── PedTMA1_B1.svs                lung cores. Slide B is a technical
│                                  replicate of Slide A.
│
├── README.txt                 ← Documentation
├── molecular_validation/
│   ├── GSE297945_final_complete_cniches_tniches_allsamples_2025_05_26.rds
│   ├── GSE297945_lasso_files.tar.gz
│   └── transcripts/           ← All 34 per-PDL sample transcript CSVs
│                                 (17 samples × 2 slides)
│
└── lasso_files/               ← NOT pathologist annotations!
    ├── PDL001_slide1_cell_stats.csv.gz    ← Boundaries separating
    ├── PDL001_slide2_cell_stats.csv.gz       cores that touched on
    ├── ...                                   the TMA. Just tells you
    ├── slide1_coordinates.csv.gz             "cells here belong to
    └── slide2_coordinates.csv.gz             sample PDL001, cells
                                              there belong to PDL002"
```

### What the naming tells you

```
  VUHD116A  = VU (Vanderbilt University) + HD (Healthy Donor) + 116 + A (replicate)
  VUILD107MA = VU + ILD (Interstitial Lung Disease = IPF) + 107 + MA (More Affected)
  VUILD107LA = VU + ILD + 107 + LA (Less Affected)
  TILD028LA  = T (TGen) + ILD + 028 + LA (Less Affected)
  THD0008    = T + HD (Healthy Donor) + 0008
  PDL001     = PD (Pediatric) + L + 001
```

---

## 9. How Does This Connect to Your Project?

Here's the pipeline, file by file:

```
  ┌────────────────────┐
  │  IPFTMA1.svs.tiff  │  Your AI model (CONCH) looks at this image
  │  (H&E image)       │  and predicts: "region at coordinates
  │                    │  (800-900, 2900-3000) looks metaplastic"
  └────────┬───────────┘
           │
           ▼
  ┌────────────────────────────────┐
  │  GeoJSON annotation files     │  Check: does the pathologist agree?
  │  goblet_cell_metaplasia_1     │  The polygon at (800-900, 2900-3000)
  │  .geojson                     │  IS labeled "metaplasia" → ✓ correct
  └────────┬───────────────────────┘
           │
           ▼
  ┌────────────────────────────────────┐
  │  cells_partitioned_by_annotation   │  Deeper check: what cells are
  │  .csv                              │  in that region?
  │                                    │
  │  → 219 cells in this polygon       │
  │  → Most are Goblet cells           │
  │  → CNiche C9, TNiche T9            │
  │  → Epithelial lineage, Airway      │
  └────────┬───────────────────────────┘
           │
           ▼
  ┌───────────────────────────────────┐
  │  Xenium transcript data           │  Molecular validation:
  │  (local pilot data + RDS)         │  Are KRT5, KRT14 actually
  │                                   │  elevated at those same
  │                                   │  coordinates?
  └───────────────────────────────────┘
```

### The three things you're doing:

**1. Training:** Use the GeoJSON annotations + H&E images to teach an AI model what different tissue features look like. The pathologist drew 712 polygons across 25 feature types — that's your supervised training signal.

**2. Validating visually:** See if the AI's predictions match where the pathologist drew polygons. This tests accuracy.

**3. Validating molecularly (next):** Check if AI-detected metaplasia regions actually have metaplasia gene markers (KRT5, KRT14 high; FOXJ1 low) in the Xenium spatial data. The focused IPF pilot transcript files and complete BPD sample-level transcript files are now local; the remaining work is coordinate-level overlay and, for BPD, validated Xenium-to-H&E registration.

---

## Quick Reference Card

| Concept | In plain English |
|---|---|
| GEO | Public database where scientists share their data |
| GSE250346 | The IPF (adult lung fibrosis) study |
| GSE297945 | The BPD (premature infant lung injury) study |
| TMA | Many patients' tissue punched into one slide |
| H&E | The standard tissue stain — purple nuclei, pink everything else |
| SVS/TIFF | Digital microscopy image format (think: very high-res photo) |
| Xenium | Technology that detects where specific genes are active in tissue |
| GeoJSON | File format for polygon shapes with coordinates |
| Pathologist annotations | Expert-drawn polygon regions labeling tissue types |
| `cells_partitioned_by_annotation.csv` | The master file linking every cell to its annotation, position, type, and niche |
| CNiche (C1-C11) | Cell-based neighborhood — groups of similar nearby cells |
| TNiche (T1-T11) | Transcript-based neighborhood — groups of similar gene activity |
