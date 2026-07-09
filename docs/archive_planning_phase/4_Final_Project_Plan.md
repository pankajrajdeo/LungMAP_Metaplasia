# LungMAP Metaplasia — Final Project Plan

> **Date:** April 14, 2026
> **Next milestone:** April 26, 2026 (LungMAP Group 1 meeting)
> **Author:** Pankaj Rajdeo (CCHMC)

---

## What This Project Actually Is

Use paired H&E histology and Xenium spatial transcriptomics from the Banovich lab to build a computational pipeline that:
1. **Finds** histological features of interest (airway remodeling, squamous metaplasia) in H&E images using pathology foundation models
2. **Validates** those detections with spatial gene expression from the same tissue
3. **Characterizes** the molecular niche around detected regions

Squamous metaplasia is the lead use case, but the framework applies to any histological feature with a spatial molecular signature. If metaplasia is sparse in the available data, broaden to airway remodeling / epithelial remodeling states.

---

## Available Assets

### Data

| Dataset | GEO | Disease | Samples | Technology | Key Supplementary Files |
|---------|-----|---------|---------|------------|------------------------|
| IPF (adult) | GSE250346 | Pulmonary Fibrosis | 35 lungs | Xenium + H&E | `HE_annotations.tar.gz`, 5 TMA `.svs` images, Seurat `.rds` with niches |
| BPD (neonatal) | GSE297945 | Bronchopulmonary Dysplasia | 17 infant lungs | Xenium + H&E | 2 TMA `.svs` images, `lasso_files.tar.gz` (sample boundaries, NOT pathology annotations), Seurat `.rds` with CNiches + TNiches |

### On the cluster

BPD Xenium data is at `/data/salomonis2/LabFiles/Shunya_Asanuma/Spatial/GSE297945_BPD_Xenium`

### What the annotations probably are

| File | Likely Contents | Status |
|------|----------------|--------|
| `GSE250346_HE_annotations.tar.gz` | Pathologist-drawn region markups on IPF H&E images. Could be tissue-type labels (airway, alveolar, fibrotic) or more specific. **Must inspect.** | Need to download and audit |
| `GSE297945_lasso_files.tar.gz` | Xenium Explorer lasso selections used to separate overlapping TMA cores. Almost certainly NOT pathology annotations. | Low priority |
| BPD DX scores | Pathologist-assigned disease severity (0–3) per sample/ROI — per-sample scoring, not spatial region annotation | Available in paper metadata |
| CNiches / TNiches (both datasets) | Computationally defined cellular/transcript neighborhoods from published analyses | Available in Seurat `.rds` objects |

> [!IMPORTANT]
> **The annotations are the critical unknown.** Everything downstream depends on what `HE_annotations.tar.gz` actually contains. Audit this first before committing to any model architecture or training strategy.

---

## The Three Aims — Your Computational Role

### Aim 1: Find and Map Histological Features

**What you do:**
- Run pathology foundation models (CONCH, UNI, Virchow2) on Banovich H&E TMA images
- Use available annotations as supervised targets where possible
- Cross-validate AI detections against Xenium spatial markers (KRT5/KRT14 up in metaplasia, FOXJ1/MUC5AC down)
- Generate spatial heatmaps and overlay figures

**Foundation models are the encoder, not the contribution.** The contribution is the paired H&E → spatial validation loop.

**Annotation-dependent strategy:**

| If annotations contain... | Then do... |
|--------------------------|-----------|
| Tissue-type labels (airway, alveolar, fibrotic, vascular) | Train a region classifier on foundation model embeddings. Within "airway" regions, use zero-shot CONCH + Xenium markers to identify metaplasia sub-regions. |
| Metaplasia-specific labels | Train directly for metaplasia detection. Compare zero-shot vs. fine-tuned performance. |
| Only sample boundaries | Fall back to zero-shot CONCH with metaplasia-specific prompts + Xenium marker cross-validation. |

### Aim 2: Molecular Niche Characterization (team effort)

**What you contribute:**
- For AI-detected regions from Aim 1, pull corresponding Xenium data
- Use published CNiches/TNiches as context — what niche types co-localize with detected features?
- Cell-type composition analysis using Cell2Location (if needed; Xenium's subcellular resolution may make deconvolution less necessary)
- CellChat/NicheNet for ligand-receptor analysis around metaplastic regions

**Depends on:** Aim 1 producing validated region detections. Also depends on team input for biological interpretation.

### Aim 3A: Computational Validation (your job)

**What you do:**
- Take the molecular signature from Aim 2 and train a classifier to predict metaplasia/remodeling in held-out samples
- Consider multi-modal features: H&E embeddings + gene expression + cell-type composition
- Upgrade from the proposed Random Forest to at minimum XGBoost; ideally a small MLP or GNN that captures spatial context
- Target: AUC > 0.85 on held-out data

**Depends on:** Aims 1 and 2 producing enough labeled examples.

### Aim 3B: Wet Lab Validation (not your job)

Penn/MGH team handles functional testing in ALI cultures. You provide them with the pathway predictions to test.

---

## Immediate Action Plan (April 14–26)

### Phase 1: Audit (Days 1–2)

- [ ] **Download `GSE250346_HE_annotations.tar.gz`** from GEO and inspect contents
  - What format? (GeoJSON, CSV, QuPath project, Xenium Explorer ROI?)
  - What do they label? (tissue types? specific features? just boundaries?)
  - How many samples are annotated?
- [ ] **Message Shunya** with these questions:
  > 1. For the BPD data at `/data/salomonis2/.../GSE297945_BPD_Xenium`: which files contain the pathologist/author coordinate annotations of segmented tissue regions?
  > 2. What do the annotations label exactly? (tissue type? disease severity regions? specific features like metaplasia?)
  > 3. What format are they in? (GeoJSON, CSV with x/y coords, Xenium Explorer ROI exports, Seurat metadata columns?)
  > 4. For GSE250346 (IPF) — do you know what the `HE_annotations.tar.gz` contains?
- [ ] **Access the BPD data on the cluster** — list directory contents, identify file structure
- [ ] **Clone Banovich lab repos:**
  - `github.com/Banovich-Lab/Spatial_PF` (IPF analysis code)
  - `github.com/Banovich-Lab/A-spatial-transcriptomic-atlas-of-acute-neonatal-lung-injury` (BPD analysis code)

### Phase 2: Pipeline on Real Data (Days 3–5)

- [ ] **Swap Path2Mech demo data** — replace adenocarcinoma sample with IPF TMA `.svs` images
- [ ] **Update prompts** to metaplasia and airway-relevant terms:
  - "squamous metaplasia"
  - "keratinizing squamous epithelium"
  - "normal pseudostratified columnar epithelium"
  - "basal cell hyperplasia"
  - "airway with loss of cilia"
  - "fibrotic remodeling"
  - "normal alveolar tissue"
- [ ] **Run CONCH zero-shot** on real H&E tiles, generate heatmaps
- [ ] **If annotations are available by now:** compare CONCH predictions against annotations. Compute agreement metrics.

### Phase 3: Spatial Cross-Validation (Days 6–8)

- [ ] **Load Xenium data** for the same TMA samples
- [ ] **At CONCH-flagged coordinates**, pull gene expression:
  - Squamous markers (should be HIGH in metaplasia): KRT5, KRT14, KRT6A, TP63
  - Normal airway markers (should be LOW in metaplasia): FOXJ1, MUC5AC, SCGB1A1
- [ ] **Compute spatial correlation** — Spearman between CONCH similarity scores and marker expression
- [ ] **Overlay figures** — CONCH heatmap + Xenium marker expression on the same spatial coordinates
- [ ] **Check against published niches** — do CONCH-flagged regions correspond to specific CNiches/TNiches?

### Phase 4: Presentation (Days 9–12)

- [ ] Build 5–6 slides:
  1. Updated pipeline running on real Banovich H&E data
  2. CONCH zero-shot heatmaps on IPF tissue
  3. Spatial cross-validation results (marker expression at flagged regions)
  4. Agreement with annotations (if available) or with niche labels
  5. Next steps and what you need from the team
- [ ] **Email team before meeting** — share preliminary results and ask for their progress

---

## Paper Framing

### Not this (too narrow):
> "Benchmarking pathology foundation models for squamous metaplasia detection"

### This (correct scope):
> "Annotation-driven computational pathology on paired H&E and spatial transcriptomics reveals histological remodeling states in chronic lung disease"

### Key elements that make it publishable:
1. **Paired modality validation** — H&E predictions validated by spatial transcriptomics from the same tissue section (almost nobody does this rigorously)
2. **Annotation-supervised** — trained on real pathologist markups, not just zero-shot guessing
3. **Two disease cohorts** — adult IPF + neonatal BPD shows generalizability across age and disease
4. **Biological findings** — which niches/cell types/pathways associate with detected remodeling states
5. **Squamous metaplasia as flagship** — the specific use case, but the method extends to other remodeling phenotypes (bronchiolization, mucous metaplasia, honeycombing)

### If metaplasia turns out to be sparse:
Per your own slide 4's contingency plan: broaden the target to "airway epithelial remodeling" and treat metaplasia as one sub-type when present. The computational framework doesn't change — only the biological scope of the label set.

---

## Things NOT to do right now

| Skip | Why |
|------|-----|
| Knowledge graph construction | Doesn't produce biological results; team's domain experts already know the pathways |
| SAM segmentation | Premature optimization — heatmap-based ROIs are sufficient for the pilot |
| Full Aim 2 niche analysis | Needs Aim 1 results and team coordination |
| Aim 3A classifier | Needs Aim 2 molecular signatures |
| TACCO / CellTrek | Redundant with Cell2Location |
| Fine-tuning foundation models | Only after you know what labels you have |

---

## Decision Points

```
  START
    │
    ▼
  Audit HE_annotations.tar.gz
    │
    ├── Contains tissue-type region labels?
    │     → Train region classifier + zero-shot within airway regions
    │
    ├── Contains metaplasia-specific labels?
    │     → Train metaplasia detector directly
    │     → Compare zero-shot vs. supervised performance
    │
    └── Contains only boundaries / nothing useful?
          → Zero-shot CONCH + Xenium cross-validation only
          → Still a valid result: "can CONCH + spatial markers
             identify metaplasia without explicit supervision?"
```

All three paths produce presentable results for April 26.

---

## Summary

| Question | Answer |
|----------|--------|
| Is this project worth pursuing? | Yes — sits at intersection of spatial transcriptomics, computational pathology, and lung disease. Genuine unmet need. |
| Can CONCH be used zero-shot? | As a first-pass screen, yes. For final results, use annotations where available. |
| What data do you have? | GSE250346 (IPF, 35 lungs, H&E + Xenium + annotations) + GSE297945 (BPD, 17 lungs, H&E + Xenium + niches). Both public. |
| What's the first thing to do? | Download and audit `HE_annotations.tar.gz`. Message Shunya. |
| What to show April 26? | CONCH on real H&E → spatial cross-validation with Xenium markers → agreement with annotations/niches |
| Knowledge graph? | No. Not now. |
| Is the project too narrow? | Not if framed correctly. Metaplasia is the use case; the framework is general. |
