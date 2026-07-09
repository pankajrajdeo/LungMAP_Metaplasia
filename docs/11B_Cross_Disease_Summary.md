# Cross-Disease Full-Tissue Inference: Comprehensive Audit (IPF & BPD)

This document is a comprehensive condensation of the full-tissue inference results for both the **Adult IPF (GSE250346)** and **Neonatal BPD (GSE297945)** cohorts. By analyzing the same three foundation models (GenBio-PathFM, H-optimus-1, Virchow2) across both domains, we quantify both in-domain performance (IPF) and the precise nature of cross-domain transferability (BPD).

---

## 1. The Methodological Intuition: The Concordance Filter

Pathology is fundamentally subjective. To nominate *novel candidate* regions of biological interest without relying on a single model, we deployed an ensemble of three foundation models (GenBio-PathFM, H-optimus-1, Virchow2) across 14,344 full-tissue tiles.

The intuition is simple: if one model calls a region "Airway Epithelial Remodeling" (AER) outside annotated areas, it might be a model-specific error. **If all three foundation models independently agree that an unannotated region looks like AER, it becomes a high-priority biological candidate for pathologist review and Xenium validation.**

### ASCII Conceptual Diagram: The AI Triage Workflow

```text
       Pathology H&E Slide
               │
        [Tile Extraction]
               │
      ┌────────┼────────┐
      ▼        ▼        ▼
[GenBioFM] [H-Optimus] [Virchow2]
      │        │        │
      ▼        ▼        ▼
    (AER)    (AER)    (AER)   <--- 3/3 Concordance = High-Priority Candidate
      │        │        │
      ▼        ▼        ▼
    (FR)      (PA)     (FR)   <--- Discordance = Uncertainty / Model Artifact
```

---

## 2. Dataset & Embedding Overview

| Metric | IPF (In-Domain) | BPD (Cross-Domain) |
|---|---|---|
| **Source Tissue** | Adult spatial transcriptomic atlas | Neonatal spatial transcriptomic atlas |
| **Disease Scope** | Idiopathic Pulmonary Fibrosis | Bronchopulmonary Dysplasia (16-40wks GA) |
| **Format** | GEO hosts `.ndpi`/`.svs` TMAs; **supervised tiling uses per-sample registered H&E TIFFs** → `outputs/IPF_GSE250346/training/tiles/` | Whole TMA slides (15+ cores per slide) |
| **Total Tiles Output** | 8,879 tiles (across 42 donors) | 5,465 tiles (across 2 sequential slides) |
| **Embedding Integrity**| ✅ 3 models × 42 donors (all shape matched) | ✅ 3 models × 2 slides (per-slide chunk-verified; combined row-matched) |

---

## 3. Tile-Level Classification (Per-Model)

The 4-class taxonomy was trained on adult IPF tissue (Fibrotic Remodeling = FR, Airway Epithelial Remodeling = AER, Preserved Alveoli = PA, Normal Airway = NA). 

### Class Distribution (Argmax)

| Class | IPF Breakdown (GenBio / Hopt / Vir2) | BPD Breakdown (GenBio / Hopt / Vir2) | Cross-Cohort Shift |
|---|---|---|---|
| **PA** | 39.7% / 42.2% / 40.0% | 51.5% / 67.0% / 71.5% | PA dominates BPD (developing alveolar architecture) |
| **FR** | 41.0% / 43.6% / 44.3% | 26.9% / 26.5% / 15.8% | Decreased in BPD, but still present |
| **AER** | 15.5% / 9.7% / 12.0% | 21.2% / 6.3% / 12.2% | Highest cross-model instability in BPD |
| **NA** | 3.9% / 4.5% / 3.8% | 0.3% / 0.2% / 0.4% | Rare in both, especially neonatal TMA cores |

> **Takeaway:** At the single-model level, all classes appear present in both diseases. However, looking only at per-model argmax hides the domain shift because individual models will "force" classifications even on completely foreign tissue structures.

---

## 4. Cross-Model Concordance & Domain Shift

Concordance (3/3 models agreeing) reduces model-specific calls and highlights the most stable cross-cohort morphological signals.

### The Concordance Drop-Off Quantified

| Metric | IPF (In-Domain) | BPD (Cross-Domain) | Shift |
|---|---|---|---|
| **Total Tiles** | 8,879 | 5,465 | - |
| **Assigned to PDL** | N/A (per-donor TIFFs) | 3,808 (69.7%) | 14 PDLs |
| **Unanimous Agreement (3/3)**| **6,914 (77.9%)** | **2,095 (55.0%)** | ⬇️ -22.9% |
| **Majority Vote (≥2/3)** | 8,691 (97.9%) | 3,644 (95.7%) | ⬇️ -2.2% |
| **No Agreement (1/1/1)** | 188 (2.1%) | 164 (4.3%) | ⬆️ +2.2% |

### ASCII Matrix: The Domain Shift Biological Transferability

Why does Concordance drop by nearly 24% in BPD? Because BPD is an *arrested development* disease (simplified alveoli, halted septation), while IPF is an *active destruction and aberrant repair* disease. The concepts do not map 1:1.

```text
CONCEPT          IPF (Adult)                  BPD (Infant)            TRANSFER?
───────          ───────────                  ────────────            ─────────
Preserved        Mature Alveoli               Saccular/Alveolar          Yes ✅
Alveoli (PA)     (Thin septa)                 (Developing septa)      (Shared Architecture)

Fibrotic         Fibroblastic foci,           Interstitial thickening,   Partial ⚠️
Remod. (FR)      Dense collagen scar          Smooth muscle hypertrophy  (Shared β-catenin)

Airway Epithel.  KRT5-/KRT17+ Squamous        Immature SOX9+ AT2 cells,  No ❌
Remod. (AER)     metaplasia, Honeycombing     Arrested septation         (Different Biology)
```

### High-Confidence Candidate Selection (Mean Prob >= 0.70)

The starkest evidence of domain shift emerges when strict confidence thresholds are applied:

1. **IPF candidate set:** 234 concordant *novel* AER tiles were identified. **30** of these are high-confidence (>=0.70). These are prime Xenium validation targets, not confirmed discoveries.
2. **BPD candidate set:** Molecular enrichment is SCRAMBLED in neonatal tissue. KRT5 (2.39×) and KRT17 (1.99×) peak in **PA** tiles, not AER. Only MMP7 (2.20×) is correctly enriched in AER. FR markers (COL1A1: 0.90×, POSTN: 1.01×) are flat in FR tiles. Only 2/8 key markers peak in their expected class.

> **UPDATE (April 27, 2026): BPD FR hypothesis resolved.** Post-registration molecular validation revealed that the FR concept in BPD detects **developmental maturity, NOT fibrosis**. FR% correlates with gestational age (r=+0.760, p=0.017) and inversely with disease severity (r=−0.729, p=0.026). FR markers (COL1A1, POSTN) are NOT enriched in neonatal FR tiles, while the adult BPD explant (PDL017, age 30) correctly shows 84.8% FR. The classifier learned adult fibrosis morphology so specifically that it detects mature neonatal mesenchyme (morphologically similar) without the molecular signature of real fibrosis.

---

## 5. Deep-Dive Analytics

### 5.1 Shared Latent Space UMAP

We embedded all **8,879 IPF** full-tissue tiles and **5,465 BPD** whole-TMA tiles into unified UMAP spaces for each model, then built a balanced three-model ensemble UMAP from standardized PCA features.

![Shared IPF/BPD UMAP spaces by cohort](../outputs/cross_disease_umap/shared_latent_space/figures/shared_umap_overview_by_cohort.png)

| Space | UMAP Cohort Centroid Distance | Key Readout |
|---|---:|---|
| GenBio-PathFM | 12.483 | IPF and BPD separate despite partial local overlap |
| H-optimus-1 | 13.924 | Strongest cohort separation |
| Virchow2 | 12.789 | Strong cohort separation with BPD shifted into a distinct manifold |
| Three-model ensemble | 13.144 | Consensus embedding confirms domain shift across models |

The important result is visual and geometric: BPD tiles do not simply land on top of adult IPF tiles, even when assigned the same broad classifier labels. In the ensemble UMAP, same-label IPF-vs-BPD centroid distances remain large for PA (13.010), FR (13.438), and AER (13.089), supporting the interpretation that the model labels represent **IPF-like morphology under domain shift**, not identical biology.

Generated files:
- `outputs/cross_disease_umap/shared_latent_space/three_model_ensemble_shared_umap_coordinates.csv`
- `outputs/cross_disease_umap/shared_latent_space/domain_shift_metrics.csv`
- `outputs/cross_disease_umap/shared_latent_space/figures/`

### 5.2 Entropy Analysis (The Thermodynamics of Uncertainty)
Entropy measures the algorithmic uncertainty across all classes. Lower entropy equals higher confidence.

| State | IPF Entropy | BPD Entropy |
|---|---|---|
| **Concordant (Agree)** | 0.942 bits | **1.130 bits** |
| **Discordant (Disagree)**| 1.417 bits | 1.421 bits |
| **Uncertainty Gap** | 0.475 bits | 0.291 bits |

*   **Core Intuition:** Even when all 3 models mathematically "agree" on a BPD tissue tile, their combined entropy (1.130) is substantially higher than when they agree on an IPF tile (0.942). The agreement is therefore less confident in BPD, consistent with out-of-domain tissue architecture.

### 5.3 Cross-Model Confusion
*   **IPF Framework:** When models disagree in IPF, the most frequent confusion is between PA and FR, representing the gray transitional zones of early fibrosis.
*   **BPD Out-of-Domain Confusion:** GenBio calls more AER than the other models (1,160 tiles), and H-optimus-1/Virchow2 often vote these regions down as PA or FR. This highlights model-specific sensitivity to immature neonatal epithelial structures that can superficially resemble adult remodeled epithelium.

---

## 6. Literature Validation (Cross-Referencing)

We cross-referenced these computational findings with the original *Nature Genetics* and spatial transcriptomics companion papers.

### IPF (Vannan et al. 2025 - Adult)
The paper discovered that KRT5−/KRT17+ "aberrant basaloid" cells physically *detach* from the basement membrane over active fibrotic fronts. This broadly aligns with our algorithm's AER class ("Airway Epithelial Remodeling"). 

The paper ranked airspaces sequentially into a "Pseudotime": (1) Healthy alveolar loss → (2) Transitional epithelium → (3) Stable Fibrosis. This broadly aligns with our classifier's progression:

### ASCII Diagram: The IPF Remodeling Pseudotime

```text
[Healthy Alveoli] ────► [Transitional Epithelium] ────► [End-Stage Fibrosis]
(Classifier: PA)          (Classifier: AER)             (Classifier: FR)
       │                         │                             │
  Low Entropy               Highest Entropy               Low Entropy
 (Biologically             (Active Disease State,        (Dead, Scarred Tissue)
  Stable)                   Highly Heterogeneous)
```

### BPD (Mallapragada et al. 2025 - Infant)
*   **Why AER Weakens:** The infant lung paper maps 11 spatial niches but does not describe an IPF-like transitional epithelial/detachment niche characterized by KRT5−/KRT17+ aberrant basaloid cells and activated fibrotic fibroblasts. This is consistent with why the three foundation models found zero high-confidence concordant AER in BPD.
*   **Why FR May Transfer Partially:** Both the IPF and BPD literature note **Wnt/beta-catenin activation** and interstitial remodeling. Our 115 high-confidence FR tiles in BPD were the natural candidates for adult-like fibrosis — **§7 shows BPD FR was molecularly reinterpreted** (mature septa vs fibrosis; DX and marker panels already run). Cross-cohort “shared fibrosis morphology” now applies most clearly where neonatal tissue is genuinely remodeling (e.g. adult explant controls); IPF FR ↔ adult fibrosis biology remains the literature-aligned framing for the **adult** cohort.

---

## 7. Execution Master Blueprint & Hypotheses

The deep dive mandates the following downstream execution with **Xenium Spatial Transcriptomics**:

### IPF Xenium Targets
1.  **Validate Novel AER Candidates:** Overlay Xenium data onto the **30 high-confidence novel AER tiles** (especially the 29-tile contiguous TILD113LA cluster). Because TMA5 boundary contamination cannot be ruled out from H&E alone, this step must also confirm donor ownership using transcript/cell density in the same registered coordinate frame. The validation target is enrichment for `KRT5`, `KRT17`, and `MMP7`.
2.  **Verify PA "Hidden Disease":** Test if our concordant PA tiles lack the normal alveolar molecular signatures, validating the paper's thesis that morphology trails molecular changes.

### BPD Xenium Targets — RESULTS (April 27, 2026)

1.  ✅ **FR Pathway Validated (Inverted):** FR markers (COL1A1: 0.8×, POSTN: 1.1×) are NOT enriched in neonatal FR tiles. Instead, FR% correlates with **gestational age** (r=+0.760, p=0.017), not fibrotic remodeling. The classifier detects mature neonatal septa, not fibrosis. PDL017 (adult BPD explant, 84.8% FR) confirms the classifier works on genuinely fibrotic tissue.
2.  ✅ **DX Score Correlation Completed:** FR% vs DX = r=−0.729, p=0.026 (**inverted** — healthiest babies have highest FR because they have the most mature septa). PA% vs DX = r=+0.762, p=0.017 (sickest preterm babies have simplified alveoli that the classifier labels PA).
3.  ⏳ **Cross-disease UMAP by PDL:** Not yet generated. Could color BPD UMAP tiles by individual PDL to see whether developmental stage creates internal BPD sub-clusters.
4.  ❌ **CTNNB1 pathway overlay:** Not tested (CTNNB1 may not be in the 27-gene validation panel used for BPD enrichment).

**Figures:** Section 5.1 embeds `../outputs/cross_disease_umap/...` PNGs; generate them with `src/cross_disease_umap.py` if previews are missing in the repo checkout.

---

**See also:** [Documentation index](README.md) · [9_Complete_Project_Story.md](9_Complete_Project_Story.md) · [10_UMAP_Biological_Intuition.md](10_UMAP_Biological_Intuition.md) · [12_BPD_Complete_Explainer.md](12_BPD_Complete_Explainer.md)
