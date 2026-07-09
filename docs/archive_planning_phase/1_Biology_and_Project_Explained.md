# LungMAP Metaplasia Project — First-Principles Explanation

> **Archived planning doc:** Image paths below reference `images/*.png` relative to this folder; those assets are not shipped in this repository — figures may show as broken unless you restore PNGs under `docs/archive_planning_phase/images/`. Current modular output layout is defined in [`../../AGENTS.md`](../../AGENTS.md).

> **For:** Pankaj Rajdeo (CCHMC) — the computational/AI person on the team
> **Project:** "Pulmonary Squamous Metaplasia: From Pathology to Mechanism" (LungMAP3 Group 1)

---

## Table of Contents
1. [The Biology — From Scratch](#1-the-biology--from-scratch)
2. [What is Squamous Metaplasia?](#2-what-is-squamous-metaplasia)
3. [What is LungMAP and Why Does This Matter?](#3-what-is-lungmap-and-why-does-this-matter)
4. [The Three Aims — Broken Down Simply](#4-the-three-aims--broken-down-simply)
5. [The Data You're Working With](#5-the-data-youre-working-with)
6. [The Computational Methods — What Each Tool Does](#6-the-computational-methods--what-each-tool-does)
7. [Your Mid-Progress Status](#7-your-mid-progress-status)
8. [Assessment of Your Path2Mech Prototype](#8-assessment-of-your-path2mech-prototype)
9. [Is the Proposed Approach Sound? Honest Evaluation](#9-is-the-proposed-approach-sound-honest-evaluation)
10. [What You Can Do Independently — Action Plan](#10-what-you-can-do-independently--action-plan)

---

## 1. The Biology — From Scratch

### 1.1 What Does a Lung Look Like Inside?

Think of your lung as an **upside-down tree**:

```
         Trachea (trunk)
            |
      ┌─────┴─────┐
   Bronchi    Bronchi        ← Big branches
      |          |
   Bronchioles  Bronchioles  ← Smaller branches
      |          |
   ┌──┴──┐   ┌──┴──┐
   Alveoli  Alveoli          ← Tiny air sacs (grapes at the end)
```

![The human lung airway system shown as an inverted tree — trachea trunk branching into bronchi, bronchioles, and ending in alveolar clusters](images/lung_branching_tree_1776121586934.png)

- **Airways** = the pipes (trachea → bronchi → bronchioles) that carry air in and out
- **Alveoli** = hundreds of millions of tiny balloon-like sacs where oxygen actually enters your blood

### 1.2 What Are These Airways Lined With?

The inside of your airways is lined with a special layer of cells called the **epithelium**. Think of it as the wallpaper inside the pipes. Normal healthy airway epithelium is **pseudostratified columnar**:

```
  Normal Airway Epithelium (cross-section)
  ──────────────────────────────────
  ~~~~ ~~~~ ~~~~ ~~~~             ← Cilia (tiny hairs that sweep mucus upward)
  ┌──┐ ┌──┐ ┌──┐ ┌──┐           ← Columnar cells (tall, column-shaped)
  │  │ │  │ │  │ │  │               Some are "goblet cells" that make mucus
  │  │ │● │ │  │ │● │
  └──┘ └──┘ └──┘ └──┘
  ════ ════ ════ ════             ← Basal cells (stem cells sitting at the bottom)
  ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓             ← Basement membrane (the foundation)
```

![3D cross-section of normal pseudostratified columnar airway epithelium showing cilia, mucus layer, goblet cells, columnar cells, basal stem cells, and basement membrane with the mucociliary escalator concept](images/normal_epithelium_1776121597673.png)

Key cell types:
- **Columnar cells** — tall cells that do the work (some have cilia that beat like tiny oars to push mucus and debris out)
- **Goblet cells** — make mucus to trap dust, bacteria, etc.
- **Basal cells** — the **stem cells** sitting at the base; they regenerate the epithelium when it's damaged

This system is your lung's **self-cleaning escalator**: goblet cells make mucus, cilia sweep it upward, and you cough it out. This is called the **mucociliary escalator**.

### 1.3 The Three Neighborhoods Around Airways

Airways don't exist alone. They sit in a **neighborhood** (called a "niche") with three compartments:

```
  ┌─────────────────────────────────────────┐
  │               AIRWAY NICHE              │
  │                                         │
  │  ┌─────────────┐                        │
  │  │  EPITHELIUM  │  ← The "wallpaper"    │
  │  │  (the cells  │    lining the airway   │
  │  │   inside)    │                        │
  │  └──────┬───────┘                        │
  │         │                                │
  │  ┌──────┴───────┐                        │
  │  │ MESENCHYME   │  ← The "scaffolding"   │
  │  │ (fibroblasts,│    structural support  │
  │  │  smooth      │    cells, blood        │
  │  │  muscle)     │    vessels             │
  │  └──────┬───────┘                        │
  │         │                                │
  │  ┌──────┴───────┐                        │
  │  │   IMMUNE     │  ← The "security      │
  │  │   CELLS      │    guards"             │
  │  │ (macrophages,│    patrolling for      │
  │  │  T-cells)    │    threats             │
  │  └─────────────┘                        │
  └─────────────────────────────────────────┘
```

Here's how this actually looks in human anatomy — a cross-section through a bronchus:

![Anatomical cross-section of a human airway (bronchus) showing the three compartments: epithelium lining the inner lumen with cilia and goblet cells, mesenchyme layer with smooth muscle, fibroblasts, collagen fibers, and blood vessels, and immune cells (macrophages, T-cells, dendritic cells) patrolling the outer zone](images/airway_niche_anatomy_1776120700345.png)

Reading from inside-out:
- **Center (white):** The airway lumen — the open tube where air flows
- **Inner ring (purple/pink):** The **epithelium** — tall columnar cells with cilia on top, goblet cells producing mucus, and basal stem cells sitting on the basement membrane
- **Middle ring (beige/tan):** The **mesenchyme** — smooth muscle wrapping the airway, fibroblasts providing structure, collagen fibers, and blood vessels carrying nutrients
- **Outer zone (green/teal cells):** **Immune cells** — macrophages, T-cells, and dendritic cells scattered throughout, surveilling for threats

> [!IMPORTANT]
> This **three-compartment niche** (epithelium + mesenchyme + immune) is central to the entire project. The hypothesis is that metaplasia isn't just the epithelium going wrong — it's a **coordinated failure across all three compartments**.

---

## 2. What is Squamous Metaplasia?

### 2.1 The Simple Analogy

Imagine a building where the inside walls are covered with **smooth tiles** (normal columnar epithelium). Now imagine the building keeps getting damaged — fires, floods, chemical spills (in the lung: smoking, infections, chronic disease).

Eventually, the building's repair system says: *"I'm tired of replacing these delicate tiles. I'm going to put in rough, tough concrete instead."*

That **replacement of delicate specialized tiles with tough, flat armor** is **squamous metaplasia**.

### 2.2 What Actually Happens at the Cell Level

```
  NORMAL                           METAPLASIA
  ──────                           ──────────

  ~~~~ ~~~~ ~~~~                   
  ┌──┐ ┌──┐ ┌──┐                  ═══════════════  ← Flat, stacked
  │  │ │  │ │  │  Tall             ═══════════════    squamous cells
  │  │ │● │ │  │  columnar         ═══════════════    (like skin cells)
  └──┘ └──┘ └──┘  cells            ═══════════════
  ════ ════ ════                   ═══════════════
  ▓▓▓▓▓▓▓▓▓▓▓▓▓                   ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓

  ✓ Cilia present                  ✗ No cilia
  ✓ Mucus production               ✗ No mucus
  ✓ Self-cleaning works            ✗ Self-cleaning BROKEN
  ✓ Thin, allows O₂ exchange       ✗ Thick, blocks gas exchange
```

![Side-by-side comparison of normal airway epithelium (left, green, with cilia and mucus) versus squamous metaplasia (right, orange/red, flat stacked keratin-producing cells) — chronic injury drives the transformation](images/normal_vs_metaplasia_1776121610692.png)

**"Squamous"** means flat and scale-like (think: fish scales). The tall, functional airway cells are replaced by flat, stacked cells that look like skin. They even produce **keratin** — the same protein that makes your skin tough and your fingernails hard.

### 2.3 Why Does This Matter?

Squamous metaplasia is found across **many different chronic lung diseases**:

| Disease | Abbreviation | Who Gets It |
|---------|-------------|-------------|
| Chronic Obstructive Pulmonary Disease | COPD | Adults (often smokers) |
| Idiopathic Pulmonary Fibrosis | IPF | Adults (lung scarring) |
| Bronchopulmonary Dysplasia | BPD | Premature infants |
| Cystic Fibrosis | CF | Genetic condition |
| Trisomy 21 Lung | T21 | Down syndrome |

> [!NOTE]
> **The key insight:** Squamous metaplasia appears across ALL these diseases — in both children and adults, smokers and non-smokers. This means it's probably a **fundamental, shared repair response** of the lung to injury, not just a random side effect of one disease.

### 2.4 Why Don't We Already Understand It?

Historically, pathologists have seen squamous metaplasia for over a century and basically said *"meh, it's a nonspecific response to injury."* Nobody deeply studied:
- What **molecular signals** cause the switch from normal → squamous
- What the **spatial organization** looks like (what neighboring cells are doing)
- Whether it can be **reversed** (turned back to normal)
- Whether it's a **precursor to lung cancer** (squamous cell carcinoma)

This project aims to finally answer these questions.

---

## 3. What is LungMAP and Why Does This Matter?

### 3.1 The LungMAP Consortium

**LungMAP** (Lung Molecular Atlas Program) is a big NIH-funded consortium where multiple research institutions collaborate to create a comprehensive molecular atlas of the human lung. They are now in their **third phase (LungMAP3)**.

What makes LungMAP3 special: they have amassed an enormous collection of:
- Lung tissue samples from healthy and diseased donors (pediatric and adult)
- **H&E stained slides** (the standard pathology staining — Hematoxylin & Eosin — that gives you the classic purple-and-pink tissue images)
- **Xenium spatial transcriptomics** data from the same tissue sections

### 3.2 What is Spatial Transcriptomics? (Xenium)

This is key to understanding the project. Let me build up to it:

**Step 1: What is a gene?**
A gene is a stretch of DNA that encodes instructions for making a protein. Humans have ~20,000 genes.

**Step 2: What is gene expression?**
Not all genes are "on" in every cell. A muscle cell has different genes turned on than a skin cell. When a gene is "on," it produces an RNA molecule (transcript). **Gene expression = which genes are active and how strongly.**

**Step 3: What is transcriptomics?**
Measuring all the RNA transcripts in a cell to get its complete gene expression profile. This tells you what the cell is doing.

**Step 4: What is SPATIAL transcriptomics?**
Normal single-cell RNA-seq grinds up the tissue into a soup of individual cells — you know what each cell is expressing, but you **lose where it was in the tissue**. Spatial transcriptomics keeps the tissue intact and measures gene expression **in situ** (in place).

```
  Traditional RNA-seq              Spatial Transcriptomics (Xenium)
  ─────────────────                ──────────────────────────────────

  Tissue → 🔪 → 💧               Tissue stays INTACT on slide
  (grind it up)   (soup of cells)
                                   📍Gene A expressed HERE
  You know WHAT each cell          📍Gene B expressed HERE
  expresses, but NOT WHERE.        📍Gene C expressed THERE

                                   You know WHAT AND WHERE
                                   at subcellular resolution!
```

![Infographic comparing Traditional RNA-seq (tissue ground up, location lost) vs Spatial Transcriptomics Xenium (tissue stays intact, location preserved) — spatial gives you WHAT + WHERE](images/spatial_transcriptomics_concept_1776121643415.png)

**Xenium** (by 10x Genomics) is the specific platform used. It measures hundreds of genes while preserving the exact tissue architecture. You get a map of where every gene is expressed, overlaid on the actual tissue image.

### 3.3 What is an H&E Slide?

An **H&E** (Hematoxylin and Eosin) stain is the oldest and most standard way pathologists look at tissue:
- **Hematoxylin** stains cell nuclei **purple/blue**
- **Eosin** stains cytoplasm and proteins **pink**

A trained pathologist can look at an H&E slide and visually identify metaplasia, tumors, inflammation, etc. — it's like reading a map by eye.

### 3.4 The Magic of Having BOTH

This project has **paired** H&E and Xenium data from the **same tissue sections**:

```
  SAME TISSUE SECTION
  ┌─────────────────────────────────────┐
  │                                     │
  │   H&E Image        Xenium Data      │
  │   ┌──────────┐     ┌──────────┐     │
  │   │ Visual   │     │ Gene     │     │
  │   │ morphology│ ←→ │ expression│    │
  │   │ (what it │     │ (what    │     │
  │   │  LOOKS   │     │  genes   │     │
  │   │  like)   │     │  are ON) │     │
  │   └──────────┘     └──────────┘     │
  │                                     │
  │   "I can SEE it"   "I can MEASURE   │
  │                     what's happening │
  │                     molecularly"     │
  └─────────────────────────────────────┘
```

![Paired H&E and Xenium spatial transcriptomics data from the same tissue section — H&E shows visual morphology, Xenium shows gene expression, spatially co-registered so a pathologist can point to a spot and read its molecular signature](images/paired_he_xenium_1776121653636.png)

This means: when a pathologist points at a spot on the H&E and says *"that's squamous metaplasia,"* you can look at the same spot in the Xenium data and ask *"what genes are turned on/off there? What cell types are present? What signals are these cells sending to each other?"*

---

## 4. The Three Aims — Broken Down Simply

Here's the overall logic, like a detective story:

```
  AIM 1: FIND IT          AIM 2: UNDERSTAND IT       AIM 3: PROVE IT
  ─────────────           ────────────────────        ──────────────

  "Where is the           "What's happening           "Can we make it
   metaplasia in           at the molecular            happen in a dish?
   these tissue            level? What cells           Do our findings
   samples?"               and signals are             hold up in new
                            involved?"                  datasets?"

  🔍 → 📍                 📍 → 🧬 → 🔬              🧬 → 🧪 ✓/✗
  (Find)   (Map)          (Map) (Sequence) (Analyze)  (Test) (Validate)
```

![Three-stage research pipeline — Aim 1 FIND IT (AI scanning H&E slides + pathologist review), Aim 2 UNDERSTAND IT (spatial gene expression and cell interaction networks), Aim 3 PROVE IT (computer classifier validation + lab cell cultures). Flow: Pathology → Spatial Transcriptomics → Validation](images/three_aims_pipeline_1776121665757.png)

### Aim 1: Find and Map the Metaplasia

**Plain English:** Look at 60 tissue slides (30 diseased, 30 healthy controls). Have a pathologist circle all the spots where they see squamous metaplasia. Link those spots to the spatial transcriptomic data to create a "GPS-tagged molecular atlas."

**Your role (computational):** Use AI to **pre-screen** the slides so the pathologist doesn't have to look at every single spot. The AI acts as a first-pass filter.

```
  60 tissue slides
       │
       ▼
  ┌──────────────────┐
  │  AI Pre-screen   │  ← "Hey, these 200 spots look suspicious"
  │  (Vision-Language │     (YOUR JOB — Path2Mech)
  │   Models)         │
  └────────┬─────────┘
           ▼
  ┌──────────────────┐
  │  Pathologist      │  ← "Yes, 150 of those are real metaplasia,
  │  Review           │     50 are false positives"
  │  (Lida Hariri)    │
  └────────┬─────────┘
           ▼
  ┌──────────────────┐
  │  Spatially        │  ← Each confirmed spot is linked to its
  │  Indexed Atlas    │     Xenium gene expression data
  └──────────────────┘
```

![AI-assisted screening pipeline flowchart — 60 glass slides → AI pre-screening with CONCH vision-language model flags 200 suspicious spots → Pathologist Dr Hariri confirms 150 true metaplasia → Curated spatially indexed atlas linking each spot to Xenium gene expression](images/aim1_ai_screening_1776121693491.png)

### Aim 2: Characterize the Molecular Niche

**Plain English:** For each metaplastic spot found in Aim 1, answer:
- What cell types are there? (epithelial, immune, fibroblasts, etc.)
- What genes are turned on/off compared to normal adjacent tissue?
- What signals are cells sending to each other? (ligand-receptor interactions)
- What pathways are activated? (EGFR? IL-1? WNT? Oxidative stress?)

**Tools:** Cell2Location (cell type deconvolution), CellChat/NicheNet (cell signaling), pathway enrichment analysis.

![Aim 2 infographic — Panel 1: Cell2Location deconvolves a spatial spot into 60% epithelial, 25% fibroblast, 15% immune. Panel 2: CellChat/NicheNet maps ligand-receptor signaling arrows between cell types. Panel 3: Pathway enrichment bar chart showing EGFR, IL-1, WNT, Oxidative Stress as top hits](images/aim2_niche_analysis_1776121987906.png)

### Aim 3: Validate and Functionally Test

**Aim 3A (computational):** Take the "metaplasia gene signature" from Aim 2 and train a ML classifier (random forest) to see if it can predict metaplasia in **new, unseen** tissue slides. Target: AUC > 0.85.

**Aim 3B (wet lab):** Grow airway cells in a dish. Stimulate them with the pathways identified in Aim 2 (e.g., zap them with EGFR or IL-1). See if they actually transform into squamous cells. This is the "proof" that your molecular findings are real and causal.

![Aim 3 infographic — Left: Aim 3A Computational Validation showing gene expression data fed into ML model, predictions on new tissue sections, ROC curve with AUC 0.85+, confusion matrix. Right: Aim 3B Functional Testing showing ALI cell culture dish with EGFR/IL-1/WNT agonists, normal columnar cells transforming into flat squamous cells, immunostaining for KRT5 and involucrin markers](images/aim3_validation_1776121999155.png)

> [!NOTE]
> Aim 3B is purely wet-lab work done by the Penn/MGH team. You would never be expected to do this part.

---

## 5. The Data You're Working With

### 5.1 Dataset Summary (from the proposal & progress slides)

| Dataset | Disease | Donors | Technology |
|---------|---------|--------|------------|
| IPF + Non-Diseased | Pulmonary Fibrosis | 281 | Matched Xenium + H&E |
| BPD + Non-Diseased | Bronchopulmonary Dysplasia (pediatric) | 110 | Matched Xenium + H&E |

Total: ~391 donors with paired pathology + spatial transcriptomics.

**What the team actually needs to find from those ~391 donors:**

Think of it like casting for a movie. You have 391 audition tapes (donors), but you only need a small, carefully chosen cast:

| Role Needed | How Many | Why This Number |
|-------------|----------|-----------------|
| BPD patients (premature babies with lung disease) whose tissue **actually shows** metaplasia | ≥ 10 | Enough to see consistent patterns, not one-off flukes |
| IPF patients (adults with lung scarring) whose tissue **actually shows** metaplasia | ≥ 20 | More available, so we can be pickier |
| Healthy controls **matched by age and sex** to each disease patient | 1 per patient | Need a "baseline normal" to compare against — e.g., a 60-year-old male IPF patient is compared to a 60-year-old male healthy donor, not a 5-year-old |

> [!NOTE]
> **Why not just use all 391?** Because most tissue sections may **not** contain metaplasia at all — it's a focal event (it only happens in small patches). So the team has to screen through hundreds of samples just to find the 30+ that actually have the feature they're studying. That's why the AI pre-screening in Aim 1 is so important — manually hunting through hundreds of slides is incredibly time-consuming.

### 5.2 The TMA (Tissue Microarray)

#### What is a TMA?

Normally, if you want to look at tissue from 20 different patients, you need 20 separate glass slides — one per patient. That's slow and expensive.

A **Tissue Microarray (TMA)** solves this by being like a **sampler platter at a restaurant**. Instead of ordering 20 full dishes, you get tiny portions of all 20 on a single plate:

1. Take a tiny cylindrical **core** (like a biopsy punch, ~1mm diameter) from each patient's tissue block
2. Embed all cores into a **single paraffin block** in a neat grid
3. Slice that block onto **one glass slide** — now you have 20+ patients on a single slide

![Tissue Microarray explained — small cylindrical cores punched from individual donor tissue blocks are arranged in a grid on a single glass slide, enabling high-throughput screening of dozens of patients at once](images/tissue_microarray_1776122234468.png)

**Why this matters for your project:** The Banovich lab (TGen) used TMAs to rapidly screen many donors at once. The progress slide shows **MIPFTMA10** — a TMA slide with cores from multiple IPF donors. Each core was scored with an **"AW Score" (Airway Score)** — basically a number measuring *how much airway tissue is present* in that core based on airway-specific gene markers. Cores with high AW scores are prioritized because they're more likely to contain airway epithelium — and therefore more likely to contain metaplasia.

### 5.3 Where to Get Data (Nicholas Banovich / GEO)

Your advisor mentioned data from the **Banovich lab on GEO**. This refers to publicly available datasets deposited on NCBI's Gene Expression Omnibus (GEO), including spatial transcriptomic data and annotations. Key publications to look for:
- **Vannan/Banovich et al., 2025** — referenced in the proposal for cell segmentation approaches
- Any GEO series (GSE...) associated with LungMAP3 / Banovich lab Xenium data

---

## 6. The Computational Methods — What Each Tool Does

Here's every tool mentioned in the proposal and slides, explained:

### 6.1 LazySlide
**What it is:** A Python framework for whole-slide image (WSI) analysis.
**What it does:** Opens massive pathology images (often 50,000+ × 50,000+ pixels), cuts them into tiles (small patches), runs AI models on each tile, and stores results.
**Analogy:** Like Google Maps — it lets you zoom in/out of a massive image and process it piece by piece.

### 6.2 CONCH (from Mahmood Lab, Harvard)
**What it is:** A Vision-Language Foundation Model for pathology.
**What it does:** Given a small image tile from an H&E slide, it produces an "embedding" (a numerical fingerprint). You can also give it text prompts like "squamous metaplasia" and it will score how much each tile matches that description.
**Used in Path2Mech:** You used CONCH's text-image similarity to scan tiles for metaplasia-like features.

### 6.3 UNI / Prov-GigaPath
**What they are:** Pathology Foundation Models (like CONCH but image-only, no text).
**What they do:** Convert H&E image tiles into embeddings that capture tissue architecture patterns. Pre-trained on millions of pathology images.
**In the proposal:** These are mentioned as alternatives for morphological encoding.

### 6.4 SAM (Segment Anything Model)
**What it is:** Meta's general-purpose segmentation model.
**What it does:** Given an image, it can draw precise boundaries around objects.
**Proposed use:** After CONCH identifies candidate regions, SAM draws exact boundaries around metaplastic foci for the pathologist to review.

### 6.5 Cell2Location
**What it is:** A Bayesian deconvolution tool.
**What it does:** Spatial transcriptomic spots often contain multiple cells. Cell2Location "unmixes" each spot to estimate what cell types are present and in what proportions, using a single-cell reference atlas.
**Analogy:** If a spatial spot's gene expression looks like 60% epithelial + 30% fibroblast + 10% immune, Cell2Location figures that out.

### 6.6 CellChat
**What it is:** A ligand-receptor interaction analysis tool.
**What it does:** Predicts which cells are "talking" to each other and through which signaling molecules (ligands and receptors).
**Why it matters:** To understand what signals from neighboring cells (immune, fibroblasts) might be *causing* the epithelial cells to become squamous.

### 6.7 NicheNet
**What it is:** Similar to CellChat but focuses on predicting which ligands from sender cells drive specific gene expression changes in receiver cells.
**Why they use both:** CellChat gives a broad map of all communication; NicheNet specifically asks "which signals are driving the metaplasia gene program?"

### 6.8 TACCO, CellTrek, Banksy
Additional spatial analysis tools for cell-type mapping and neighborhood analysis. TACCO and CellTrek are alternatives to Cell2Location. Banksy identifies spatially coherent cell neighborhoods.

### 6.9 Scanpy / Squidpy
**Scanpy:** Standard Python toolkit for single-cell analysis (clustering, differential expression, etc.)
**Squidpy:** Extension of Scanpy for spatial data (neighborhood graphs, spatial statistics).

---

## 7. Your Mid-Progress Status

### 7.1 What the Team Presented (from slides)

````carousel
![Slide 1 — Title slide showing team members and mentors](images/slide_1.png)
<!-- slide -->
![Slide 2 — Goals: Central hypothesis and three Aims](images/slide_2.png)
<!-- slide -->
![Slide 3 — Progress: datasets identified, airway scoring done, tasks remaining](images/slide_3.png)
<!-- slide -->
![Slide 4 — Challenges: samples may lack metaplasia, missing genes, demographics](images/slide_4.png)
<!-- slide -->
![Slide 5 — Computational methods overview showing the three-step pipeline](images/slide_5.png)
<!-- slide -->
![Slide 6 — Path2Mech Gradio demo with side-by-side H&E viewer](images/slide_6.png)
````

### 7.2 What Was Completed vs. What's Still Open

| Status | Item | Who |
|--------|------|-----|
| ✅ Done | Identified pilot datasets (281 IPF + 110 BPD donors) | Banovich lab |
| ✅ Done | Airway localization scoring (TMA airway scoring) | Banovich/Evan Mee |
| ✅ Done | Path2Mech prototype (AI screening demo) | **You (Pankaj)** |
| ⬜ Open | Obtaining digitized H&E samples | Banovich lab (bottleneck) |
| ⬜ Open | Pathologist evaluation of slides | Lida Hariri (hasn't started) |
| ⬜ Open | Index paper outline | Team (stalled) |
| ⬜ Open | Full AI pipeline testing on actual metaplasia data | **You** |
| ⬜ Open | All of Aim 2 (molecular characterization) | Team |
| ⬜ Open | All of Aim 3 (validation + wet lab) | Team + Penn/MGH |

### 7.3 Team Member Roles (Decoded)

| Person | Institution | Primary Role |
|--------|------------|-------------|
| **Elizabeth Duong** | UCSD | PI, multi-omic analysis lead, coordinator |
| **Viral Shah** | MGH | Pathology liaison, works with Hariri, wet-lab (Aim 3B) |
| **Joseph Planer** | Penn | Bioinformatics + wet-lab experiments (Aim 3B) |
| **Zoe Miller** | Penn | Supporting role |
| **Dominique Doyle** | Penn | Supporting role |
| **Pankaj Rajdeo** | CCHMC | **AI/computational pathology** (Aim 1 automation, Aim 3A classifier) |
| **Nicholas Banovich** | TGen (mentor) | Provides datasets, spatial transcriptomics expertise |
| **Lida Hariri** | MGH (expert) | Board-certified pathologist who reads the slides |
| **Jayaraj Rajagopal** | MGH (expert) | Mechanistic biology expertise |

---

## 8. Assessment of Your Path2Mech Prototype

### 8.1 What You Built

Your Path2Mech prototype notebook (`Path2Mech/Path2Mech_Demo.ipynb`, not tracked in this repository) walks through the following pipeline:

```
  H&E Slide (.svs)
       │
       ▼
  ┌──────────────────┐
  │ 1. Load WSI      │  LazySlide opens the whole-slide image
  │    (OpenSlide)    │  Creates .zarr backing store
  └────────┬─────────┘
           ▼
  ┌──────────────────┐
  │ 2. Tissue        │  Detects tissue regions vs. background
  │    Detection     │  Tiles into 256×256px patches
  └────────┬─────────┘
           ▼
  ┌──────────────────┐
  │ 3. Feature       │  CONCH model extracts a 512-dim embedding
  │    Extraction    │  per tile (visual fingerprint)
  └────────┬─────────┘
           ▼
  ┌──────────────────┐
  │ 4. Text Prompts  │  Define text descriptions:
  │                  │  "lung adenocarcinoma", "normal alveoli", etc.
  └────────┬─────────┘
           ▼
  ┌──────────────────┐
  │ 5. Similarity    │  Compute cosine similarity between
  │    Scoring       │  each tile's embedding and text embeddings
  └────────┬─────────┘
           ▼
  ┌──────────────────┐
  │ 6. Threshold &   │  Take top 10% scoring tiles per category,
  │    Export        │  merge into polygons, export as GeoJSON
  └────────┬─────────┘
           ▼
  ┌──────────────────┐
  │ 7. Gradio Demo   │  Side-by-side viewer:
  │                  │  Raw H&E | AI-annotated overlay
  └──────────────────┘
```

### 8.2 What's Good About It

1. **The pipeline architecture is correct.** This is exactly how modern computational pathology works: tile → embed → query → threshold → annotate.
2. **CONCH is a solid choice.** It's from the Mahmood Lab and is one of the top pathology vision-language models.
3. **GeoJSON export to QuPath** is practical — pathologists use QuPath widely.
4. **Gradio demo** provides nice visualization for non-technical stakeholders.

### 8.3 What's Wrong / Needs Improvement

> [!WARNING]
> **Critical issue:** Your demo uses a **lung adenocarcinoma** sample (`53-adenokarcinom-plic.svs`) with prompts like "lung adenocarcinoma," "desmoplastic stroma," etc. This is **not metaplasia and not even the right tissue type.** It's a cancer classification demo, not a metaplasia detection demo.

Specific problems:

1. **Wrong tissue sample.** You need to run this on actual LungMAP H&E slides containing airway epithelium and potential metaplasia — not a random adenocarcinoma sample from the internet.

2. **Wrong prompts.** Instead of cancer-related prompts, you need metaplasia-specific prompts like:
   - `"squamous metaplasia"`
   - `"keratinizing squamous epithelium"`
   - `"normal pseudostratified columnar epithelium"`
   - `"basal cell hyperplasia"`
   - `"airway epithelium"`

3. **No validation.** There's no pathologist ground truth to compare against. Without ground truth, you can't measure if the AI screening actually works.

4. **Threshold is arbitrary.** Using `top 10% by percentile` is a placeholder, not a principled threshold.

### 8.4 Verdict

> The Path2Mech prototype proves you can **build the pipeline**. But right now it's a **tooling demo, not a scientific result**. To make it publishable, you need: (1) actual LungMAP tissue slides, (2) metaplasia-specific prompts, and (3) pathologist ground truth annotations to validate against.

---

## 9. Is the Proposed Approach Sound? Honest Evaluation

### 9.1 Overall Architecture — ✅ Sound

The "pathology → spatial → mechanism" pipeline is a well-designed, modern approach:

```
  H&E (pathology)  →  Xenium (spatial transcriptomics)  →  In vitro (mechanism)
       Aim 1                      Aim 2                         Aim 3

  "FIND IT"              "UNDERSTAND IT"                  "PROVE IT"
```

This mirrors best practices in the field (2024-2026 era). No fundamental design flaw.

### 9.2 Aim 1 (AI Screening) — ✅ Sound, But Could Be More Modern

**What they proposed:** CONCH zero-shot text-image similarity for pre-screening.

**Assessment:** This is a valid starting point. CONCH's zero-shot capability means you don't need labeled data. However:

| Approach | Pros | Cons |
|----------|------|------|
| CONCH zero-shot (current) | No training data needed; fast to deploy | May have poor recall for subtle metaplasia |
| Fine-tuned tile classifier | Better accuracy if you have labels | Needs pathologist-labeled training data |
| Pathology VLM (e.g., PathChat, PRISM) | Can ask complex questions about tissue | Slower, may hallucinate |
| SAM2 + prompt engineering | Excellent boundary segmentation | Needs good prompting |

**Recommendation:** The CONCH zero-shot approach is fine as **triage** (reduce 10,000 tiles to 500 candidates). But you should also consider:
- **Virchow2** (2024) or **UNI2** (2025) — newer pathology foundation models
- **Fine-tuning a small head** on even 50-100 pathologist-labeled examples would dramatically improve accuracy
- Using **few-shot prompting** with pathology VLMs if available

### 9.3 Aim 2 (Spatial Deconvolution) — ✅ Sound

Cell2Location, CellChat, NicheNet are all **gold-standard** tools in spatial transcriptomics analysis. This is a bioinformatics-heavy aim and the tool choices are appropriate. No issues with this from a methods perspective.

### 9.4 Aim 3A (Classifier Validation) — ⚠️ Could Be Better

**What they proposed:** Random forest classifier on gene expression features.

**Modern alternatives given foundation model progress:**
- **Geneformer** (2023) or **scGPT** (2024) — Foundation models for single-cell/spatial data. Could fine-tune on metaplasia vs. normal cells.
- **Multi-modal fusion:** Combining H&E tile embeddings (from UNI/CONCH) with Xenium gene expression features for a jointly-informed classifier.
- **Graph Neural Networks (GNNs):** Since spatial data has natural graph structure (cells as nodes, spatial proximity as edges), GNNs like CellPLM could capture neighborhood context.

> [!TIP]
> A random forest is fine for a pilot. But for a compelling publication, a **multi-modal model** combining pathology image features + spatial transcriptomic features would be much stronger and more novel.

### 9.5 The LazySlide Integration — ✅ Good Choice

LazySlide is developed by the [Rendeiro Lab](https://github.com/rendeirolab/LazySlide) and is designed to work with the scverse ecosystem (AnnData, SpatialData). This means your WSI analysis can seamlessly connect with Scanpy/Squidpy downstream. Good architectural choice.

---

## 10. What You Can Do Independently — Action Plan

Given that your teammates are unresponsive, here's what **you (Pankaj)** can do on your own to make meaningful progress:

### 10.1 Things You CAN Do Without the Team

```
  PANKAJ'S INDEPENDENT ACTION ITEMS
  ═══════════════════════════════════

  ┌─ IMMEDIATE (can start now) ──────────────────────────┐
  │                                                       │
  │  1. Get Real Data from GEO                           │
  │     → Search for Banovich lab Xenium + H&E data      │
  │     → Look for LungMAP-associated GEO deposits       │
  │     → Download any publicly available H&E slides     │
  │       with pathologist annotations                   │
  │                                                       │
  │  2. Upgrade Path2Mech Prompts                        │
  │     → Replace cancer prompts with metaplasia prompts │
  │     → Test on any available lung airway H&E slides   │
  │                                                       │
  │  3. Literature Review                                │
  │     → Read 5-10 key papers on squamous metaplasia    │
  │     → Understand the histological features           │
  │     → Identify standard marker genes (KRT5, KRT14,   │
  │       involucrin, loricrin, etc.)                     │
  │                                                       │
  └───────────────────────────────────────────────────────┘

  ┌─ SHORT TERM (next 2-4 weeks) ────────────────────────┐
  │                                                       │
  │  4. Benchmark Pathology Foundation Models             │
  │     → Compare CONCH vs. UNI vs. Virchow2 vs.        │
  │       GigaPath on zero-shot metaplasia detection     │
  │     → This is publishable on its own!                │
  │                                                       │
  │  5. Build Proper Evaluation Framework                │
  │     → If you can get ANY pathologist-annotated       │
  │       slides, compute precision/recall/F1            │
  │     → Even self-annotated ROIs from published        │
  │       papers could serve as proxy ground truth       │
  │                                                       │
  │  6. Multi-modal Prototype                            │
  │     → If Xenium data is available, prototype the     │
  │       H&E → Xenium overlay pipeline                  │
  │     → Show that you can go from tile embedding       │
  │       to gene expression lookup seamlessly           │
  │                                                       │
  └───────────────────────────────────────────────────────┘

  ┌─ MEDIUM TERM (if team stays silent) ─────────────────┐
  │                                                       │
  │  7. Publish a Methods Paper                          │
  │     → "AI-Assisted Screening for Squamous            │
  │       Metaplasia in Digital Pathology: A              │
  │       Foundation Model Benchmark"                     │
  │     → Even without the full team, this is YOUR       │
  │       independent computational contribution         │
  │                                                       │
  └───────────────────────────────────────────────────────┘
```

### 10.2 Immediate Data Sources to Explore

1. **GEO (Gene Expression Omnibus):** Search for "Banovich lung Xenium" or "LungMAP spatial transcriptomics"
2. **CellxGene (Chan Zuckerberg):** Has many processed lung single-cell datasets
3. **TCIA (The Cancer Imaging Archive):** Has whole-slide H&E images of lung tissue
4. **GTEx:** Has normal lung tissue histology images
5. **Published COPD spatial atlases:** The mid-progress report mentions "recently published COPD spatial-omics/histology atlases" as an opportunity

### 10.3 Key Marker Genes to Know

If you're working with gene expression data, these are the hallmark genes of squamous metaplasia:

| Gene | Role | Normal? | Metaplasia? |
|------|------|---------|-------------|
| KRT5 | Keratin, basal cell marker | Low | **High** |
| KRT14 | Keratin, basal/squamous | Low | **High** |
| KRT6A | Keratin, squamous | Low | **High** |
| IVL (Involucrin) | Squamous differentiation | Absent | **Present** |
| LOR (Loricrin) | Terminal keratinization | Absent | **Present** |
| TP63 (p63) | Basal cell transcription factor | Normal | **Elevated** |
| MUC5AC | Mucus production | Present | **Absent** |
| FOXJ1 | Cilia formation | Present | **Absent** |
| SCGB1A1 (CC10) | Club cell marker | Present | **Absent** |

The pattern: keratin markers go **UP**, ciliated/secretory markers go **DOWN**.

---

## Summary

```
┌─────────────────────────────────────────────────────────────────┐
│                                                                 │
│  YOUR PROJECT IN ONE SENTENCE:                                  │
│                                                                 │
│  Use AI to find spots where lung airways have transformed       │
│  into skin-like tissue (squamous metaplasia), then use          │
│  spatial transcriptomics to discover what molecular signals     │
│  caused it, and finally prove those signals in a lab dish.      │
│                                                                 │
│  YOUR ROLE IN ONE SENTENCE:                                     │
│                                                                 │
│  Build the AI pipeline (Aim 1) that screens H&E slides for     │
│  metaplasia using pathology foundation models, and build        │
│  the classifier (Aim 3A) that validates molecular signatures.   │
│                                                                 │
│  YOUR BOTTLENECK IN ONE SENTENCE:                               │
│                                                                 │
│  You have the tools (CONCH, LazySlide) but lack the actual      │
│  LungMAP tissue data and pathologist annotations — the team     │
│  controlling these resources is unresponsive.                   │
│                                                                 │
│  YOUR ESCAPE ROUTE IN ONE SENTENCE:                             │
│                                                                 │
│  Get publicly available data from GEO/Banovich, run a           │
│  foundation model benchmark for metaplasia detection, and       │
│  publish your computational contribution independently.         │
│                                                                 │
└─────────────────────────────────────────────────────────────────┘
```
