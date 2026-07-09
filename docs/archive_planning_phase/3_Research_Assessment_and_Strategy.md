# Research Assessment & Strategy for April 26 Meeting

> **Date:** April 13, 2026
> **Meeting deadline:** April 26, 2026 (13 days)
> **By:** Pankaj Rajdeo (CCHMC) — Group 1 (Metaplasia Team)

---

## Table of Contents
1. [Paper Impact — Is This Worth Pursuing?](#1-paper-impact--is-this-worth-pursuing)
2. [Can CONCH Be Used Directly (Zero-Shot)?](#2-can-conch-be-used-directly-zero-shot)
3. [Literature Survey — What Already Exists](#3-literature-survey--what-already-exists)
4. [Are the Proposed Approaches Correct?](#4-are-the-proposed-approaches-correct)
5. [Knowledge Graph — Does It Make Sense Here?](#5-knowledge-graph--does-it-make-sense-here)
6. [Available Data You Can Get NOW](#6-available-data-you-can-get-now)
7. [13-Day Action Plan for April 26 Meeting](#7-13-day-action-plan-for-april-26-meeting)

---

## 1. Paper Impact — Is This Worth Pursuing?

### Honest Assessment: **YES, this is a high-impact project** — but not for the reasons you might think.

#### Why This IS High-Impact

| Factor | Assessment |
|--------|-----------|
| **Unmet need** | Squamous metaplasia has been seen by pathologists for 100+ years but NO ONE has systematically mapped its molecular basis using spatial transcriptomics. This is a genuine gap. |
| **Disease agnostic** | It appears across COPD, IPF, BPD, CF — this means your findings generalize across a huge patient population. Papers covering multiple diseases get cited by ALL those disease communities. |
| **LungMAP consortium backing** | Consortium-backed papers from LungMAP have historically landed in Nature, Nature Genetics, Nature Medicine. The data access alone is a competitive moat. |
| **Spatial transcriptomics is hot** | Spatial omics is the fastest-growing area of genomics. Nature Methods named it Method of the Year. Papers using Xenium + AI are currently high-demand. |
| **Computational pathology angle** | Foundation models for pathology (CONCH, UNI, Virchow) are the hottest topic in medical AI right now. A benchmarking paper in this space would get attention even standalone. |

#### Where It Could Fail

| Risk | Mitigation |
|------|-----------|
| Narrow focus on one histological feature | The proposal explicitly frames this as a **generalizable framework** ("pathology-to-mechanism") that can extend to bronchiolization, mucous metaplasia, etc. Frame it as a template, not a one-off. |
| Someone publishes similar work first | Unlikely — the specific combination of AI-assisted screening + Xenium spatial + mechanistic validation for metaplasia hasn't been done. The closest work is the Banovich lab's PF spatial paper (Nature Genetics 2025), which studies fibrosis niches but NOT squamous metaplasia specifically. |
| Team collapse | You can still publish the computational components independently (see Action Plan below). |

#### Citation Potential

**Conservative estimate: 50-150 citations in 3 years** for the full project paper, based on comparable recent spatial transcriptomics + lung disease papers:

| Comparable Paper | Journal | Year | Citations (as of 2026) |
|-----------------|---------|------|----------------------|
| Banovich/Vannan PF spatial niches | Nature Genetics | 2025 | ~80 in 1 year |
| Adams et al. IPF single-cell atlas | Science Advances | 2020 | ~1200 |
| Habermann et al. scRNA-seq IPF | Science Advances | 2020 | ~1100 |
| Sikkema et al. Human Lung Cell Atlas | Nature Medicine | 2023 | ~400 |

**Your computational methods sub-paper alone** (foundation model benchmark for metaplasia screening) could get 30-60 citations — it's the kind of paper that gets cited in every computational pathology methods review.

> [!IMPORTANT]
> **Bottom line:** This is NOT a low-impact project. It sits at the intersection of three hot fields (spatial transcriptomics, computational pathology, lung disease). The LungMAP brand gives it visibility. Your risk is the team dysfunction, not the science.

---

## 2. Can CONCH Be Used Directly (Zero-Shot)?

### Short Answer: **Yes, but with major caveats.**

### What CONCH Can Do Zero-Shot

CONCH is a **vision-language foundation model** trained on 1.17 million pathology image-caption pairs. It supports:
- **Zero-shot classification:** Give it text prompts like "squamous metaplasia" and it scores image tiles by similarity
- **14 benchmarks** evaluated in the original paper (cancer subtyping, tissue classification, etc.)

### What the Research Says About Zero-Shot Performance

| Finding | Source |
|---------|--------|
| CONCH outperforms BiomedCLIP and PLIP on zero-shot pathology tasks | Lu et al., Nature Medicine 2024 |
| Performance is **highly sensitive to prompt design** — precise anatomical references significantly boost accuracy | ArXiv 2024 evaluation |
| Zero-shot works well for **common, well-represented** tissue types (cancer subtypes) but struggles with **rare or subtle** morphological features | Multiple benchmarks |
| Squamous metaplasia has **NOT** been specifically evaluated in any CONCH benchmark | No published data |

### The Problem with Zero-Shot for Metaplasia

1. **Training data bias:** CONCH was trained mostly on cancer pathology captions. "Squamous metaplasia" is rarely mentioned in pathology reports (it's usually a secondary finding, not a diagnosis). The model has likely seen very few examples.

2. **Subtle morphology:** Early/partial metaplasia is a spectrum: Normal → Basal hyperplasia → Immature squamous → Mature squamous → Keratinizing. Zero-shot may catch keratinizing (obvious) but miss early stages.

3. **Confusion with squamous cell carcinoma:** Metaplasia and squamous carcinoma share morphological features. Zero-shot may conflate the two.

### Recommendation

| Strategy | When to Use | Difficulty |
|----------|-------------|-----------|
| **Zero-shot CONCH** (what you have now) | For initial triage / pre-screening. Use as a first pass to reduce 10,000 tiles to ~500 candidates. | Easy — already done |
| **Prompt engineering** | Before any fine-tuning. Test 20+ prompt variations: "squamous metaplasia in airway epithelium", "keratinizing squamous change in bronchus", "loss of cilia with squamous differentiation", etc. | Easy — 1-2 days |
| **Few-shot with prototype tiles** | If you get even 10-20 pathologist-annotated metaplasia tiles, use them as visual prototypes for cosine similarity matching against CONCH embeddings. | Medium — needs some labels |
| **Linear probe / fine-tuning** | Train a small classifier head on top of CONCH/UNI embeddings with labeled data. Even 50-100 labeled tiles dramatically improve accuracy. | Medium — needs labeled data |

> [!TIP]
> **For the April 26 meeting:** Run CONCH zero-shot with metaplasia-specific prompts on the Banovich Xenium H&E data (see Section 6). Even qualitative results ("CONCH highlights these regions — do they correlate with known airway areas?") would be a meaningful progress update.

---

## 3. Literature Survey — What Already Exists

### 3.1 Has Anyone Done This Exact Project Already?

**No.** No one has published a systematic AI-driven spatial transcriptomic characterization of squamous metaplasia. This is genuinely novel.

### 3.2 The Closest Published Work

#### CRITICAL PAPER: Banovich Lab — Spatial PF Niches (Nature Genetics, Feb 2025)

> **"Spatial transcriptomics identifies molecular niche dysregulation associated with distal lung remodeling in pulmonary fibrosis"**
> - **GEO:** GSE250346
> - **Platform:** Xenium (343 genes, subcellular resolution)
> - **Samples:** 1.6 million cells from 35 lungs (healthy + IPF)
> - **Code:** github.com/Banovich-Lab/Spatial_PF

**Why this matters to you:** This is literally your mentor's lab's data. It uses the SAME Xenium platform, same tissue types (IPF + controls), and the same analytical tools (Cell2Location, etc.) — but it studied **fibrotic niches**, NOT metaplasia. This is both your **strongest validation** (the approach works) and your **biggest dataset source** (you can reanalyze their data looking for metaplasia).

#### Other Closely Related Papers

| Paper | What It Did | Gap Your Project Fills |
|-------|------------|----------------------|
| Vannan/Banovich et al., 2025 (Nat Genet) | Mapped PF spatial niches with Xenium | Did NOT study squamous metaplasia specifically |
| Shah et al. (your team member Viral Shah) | Published on squamous metaplasia mechanisms | Did NOT use spatial transcriptomics or AI |
| Adams et al., 2020 (Sci Adv) | IPF single-cell atlas | No spatial context, no metaplasia focus |
| Sikkema et al., 2023 (Nat Med) | Human Lung Cell Atlas | Reference atlas, no metaplasia annotation |
| Duong et al., preprint 2025 | Single-nucleus Human Lung Atlas | Your PI's work — use as reference atlas |
| COPD spatial atlases (2024-2025) | Mapped COPD pathology spatially | Potential validation datasets |

### 3.3 Existing AI Methods for Metaplasia Detection

**Almost nothing published.** I found only one relevant hit — a PLOS ONE paper on ML classification of airway epithelial changes, but not specifically squamous metaplasia and not using foundation models.

**This means:** The "AI-assisted squamous metaplasia screening" angle is **wide open**. A benchmark paper comparing CONCH vs. UNI vs. Virchow2 for metaplasia detection would be novel.

### 3.4 Pathology Foundation Model Landscape (2024-2026)

| Model | Developer | Type | Params | Training Data | Strengths |
|-------|-----------|------|--------|---------------|-----------|
| **CONCH** | Mahmood Lab (Harvard) | Vision-Language | ~300M | 1.17M image-caption pairs | Zero-shot text queries, pathology-specific captions |
| **UNI** / **UNI2** | Mahmood Lab (Harvard) | Vision-only | ~300M | 100K+ WSIs | Strong feature extraction, tile embeddings |
| **Virchow2** | Paige/Microsoft | Vision-only | 632M | 3.1M WSIs | Largest training set, top benchmark scores |
| **GigaPath** | Microsoft | Vision-only | ~1B | 170K WSIs from Providence | Slide-level representations |
| **PRISM** | Mahmood Lab | Vision-Language | ~300M | Pathology reports + H&E | Can answer complex diagnostic questions |

**Key finding from benchmarks:** Virchow2 tends to lead in broad classification, but **CONCH is uniquely suited** for your project because it supports text-prompt queries (the other vision-only models don't support zero-shot text similarity).

### 3.5 Spatial Niche Analysis Tools — Current Standard

Cell2Location + CellChat + NicheNet is confirmed as the **gold-standard workflow** for spatial niche analysis in lung disease (2024-2025). Recent 2025 studies in Nature Genetics and other journals use exactly this stack. Key validation:

- The Banovich lab's own PF paper uses Cell2Location for deconvolution
- Multiple IPF and lung cancer studies in 2024-2025 use CellChat + NicheNet for ligand-receptor analysis
- Xenium's higher resolution reduces Cell2Location's deconvolution burden compared to Visium

---

## 4. Are the Proposed Approaches Correct?

### Approach-by-Approach Verdict

| Proposed Tool/Approach | Verdict | Notes |
|----------------------|---------|-------|
| **LazySlide** for WSI processing | ✅ Excellent | Integrates with scverse, supports CONCH/UNI natively, featured at scverse conference |
| **CONCH** for zero-shot screening | ✅ Good starting point | Best available for text-query-based triage. Supplement with prompt engineering |
| **UNI / GigaPath** for morphological encoding | ✅ Good | Good for tile embedding → clustering. Not for zero-shot text queries |
| **SAM** for boundary annotation | ⚠️ Overkill for now | SAM is great but adds complexity. Start with heatmap-based ROIs, refine later |
| **Cell2Location** for deconvolution | ✅ Gold standard | Used extensively in lung spatial papers. Your mentor's lab uses it |
| **CellChat** for ligand-receptor | ✅ Standard tool | Well-validated, good visualization |
| **NicheNet** for driver prediction | ✅ Standard tool | Complementary to CellChat — CellChat = broad, NicheNet = focused |
| **TACCO / CellTrek** | ⚠️ Redundant | You don't need three deconvolution tools. Pick Cell2Location, drop the others |
| **Banksy** for neighborhood analysis | ✅ Good | Specifically designed for spatial neighborhood identification |
| **Random Forest** for Aim 3A classifier | ⚠️ Weak | Fine for a pilot but won't impress reviewers. Consider XGBoost or a simple neural net at minimum |

### What Better Approaches Exist?

#### For Aim 1 (AI Screening) — Upgrades available

1. **Multi-prompt ensemble:** Instead of one prompt, use 10+ prompts capturing different aspects of metaplasia and average their scores. Research shows this significantly improves CONCH zero-shot.

2. **Dual-model verification:** Run CONCH (text-query) AND UNI/Virchow2 (embedding clustering) in parallel. If both flag a region, it's a higher-confidence candidate.

3. **Active learning loop:** After initial AI screening, have the pathologist label ~50 tiles. Use those to train a linear probe on CONCH embeddings. Re-screen. Iterate.

#### For Aim 3A (Classifier) — Modern alternatives

1. **Foundation model fine-tuning:** Instead of Random Forest on raw gene expression, fine-tune Geneformer or scGPT on metaplasia vs. normal.
2. **Multi-modal fusion:** Concatenate CONCH tile embeddings + Xenium gene expression features → train a small MLP. Novel and publishable.
3. **GNN on spatial graph:** Represent cells as nodes, spatial proximity as edges, gene expression as features. Captures neighborhood context that Random Forest misses.

---

## 5. Knowledge Graph — Does It Make Sense Here?

### Honest, Thorough Assessment

#### What a Knowledge Graph COULD Do

A literature-derived KG could map known relationships:
- `EGFR → activates → KRT5 expression`
- `IL-1 → drives → basal cell proliferation`
- `Smoking → causes → oxidative stress`
- `Oxidative stress → triggers → squamous differentiation`
- `Vitamin A → reverses → squamous differentiation`

This would give you a structured map of **what is already known** about metaplasia from literature.

#### Does It Make Sense for THIS Project?

| Argument FOR | Argument AGAINST |
|-------------|-----------------|
| Shows independent progress | Doesn't directly produce biological results |
| Demonstrates computational sophistication | Could look like padding if not connected to data |
| Can guide Aim 2 pathway analysis | The team's biologists already know these pathways |
| Can be built in 3-5 days with coding agents | Risks spreading too thin before meeting |
| Novel angle if integrated with spatial data | KG alone without data integration = low value |

### My Verdict on Knowledge Graphs

> [!WARNING]
> **Knowledge Graph is a DISTRACTION right now.** Here's why:
>
> 1. **Your meeting is in 13 days.** Building a KG and presenting it will look like you're avoiding the actual science.
> 2. **The team's experts (Rajagopal, Shah) already know the pathways.** They don't need an LLM to tell them EGFR and WNT drive squamous differentiation.
> 3. **Your unique value is computational pathology + AI**, not literature mining. The team already has domain experts.
> 4. **It doesn't produce novel biology.** A KG of known facts is just a reformatted textbook.

### When KG WOULD Make Sense

- **AFTER** you have spatial data results from Aim 2 — then a KG could systematically compare your discoveries against existing knowledge
- As a supplementary figure in the final paper
- If you were writing a review paper (not applicable now)

> [!TIP]
> **Instead of KG, use your 13 days on:** running CONCH on actual Banovich data (see below). That produces real, tangible progress that the team can see.

---

## 6. Available Data You Can Get NOW

### PRIMARY: GSE250346 (Banovich Lab — Xenium PF Data)

This is the goldmine. It's publicly available on GEO RIGHT NOW.

| Detail | Value |
|--------|-------|
| **GEO Accession** | GSE250346 |
| **What it contains** | Xenium spatial transcriptomics data from 35 lungs |
| **Samples** | Healthy donors + IPF/ILD patients |
| **Genes** | 343 unique genes (246 lung panel + 97 custom PF panel) |
| **Cells** | ~1.6 million cells |
| **Technology** | 10x Xenium In Situ (FFPE) |
| **H&E images** | Yes — paired with Xenium |
| **Analysis code** | github.com/Banovich-Lab/Spatial_PF |
| **Published in** | Nature Genetics, Feb 2025 |

**Why this is perfect for you:**
1. It's from YOUR MENTOR'S lab (Nicholas Banovich)
2. It has paired H&E + Xenium — exactly what you need
3. The H&E images likely contain squamous metaplasia in some samples (metaplasia is common in IPF tissue)
4. The Xenium data contains airway genes (including keratin markers)
5. Analysis code is open-source — you can build on their pipeline

### What You Can Do With This Data

1. **Download H&E images** → Run CONCH zero-shot with metaplasia prompts → "Does CONCH flag any regions in IPF tissue?"
2. **Load Xenium data** → Check for high KRT5/KRT14 expression regions → "Do these overlap with CONCH-flagged areas?"
3. **Combined** → If overlap: **PROOF OF CONCEPT** that your AI screening approach works!

### Secondary Data Sources

| Source | What's There | Effort |
|--------|-------------|--------|
| LungMAP Data Portal (lungmap.net) | Additional Xenium datasets in progress | May need consortium access |
| CellxGene | Processed single-cell lung atlases (for reference) | Free, immediate |
| TCIA | Lung cancer H&E WSIs (for CONCH testing) | Free, immediate |
| Duong et al., 2025 preprint | snRNA-seq human lung atlas (reference for Cell2Location) | Check data availability |

---

## 7. 13-Day Action Plan for April 26 Meeting

### What Will Impress the Team

The team needs to see that YOU, as the computational person, have:
1. Demonstrated the AI screening pipeline on **real lung data** (not the adenocarcinoma demo)
2. Connected H&E analysis to spatial transcriptomic data
3. Shown quantitative results, even preliminary

### Day-by-Day Plan

**WEEK 1 (April 13-19): DATA + PIPELINE**

| Days | Task | Details |
|------|------|---------|
| 1-2 (Apr 13-14) | **Download & Explore** | Download GSE250346 from GEO; clone github.com/Banovich-Lab/Spatial_PF; identify which samples have H&E images; explore Xenium data structure |
| 3-4 (Apr 15-16) | **CONCH on Real Data** | Upgrade Path2Mech prompts to metaplasia-specific; run on Banovich H&E images; generate heatmaps of metaplasia similarity scores |
| 5 (Apr 17) | **Foundation Model Comparison** | Run same tiles through UNI embeddings; compare CONCH vs UNI clustering; check if CONCH-flagged regions form distinct clusters |

**WEEK 2 (April 20-25): INTEGRATION + RESULTS**

| Days | Task | Details |
|------|------|---------|
| 6-7 (Apr 18-19) | **Spatial Cross-Validation** | Load Xenium data for same samples; check KRT5, KRT14, KRT6A, TP63 expression in CONCH-flagged regions; check FOXJ1, MUC5AC, SCGB1A1 (should be LOW in metaplasia); generate spatial overlay figures |
| 8-9 (Apr 20-21) | **Quantitative Analysis** | Compute correlation: CONCH score vs squamous marker expression; statistical testing (Spearman); generate scatter plots, spatial overlays, heatmaps |
| 10-11 (Apr 22-23) | **Presentation Prep** | Create 5-8 slides showing updated pipeline, real data results, foundation model comparison, cross-validation results, next steps |
| 12-13 (Apr 24-25) | **Buffer + Polish** | Handle unexpected issues; refine visualizations; email team asking for their progress |

### What You Present on April 26

1. "Updated Computational Pipeline — Now Tested on Real LungMAP/Banovich Data"
2. "CONCH Zero-Shot Screening — Metaplasia-Specific Prompts on IPF H&E" (heatmaps)
3. "Cross-Validation — Do AI-Flagged Regions Express Squamous Markers?" (KRT5/KRT14 spatial overlay)
4. "Foundation Model Comparison — CONCH vs. UNI Embeddings" (UMAP clustering)
5. "Quantitative Results" (Spearman correlation, spatial overlap statistics)
6. "Next Steps — What We Need to Proceed" (pathologist validation, full dataset, team coordination)

> [!IMPORTANT]
> **This plan gives you 6 concrete, data-driven slides.** Even if the rest of the team shows nothing, YOU will have demonstrated real progress with real data. Your advisor will be satisfied, and the consortium will see that at least the computational arm is advancing.

---

## Summary: Priority Stack

| Priority | Action | Do Now? |
|----------|--------|---------|
| **#1** | Download GSE250346 + run CONCH on H&E with metaplasia prompts + cross-validate with Xenium keratin markers | ✅ YES — starts today |
| **#2** | Compare CONCH vs UNI vs Virchow2 on same tiles (mini foundation model benchmark) | ✅ If time allows |
| **#3** | Fine-tune a linear probe on pathologist-labeled tiles once labels arrive | Later |
| **Skip** | Knowledge Graph construction | ✗ Not now |
| **Skip** | Full Aim 2 niche analysis (needs team) | ✗ Not now |
| **Skip** | Random forest classifier (needs Aim 2 data) | ✗ Not now |
| **Skip** | SAM segmentation (premature optimization) | ✗ Not now |
