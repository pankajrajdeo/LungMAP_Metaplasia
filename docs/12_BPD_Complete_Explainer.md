# BPD Pipeline: The Complete Story (From First Principles)

## Chapter 1: What Is This Study About?

### The Big Picture

We have an AI classifier trained on **adult IPF (Idiopathic Pulmonary Fibrosis)** lung tissue that can look at a small square of H&E-stained tissue and say: "this looks like fibrosis" or "this looks like preserved alveoli" or "this looks like airway remodeling."

**The question**: Does this adult-trained classifier work on **baby lungs**?

That's what the BPD (Bronchopulmonary Dysplasia) dataset lets us test.

### What Is BPD?

**Bronchopulmonary Dysplasia** is the most common chronic lung disease in infants. It happens when a baby is born too early (premature) and their lungs haven't finished developing. The combination of:

- **Immature lungs** that aren't ready to breathe air
- **Supplemental oxygen** (which is toxic to delicate tissue at high concentrations)
- **Mechanical ventilation** (breathing machines that physically stretch the tiny airways)
- **Inflammation** from infections and immune responses

...damages the developing lung, causing **arrested development**. The alveoli (tiny air sacs for gas exchange) never fully form. Instead of millions of small, thin-walled alveoli, BPD lungs have fewer, larger, simplified airspaces — a hallmark called **"alveolar simplification."**

```
NORMAL LUNG (full term)           BPD LUNG (premature + injury)
┌──────────────────────┐      ┌──────────────────────┐
│ o o o o o o o o o o o│      │                      │
│o o o o o o o o o o o │      │    O       O          │
│ o o o o o o o o o o o│      │       O       O      │
│o o o o o o o o o o o │      │    O       O          │
│ o o o o o o o o o o o│      │       O       O      │
└──────────────────────┘      └──────────────────────┘
Millions of tiny alveoli          Fewer, larger, simplified
(lots of surface area)            airspaces (less surface area)

o = normal alveolus               O = enlarged, simplified sac
```

Importantly, **BPD is NOT the same disease as adult IPF**, even though both affect the lung. IPF is scarring/fibrosis in adult lungs; BPD is arrested development in baby lungs. But they may share some molecular pathways — and that's exactly what we're testing.

---

## Chapter 2: What Is a PDL?

**PDL = "Pediatric Donor Lung"** — it's just an anonymized ID for each infant tissue sample in the study (from the "Human Infant Lung Repository" at Vanderbilt).

There are **17 infants** in this study (PDL001 through PDL017). Here is every single one with their full clinical profile:

```
PDL    GA    Lifespan   DX   Diagnosis / Cause of Death
─────  ────  ─────────  ───  ──────────────────────────────────────────
001    16wk   0 weeks    --   Fetal demise (16wk, not viable)
002    18wk   0 weeks    --   Fetal demise (18wk, not viable)
003    21wk   0 weeks    1    Stillbirth / mild injury
004    23wk   7 weeks    1    Necrotizing enterocolitis (gut infection)
005    24wk   0 weeks    3    Severe prematurity, died at birth
006    24wk   2 weeks    --   Prematurity complications
007    26wk   2 weeks    1    Prematurity, mild injury
008    27wk  16 weeks    2    BPD itself (moderate), died at 4 months
009    28wk   0 weeks    --   Stillbirth
010    34wk   4 weeks    3    Severe disease, late preterm
011    35wk   0 weeks    0    Hypoxic-ischemic encephalopathy (brain)
012    40wk   0 weeks    0    Full-term, non-lung cause of death
013    36wk   0 weeks    0    Group B Strep meningitis (brain infection)
014    29wk   0 weeks    --   CHAOS syndrome (rare airway obstruction)
015    22wk   0 weeks    --   Pulm. hypoplasia + dysplastic kidneys
016    35wk  28 weeks    --   ARB fetopathy-induced BPD (drug injury)
017    28wk  30 YEARS   --   Adult BPD explant (lung transplant age 30)
```

**Key terms:**
- **GA** = Gestational Age (how many weeks pregnant the mother was at birth; full-term = 40 weeks)
- **Lifespan** = how long the baby survived after birth
- **DX** = Disease severity score (0=normal, 1=mild, 2=moderate, 3=severe), assigned by a pathologist looking at the tissue

These range from **16-week fetuses** to a **40-week full-term newborn** to a **30-year-old adult** whose BPD never resolved. That range is critical for understanding the results.

> [!NOTE]
> **DX=0 babies are NOT "healthy controls" in the usual sense.** They are near-term infants who died of NON-lung causes (brain injury, meningitis). Their lungs are normal for their age — they serve as a developmental reference point, not a disease-free control.

---

## Chapter 3: What Is a TMA?

**TMA = Tissue Microarray.** Think of it like a tasting flight of wines, but for tissue.

Instead of imaging each infant's lung on a separate slide (expensive, slow), the researchers **punched a 3mm square** from each baby's lung and arranged all 17 punches onto a **single glass slide** in a grid:

![Tissue Microarray Concept](images/tma_diagram.png)

They made **two adjacent sections** from the same wax block (Slide 1 and Slide 2), so every baby appears on both slides as a **technical replicate**.

```
THE TMA LAYOUT (conceptual)
═══════════════════════════════════════════
║                                         ║
║   ┌─────┐ ┌─────┐ ┌─────┐ ┌─────┐     ║
║   │PDL01│ │PDL02│ │PDL03│ │PDL04│     ║
║   │ 16wk│ │ 18wk│ │ 21wk│ │ 23wk│     ║
║   └─────┘ └─────┘ └─────┘ └─────┘     ║
║   ┌─────┐ ┌─────┐ ┌─────┐ ┌─────┐     ║
║   │PDL05│ │PDL06│ │PDL07│ │PDL08│     ║
║   │ 24wk│ │ 24wk│ │ 26wk│ │ 27wk│     ║
║   └─────┘ └─────┘ └─────┘ └─────┘     ║
║   ┌─────┐ ┌─────┐ ┌─────┐ ┌─────┐     ║
║   │PDL09│ │PDL10│ │PDL11│ │PDL12│     ║
║   │ 28wk│ │ 34wk│ │ 35wk│ │ 40wk│     ║
║   └─────┘ └─────┘ └─────┘ └─────┘     ║
║           ...and so on...               ║
║                                         ║
═══════════════════════════════════════════
               ONE GLASS SLIDE
```

> [!IMPORTANT]
> **The problem**: When we tile this slide for our AI, the tiles just know "I'm from slide 1, position (4532, 7891)." They DON'T know which baby (PDL) they belong to. The cores are packed so tight they're touching. We need to figure out which tiles belong to which baby.

---

## Chapter 4: The Two Imaging Systems (The Registration Problem)

The same tissue was imaged **twice** by **two completely different machines**:

### System 1: H&E Slide Scanner (Aperio CS2)
- Takes a photograph of the stained tissue
- Produces a `.svs` file (gigapixel image)
- Coordinates are in **pixels** (e.g., x=4532, y=7891)
- Resolution: 0.5029 µm per pixel

### System 2: Xenium Spatial Transcriptomics
- Detects individual RNA molecules in the tissue
- Gives each transcript an (x, y) location
- Coordinates are in **micrometers** (e.g., x=3245.7, y=8901.2)
- Also produces "lasso" boundaries drawn by researchers around each baby's tissue core

![Coordinate Registration](images/registration_diagram.png)

```
THE TWO COORDINATE SYSTEMS
══════════════════════════════════════════════════════════════

SYSTEM 1: H&E (SVS)                SYSTEM 2: Xenium (µm)
┌──────────────────┐                ┌──────────────────┐
│ (0,0)──── x →    │                │ (0,0)──── x →    │
│ │                 │                │ │                 │
│ y     ┌────┐     │                │ y    * * *        │
│ ↓     │tile│     │                │ ↓   * * * *       │
│       │    │     │                │      * * *        │
│       └────┘     │                │                   │
│  pixels          │                │  micrometers      │
└──────────────────┘                └──────────────────┘

PROBLEM: The axes are SWAPPED and OFFSET between these systems!

    svs_x  =  xenium_y / 0.5029  +  offset_x
    svs_y  =  xenium_x / 0.5029  +  offset_y
              ─────────                ────────
              axis swap!               translation!
```

> [!NOTE]
> **Why this matters**: Our AI classifier predicted on H&E tiles (SVS pixel coordinates). The Xenium has the gene expression data AND the lasso boundaries that define which core is which PDL. To assign tiles to PDLs, we must convert between these two coordinate systems.

---

## Chapter 5: How We Solved Registration (Step by Step)

### Step 1: Parse the Lasso Boundaries

The Xenium researchers manually drew polygons ("lassos") around each PDL core in Xenium space. These files tell us: "PDL003 on slide 1 is enclosed by this polygon of points."

```
LASSO BOUNDARIES (Xenium µm space)
═══════════════════════════════
                                
   PDL001          PDL002       
   ╭─────╮        ╭──────╮     
   │ ·  · │        │ ·  · │     
   │·    ·│        │·    ·│     
   │ ·  · │        │ ·  · │     
   ╰─────╯        ╰──────╯     
                                
   PDL003          PDL004       
   ╭──────╮        ╭─────╮     
   │ ·  · │        │ ·  ·│     
   │·    ·│        │·   ·│     
   │ ·  · │        │ ·  ·│     
   ╰──────╯        ╰─────╯     

Each polygon is a list of (x,y) points in micrometers.
These tell us WHERE each baby's core is.
```

### Step 2: Find the Transform

We tried every combination of:
- Axis swap vs no swap
- X-flip vs no flip  
- Y-flip vs no flip
- Different (offset_x, offset_y) translations

For each combo, we:
1. Converted all lasso polygons into SVS pixel space
2. Checked how many tiles fell inside a polygon
3. Picked the transform that gave the MOST tiles landing inside SOME polygon

**Winner**: Swapped axes, no flips, with slide-specific offsets.

### Step 3: Assign Each Tile to a PDL

With the correct transform, we check each tile's center coordinate against all lasso polygons using a **point-in-polygon** test:

```
TILE ASSIGNMENT (after coordinate transform)
═══════════════════════════════════════════

SVS pixel space (H&E)
┌──────────────────────────────────────┐
│                                      │
│  ╭── PDL001 ──╮   ╭── PDL002 ──╮   │
│  │ ┌──┐┌──┐   │   │ ┌──┐┌──┐   │   │
│  │ │T1││T2│   │   │ │T5││T6│   │   │
│  │ └──┘└──┘   │   │ └──┘└──┘   │   │
│  │ ┌──┐┌──┐   │   │ ┌──┐       │   │
│  │ │T3││T4│   │   │ │T7│       │   │
│  │ └──┘└──┘   │   │ └──┘       │   │
│  ╰────────────╯   ╰────────────╯   │
│                                      │
│    ┌──┐  ← This tile is BETWEEN     │
│    │T?│    cores = "unassigned"      │
│    └──┘                              │
│                                      │
└──────────────────────────────────────┘

Result: T1,T2,T3,T4 → PDL001
        T5,T6,T7   → PDL002
        T?          → unassigned (in the gap)
```

### Step 4: Validate

We verified the assignment by checking: for each PDL's Xenium transcripts, are the nearest H&E tiles the ones we assigned to that same PDL?

**Result: 26/26 PDL-slide pairs validated. Zero swaps.**

```
FINAL ASSIGNMENT STATS
═══════════════════════
Total tiles:     5,465
Assigned:        3,808 (69.7%)  ← inside a PDL polygon
Unassigned:      1,657 (30.3%)  ← in gaps between cores
Unique PDLs:     14 (out of 17 — 3 PDLs had no tiles on our slide)
```

---

## Chapter 6: What Does the AI Classifier Do?

Our classifier was trained on **adult IPF** tissue. When you give it a 448x448 pixel H&E tile, it outputs one of four labels:

```
THE FOUR CLASSES (trained on adult IPF)

+------------------------+    +------------------------+
| PRESERVED ALVEOLI (PA) |    | FIBROTIC REMODELING(FR)|  
|                        |    |                        |
| Open, thin-walled air  |    | Dense, thick walls     |
| sacs. Normal gas-      |    | with collagen. Scar    |
| exchange tissue.       |    | tissue replacing       |
|                        |    | normal architecture.   |
| What it looks like:    |    | What it looks like:    |
|  o  o  o  o  o         |    |  ########              |
| o  o  o  o  o  o       |    |  ########              |
|  o  o  o  o  o         |    |  ########              |
+------------------------+    +------------------------+

+------------------------+    +------------------------+
| AIRWAY EPITHELIAL      |    | NORMAL AIRWAY (NA)     |
| REMODELING (AER)       |    |                        |
|                        |    | Normal bronchi and     |
| Basal cells (KRT5+)   |    | bronchioles with       |
| crawling over alveolar |    | ciliated epithelium    |
| regions where they     |    | and mucus glands.      |
| don't belong.          |    |                        |
| = "metaplasia"         |    |  ,-----------.         |
|  ~~~~~~~~~~            |    |  |   airway   |         |
|  ~~~~~~~~~~            |    |  `-----------'         |
+------------------------+    +------------------------+
```

### What Are Foundation Models and Why Three?

A **foundation model** is a massive neural network (billions of parameters) trained on millions of pathology images to learn general tissue features. Think of it as a "visual brain" that has seen so many tissue slides it develops an intuition for what different tissues look like.

We use **three different** foundation models as an **ensemble** (like getting three independent expert opinions):

```
THE THREE FOUNDATION MODELS

1. GenBio-PathFM  -- Trained by GenBio AI on diverse pathology
2. H-optimus-1    -- Trained by Bioptimus on 500K+ slides  
3. Virchow2       -- Trained by Paige AI on 3M+ slides

Each model independently produces tissue embeddings
(a 1024-dimensional vector that encodes what the tile "looks like").
We feed these embeddings to our IPF-trained classifier head.

               +-----------+
  H&E tile --> | GenBio    | --> embedding --> classifier --> "PA"
               +-----------+

  Same tile -> | H-optimus | --> embedding --> classifier --> "PA"
               +-----------+

  Same tile -> | Virchow2  | --> embedding --> classifier --> "FR"
               +-----------+

If all 3 agree: HIGH confidence ("unanimous")
If 2/3 agree:   MEDIUM confidence ("majority")
If all differ:   LOW confidence ("ambiguous")
```

> [!NOTE]
> **Why not just use one model?** Because each model has different biases. If all three independently agree, we're much more confident the prediction is real. If they disagree, that tile sits at a morphological boundary where the classification is genuinely uncertain.

---

## Chapter 7: What Is Molecular Validation?

The AI classifier only sees **H&E stain** (tissue appearance). But thanks to Xenium, we also know what **genes** are expressed in those exact locations.

So we can independently check: "If the AI says this tile is Fibrotic Remodeling, are fibrosis-related genes actually expressed there?"

```
MOLECULAR VALIDATION (the independent check)

            H&E IMAGE                    XENIUM TRANSCRIPTS
         (what AI sees)              (independent ground truth)
        +------------+               +------------+
        |            |               |            |
        |  AI says:  |               |  Genes     |
        |  "FR"      |    CHECK -->  |  found:    |
        |            |               |  COL1A1: 5 |
        |            |               |  POSTN: 3  |
        |            |               |  FN1: 2    |
        +------------+               +------------+
                                     
        If COL1A1, POSTN, FN1 are     <-- These ARE fibrosis genes!
        enriched in FR tiles vs          So the prediction is
        non-FR tiles --> VALIDATED!       molecularly confirmed.
```

### How Enrichment Is Calculated

For each of 27 marker genes, we:
1. Transform the Xenium transcript coordinates into SVS pixel space (using the same transform from Chapter 5)
2. For each tile, count all transcripts (quality value >= 20) that fall within its 448x448px footprint
3. Group tiles by their AI-predicted class (PA, FR, AER, NA)
4. Calculate the **enrichment ratio**: mean count in tiles of class X / mean count in tiles NOT of class X

```
ENRICHMENT EXAMPLE (worked):

  Say we have 100 tiles: 60 predicted PA, 30 predicted FR, 10 predicted AER

  Average KRT5 transcripts in AER tiles:     4.2
  Average KRT5 transcripts in non-AER tiles: 2.0
  Enrichment ratio = 4.2 / 2.0 = 2.1x

  Interpretation:
    > 1.5x --> gene IS enriched    --> prediction VALIDATED
    ~ 1.0x --> no enrichment       --> prediction NOT validated
    < 0.8x --> depleted            --> model sees something else entirely
```

### Marker Genes We Test (27 total)

```
MARKER GENES FOR EACH CLASS:

  PA  markers: AGER, SFTPC, SFTPB, SFTPD, HOPX, CLDN18     (AT1/AT2 alveolar)
  FR  markers: COL1A1, COL1A2, COL3A1, POSTN, FN1,          (collagen/ECM)
               FAP, ACTA2, VIM, TGFB1                        (myofibroblast)
  AER markers: KRT5, KRT17, KRT14, TP63, MMP7, MUC5B        (basal/metaplasia)
  NA  markers: FOXJ1, SCGB1A1, SCGB3A2, MUC5AC              (airway epithelial)
  General:     PTPRC (immune), PECAM1 (endothelial), CDH1    (pan-epithelial)
```

---

## Chapter 7.5: How the 3-Model Concordance Works

With 3 models predicting independently on each tile, we classify the **agreement level**:

```
CONCORDANCE CATEGORIES (worked examples)

Tile #1:  GenBio says PA,  H-optimus says PA,  Virchow2 says PA
  --> UNANIMOUS (3/3 agree) --> class = PA, HIGH confidence

Tile #2:  GenBio says FR,  H-optimus says FR,  Virchow2 says PA
  --> MAJORITY (2/3 agree)  --> class = FR, MEDIUM confidence
      (one model disagrees, but majority rules)

Tile #3:  GenBio says PA,  H-optimus says FR,  Virchow2 says AER
  --> NO MAJORITY (all 3 disagree) --> AMBIGUOUS, excluded from analysis
      (this tile sits at a morphological boundary)
```

### Our BPD Results

```
CONCORDANCE BREAKDOWN:
  +-------------------+--------+--------+
  | Category          | Tiles  |    %   |
  +-------------------+--------+--------+
  | Unanimous (3/3)   | 2,095  |  55.0% |  <-- strict, highest confidence
  | Majority  (2/3)   | 1,549  |  40.7% |  <-- one model disagrees
  | Ambiguous (none)  |   164  |   4.3% |  <-- all 3 disagree
  +-------------------+--------+--------+
  | TOTAL assigned    | 3,808  | 100.0% |
  +-------------------+--------+--------+

  Usable tiles at strict threshold:  2,095 (55.0%)
  Usable tiles at relaxed threshold: 3,644 (95.7%)
```

### Why Both Thresholds Matter

```
WHAT WE REPORT:

  1. PRIMARY METRIC: 55% unanimous concordance
     -> This IS the domain shift measurement
     -> In adult IPF tissue, concordance is ~85%
     -> The drop to 55% tells us baby lung looks different from adult
     -> This number quantifies the morphological gap

  2. SECONDARY METRIC: 95.7% at 2/3 majority
     -> Standard ensemble practice in machine learning
     -> Gives us larger sample sizes per PDL for downstream analysis
     -> But includes tiles where one model disagrees (lower confidence)

  3. BOTH are correct and useful:
     -> 55% is the honest domain shift measurement
     -> 95.7% gives better statistical power for per-PDL analysis
     -> The 40.7% majority-only tiles are mostly at class boundaries
        (e.g., immature mesenchyme that looks like both FR and PA)
```

> [!WARNING]
> **We initially reported only the 55% (strict). Then we switched to 95.7% (relaxed). Be transparent about both.** The 55% is the real concordance rate. The majority vote is a valid methodological choice but doesn't make the domain shift disappear. Report both numbers.

---

## Chapter 8: The Results — What the AI Sees in Baby Lungs

### Per-PDL Tile Classification

Here is every infant, sorted by gestational age, with the AI's classification:

```
PDL      GA    Life   DX   Dev. Stage            PA%    FR%    AER%   Notes
─────────────────────────────────────────────────────────────────────────────
PDL001   16wk   0wk   —    Early Canalicular    64.3   22.7   12.1
PDL002   18wk   0wk   —    Early Canalicular    49.1   45.7    5.2
PDL003   21wk   0wk   1    Late Canalicular     72.4   11.2   16.5
PDL004   23wk   7wk   1    Late Canalicular     94.4    4.6    1.0
PDL005   24wk   0wk   3    Late Canalicular     87.3    9.5    3.2
PDL007   26wk   2wk   1    Saccular             75.9   16.0    8.0
PDL008   27wk  16wk   2    Saccular             96.2    2.2    1.6
PDL010   34wk   4wk   3    Saccular             88.4   11.0    0.6
PDL011   35wk   0wk   0    Saccular             35.8   56.7    7.6
PDL014   29wk   0wk   —    Saccular (CHAOS)     95.1    4.5    0.4
PDL013   36wk   0wk   0    Alveolar             58.7   36.9    4.4
PDL012   40wk   0wk   0    Alveolar             56.1   41.3    2.6
PDL016   35wk  28wk   —    Saccular (ARB-BPD)   41.5   20.0   38.5
PDL017   28wk  30yr   —    Saccular (Adult BPD) 10.4   84.8    4.0
```

### The Pattern That Jumps Out

```
FR% vs GESTATIONAL AGE (sorted)
═══════════════════════════════════════════

    16wk (PDL001): ███████████████████████  22.7%
    18wk (PDL002): ██████████████████████████████████████████████  45.7%
    21wk (PDL003): ███████████  11.2%
    23wk (PDL004): █████  4.6%
    24wk (PDL005): ██████████  9.5%
    26wk (PDL007): ████████████████  16.0%
    27wk (PDL008): ██  2.2%
    34wk (PDL010): ███████████  11.0%
    35wk (PDL011): █████████████████████████████████████████████████████████  56.7%  ← DX=0!
    36wk (PDL013): █████████████████████████████████████  36.9%  ← DX=0!
    40wk (PDL012): █████████████████████████████████████████  41.3%  ← DX=0!
    
    28wk (PDL017): █████████████████████████████████████████████████████████████████████████████████████  84.8%
                   ↑ 30-year-old adult with childhood BPD — REAL fibrosis
```

> [!IMPORTANT]
> The "healthiest" babies (DX=0, born near term) have the HIGHEST FR. The sickest babies (DX=3, born very early) have the LOWEST FR. This seems backwards — but it's actually correct.

---

## Chapter 9: Why the "Inverted" Pattern Makes Biological Sense

### Lung Development 101

A baby's lungs go through four stages. Each looks different under the microscope:

![Lung Development Stages](images/lung_development_stages.png)

```
WHAT THE AI CLASSIFIER SEES AT EACH STAGE
═══════════════════════════════════════════════════════════════════════

EARLY CANALICULAR (16-18wk)         LATE CANALICULAR (21-24wk)
┌─────────────────────┐             ┌─────────────────────┐
│ ░░░░░░░░░░░░░░░░░░░ │             │ ░░░  ○  ░░░  ○  ░░░ │
│ ░░░░ tubes ░░░░░░░░ │             │ ░░░ ○○○ ░░░ ○○○ ░░░ │
│ ░░░░░░░░░░░░░░░░░░░ │             │ ░░░  ○  ░░░  ○  ░░░ │
│ ░░░░░░░░░░░░░░░░░░░ │             │ ░░░░░░░░░░░░░░░░░░░ │
└─────────────────────┘             └─────────────────────┘
AI sees: "mostly mesenchyme"        AI sees: "some open spaces" 
→ FR ~23-46%                        → FR ~5-11%, PA ~72-94%

░ = mesenchyme (connective tissue)
○ = developing airspace


SACCULAR (26-35wk)                  ALVEOLAR (36-40wk)
┌─────────────────────┐             ┌─────────────────────┐
│  ○○○○ ░░ ○○○○ ░░    │             │ ○ ██ ○ ██ ○ ██ ○ ██ │
│  ○○○○ ░░ ○○○○ ░░    │             │ ██ ○ ██ ○ ██ ○ ██ ○ │
│  ░░░░ ░░ ░░░░ ░░    │             │ ○ ██ ○ ██ ○ ██ ○ ██ │
│  ○○○○ ░░ ○○○○ ░░    │             │ ██ ○ ██ ○ ██ ○ ██ ○ │
└─────────────────────┘             └─────────────────────┘
AI sees: "big open sacs             AI sees: "THICK WALLS between 
+ variable septa"                   small alveoli" 
→ FR 2-16%, PA 76-96%              → FR 37-57%, PA 56-59%

░ = loose mesenchyme                ██ = MATURE, THICK SEPTA  
○ = saccular airspace               ○ = small alveoli

                    ADULT IPF FIBROSIS
                    ┌─────────────────────┐
                    │ █████████████████████ │
                    │ █████████████████████ │
                    │ ██ ○ ██████████████ ██ │
                    │ █████████████████████ │
                    └─────────────────────┘
                    Real fibrosis: dense scar tissue
                    → FR >80%
                    
                    ██ = collagen-rich scar
```

### The Key Insight

**Mature neonatal septa** (in a 40-week term baby) and **adult fibrotic tissue** look remarkably similar under H&E:
- Both have thick, dense interstitial tissue
- Both are rich in collagen and extracellular matrix
- Both have spindle-shaped mesenchymal cells

The AI was never taught the difference between **"normal developmental thickness"** and **"pathological scarring."** Both are pink, dense, and cellular on H&E.

### The Statistical Proof

We computed Pearson correlations between the AI's predictions and clinical variables across the scored PDLs:

```
STATISTICAL CORRELATIONS

  Metric                       r         p-value   Direction
  -------------------------   ------    --------   ----------------------
  FR%  vs Gestational Age     +0.760    0.017 *    FR INCREASES with GA
  FR%  vs Disease Score       -0.729    0.026 *    FR DECREASES with disease
  PA%  vs Gestational Age     -0.624    0.073      PA decreases with GA
  PA%  vs Disease Score       +0.762    0.017 *    PA INCREASES with disease
  FR%  vs Life Span           -0.568    0.110      trend, not significant

  * = statistically significant (p < 0.05)
```

> [!IMPORTANT]
> **The strongest correlation is FR% vs Gestational Age (r=0.760).** The classifier sees "fibrotic remodeling" in mature lung tissue not because it IS fibrotic, but because **mature neonatal mesenchyme morphologically resembles adult fibrosis on H&E**.

### What Is the DX Score? (From the Paper)

The paper describes DX scoring in the Methods section:

> *"A cumulative score of disease took into context the degree of acute/subacute injury (hyaline membranes, inflammation, hemorrhage), alteration of alveolar architecture (hyperinflation, simplification) and degree of chronic remodeling (increased lobular smooth muscle, fibrosis). Scoring: 0 = no findings; 1 = mild; 2 = moderate; 3 = severe."*

Key: DX primarily captures **neonatal lung injury** (alveolar simplification, inflammation). It does NOT primarily measure adult-type fibrosis.

### The DX Score Confound

```
WHY FR AND DX ARE INVERSELY CORRELATED

  In this cohort, GA and DX are inversely related:

  DX=0 babies = TERM (GA 35-40wk), died of NON-lung causes
    -> normal mature lungs -> THICK SEPTA -> AI sees "FR!"

  DX=3 babies = very PRETERM (GA 24-28wk), severe lung disease
    -> simplified, underdeveloped lungs -> THIN SEPTA -> AI sees "PA!"

  The correlation chain:
    Higher GA -> more mature septa -> more "FR" -> lower DX
    Lower GA  -> simpler airspaces -> more "PA" -> higher DX

  FR% --- r = +0.760 ---> Gestational Age     (p = 0.017)
  FR% --- r = -0.729 ---> Disease Score        (p = 0.026)
       These are the SAME underlying correlation,
       just flipped because GA confounds DX in this cohort!

  CONCLUSION: FR tracks MATURITY, not DISEASE!
```

---

## Chapter 10: The Five Key Biological Findings

### Finding 1: PDL017 — The Proof the Classifier Works
```
PDL017: GA=28wk, survived to age 30, lung transplant for severe BPD
Result: 84.8% FR

THIS IS REAL FIBROSIS. When the tissue IS adult, the classifier 
detects adult-type fibrosis correctly. This validates the entire method.
```

### Finding 2: PDL016 — ARB Fetopathy Shows Epithelial Remodeling
```
PDL016: GA=35wk, survived 28wk, ARB (drug) fetopathy-induced BPD
Result: 38.5% AER  <- only donor with high AER!

The drug-induced BPD may activate epithelial remodeling pathways
shared with adult IPF metaplasia.
```

This connects to published literature: **Sucre et al. 2018** (reference 26 in the paper) found *"A Shared Pattern of Beta-Catenin Activation in Bronchopulmonary Dysplasia and Idiopathic Pulmonary Fibrosis"* in the American Journal of Pathology. BPD and IPF share Wnt/Beta-catenin signaling. Our AI may be detecting the downstream morphological consequence of that shared pathway in PDL016.

### Finding 3: Marker Gene Enrichment Is SCRAMBLED in Baby Lungs
```
ENRICHMENT PATTERN (actual data — NOT what IPF predicts):

  AER markers:                    Expected in AER?    Actual peak class?
  ────────────────────────────────────────────────────────────────────
  KRT5:   0.25× in AER tiles       ❌ DEPLETED        PA (2.39×)  ❌
  KRT17:  0.85× in AER tiles       ❌ NOT enriched     PA (1.99×)  ❌
  KRT14:  0.97× in AER tiles       ❌ NOT enriched     PA (1.61×)  ❌
  MMP7:   2.20× in AER tiles       ✅ ENRICHED         AER (2.20×) ✅

  FR markers:                     Expected in FR?     Actual peak class?
  ────────────────────────────────────────────────────────────────────
  COL1A1: 0.90× in FR tiles        ❌ NOT enriched     AER (1.20×) ❌
  POSTN:  1.01× in FR tiles         ❌ NOT enriched     NA (3.50×)  ❌*
  FAP:    1.02× in FR tiles         ❌ NOT enriched     NA (2.06×)  ❌*
  
  (* NA class has only 3 tiles — these ratios are unreliable)

  PA markers:                     Expected in PA?     Actual peak class?
  ────────────────────────────────────────────────────────────────────
  AGER:   1.22× in PA tiles        ✅ Enriched (modest) PA (1.22×) ✅
  SFTPC:  1.07× in PA tiles        ~ Barely enriched    NA (2.03×) ❌*

SCORECARD: Only 2/8 key markers peak in their expected class.
The adult-trained labels DO NOT correspond to neonatal molecular biology.
```

> [!WARNING]
> **CORRECTION:** We initially reported "KRT5 is 2.1× enriched in AER tiles" — this was WRONG. KRT5 is 2.39× enriched in **PA** tiles, not AER tiles. In neonatal lung, basal cells expressing keratins are in the developing airway tree, which the classifier reads as "preserved alveoli" (thin-walled, open structures).

### Finding 4: FR Does NOT Equal Fibrosis in Babies
```
FR marker enrichment in tiles the AI calls "FR":
  POSTN:  only 1.01x enriched  (essentially no enrichment)
  COL1A1: only 0.90x enriched  (not enriched at all!)
  ACTA2:  only 1.11x enriched  (weak)
  FAP:    only 1.02x enriched  (not enriched at all!)

The "fibrotic" tiles in baby lungs DON'T express fibrosis genes.
The AI detects MORPHOLOGICAL similarity (thick septa)
without the MOLECULAR signature of real fibrosis.
```

> [!TIP]
> This is actually a **stronger result** than if FR had correlated with DX. It shows the classifier learned adult fibrosis morphology so specifically that it can distinguish term mesenchyme (which resembles fibrosis) from preterm simplified lung (which doesn't). And PDL017 (the adult) proves the classifier is not broken. It just needs adult tissue to detect adult-type fibrosis.

### Finding 5: Domain Shift Quantified
```
3-model unanimous concordance: 55%
  → 45% of tiles, the 3 AI models DISAGREE
  → This measures how much baby morphology differs from adult IPF
  → The 55% number IS the finding — it quantifies cross-disease transfer
```

---

## Chapter 11: Complete Pipeline Summary

```
THE ENTIRE BPD PIPELINE (what we built)
═══════════════════════════════════════════════════════════════════════

STEP 1: TILING (already done)
  SVS whole-slide images → 5,465 tiles (448×448px each)
  
STEP 2: INFERENCE (already done on GPU)
  5,465 tiles × 3 models → predictions per tile
  
STEP 3: REGISTRATION (what we solved)              ← THE BLOCKER
  Xenium lasso coordinates → SVS pixel space
  Point-in-polygon test → assign tiles to PDLs
  
  INPUT:  slide1_coordinates.csv (lasso polygons)
          slide2_coordinates.csv
          tile metadata (x, y in SVS pixels)
  OUTPUT: bpd_tile_pdl_assignments.csv
          3,808 tiles → 14 PDLs

STEP 4: CLINICAL METADATA
  GEO SOFT format → gestational age, life span, DX score per PDL
  OUTPUT: bpd_pdl_metadata.csv

STEP 5: MOLECULAR VALIDATION
  For each assigned tile:
    Load Xenium transcripts → transform to SVS space
    Count marker genes inside tile footprint
    Compare across predicted classes
    
  OUTPUT: bpd_tile_marker_counts.csv      (3,808 tiles × 27 genes)
          bpd_class_marker_enrichment.csv (enrichment ratios)
          bpd_concordance_table.csv       (3-model agreement)
          bpd_pdl_burden_vs_dx.csv        (per-PDL burden + clinical)

STEP 6: INTERPRETATION
  FR correlates with gestational age (r=0.76, p=0.017)
  FR inversely correlates with disease score (r=-0.73, p=0.026)
  → Classifier detects mesenchymal maturity, NOT fibrosis
  → Adult BPD explant (PDL017) validates the method
  → AER molecular validation is SCRAMBLED: keratins peak in PA, not AER; only MMP7 is correct
```

---

## Chapter 12: Files We Created

```
outputs/BPD_GSE297945/molecular_validation/
├── bpd_tile_pdl_assignments.csv       ← Which tile → which baby
├── bpd_xenium_to_svs_transforms.json  ← The coordinate math
├── bpd_pdl_metadata.csv               ← Clinical info per baby
├── bpd_concordance_table.csv          ← 3 AI models agree/disagree
├── bpd_tile_marker_counts.csv         ← Gene counts per tile
├── bpd_class_marker_enrichment.csv    ← Do genes match predictions?
├── bpd_pdl_burden_vs_dx.csv           ← FR% per baby vs disease
├── registration_qc_slide1.png         ← Visual check: tiles on cores
├── registration_qc_slide2.png
└── plots/
    ├── bpd_concordance_distribution.png
    ├── bpd_marker_enrichment_heatmap.png
    └── bpd_burden_vs_dx_score.png

src/
├── gse297945_whole_tma_tiling.py      ← Whole-slide / whole-TMA tiling defaults for BPD
├── bpd_tile_registration.py           ← Solves the coordinate transform
├── bpd_molecular_validation.py        ← Counts genes + computes enrichment
└── bpd_generate_validation_plots.py   ← Summary plots from molecular_validation outputs
```

---

## TL;DR — One Paragraph

We took an AI classifier trained to detect lung fibrosis in **adults** and applied it to tissue from **17 infants** at different stages of lung development. To do this, we first had to solve a coordinate registration problem (mapping between H&E pixel space and Xenium micron space) so we could assign each of the 3,808 H&E tiles to the correct infant donor. The key finding is that the classifier detects **lung maturity** (thick neonatal septa), not actual fibrosis — confirmed by the fact that "fibrotic" tiles in babies lack fibrosis gene expression. The one adult sample (a 30-year-old whose childhood BPD never resolved) correctly registers as 85% fibrotic, proving the classifier works on adult tissue. The 55% 3-model concordance rate quantifies the morphological gap between adult and neonatal lung.

---

**See also:** [Documentation index](README.md) · [9_Complete_Project_Story.md](9_Complete_Project_Story.md) · [11B_Cross_Disease_Summary.md](11B_Cross_Disease_Summary.md)
