# Advisor Feedback — Distilled from Driving Discussion

> **Participants:** Dr. Bruce Aronow (PI, CCHMC), Dr. Surya Prasath (CCHMC), Pankaj Rajdeo
> **Date:** April 26, 2026
> **Context:** Recorded during a car ride (Ohio → Pittsburgh), discussing the LungMAP Metaplasia project ahead of a consortium meeting. Transcript was heavily mixed with EV charging debates, navigation, and driving noise. This document extracts ONLY the scientific content.

---

## The Single Most Important Piece of Feedback

### 🔴 You MUST Frame the Problem as AIRWAY vs. PARENCHYMA

This was Bruce's central, repeated point. He said it multiple times and it is the **one thing he wants you to fix** in your presentation and narrative:

**The problem, in plain English:**

When you say "squamous metaplasia," there are **two completely different biological phenomena** that go by similar names, and you are conflating them in your presentation:

#### 1. Squamous Metaplasia in AIRWAYS (Proximal)

This is what **Viral Shah and Jayaraj Rajagopal** at MGH are experts in. It's what happens in the breathing tubes:
- Normal airway has ciliated columnar cells, goblet cells, basal cells (KRT5+)
- In metaplasia, the differentiated cells (ciliated, goblet) are LOST
- What remains is a **dominant KRT5-high basal cell population** — the normal stem cell of the airway, but now it's taken over because the differentiated cells above it are gone
- This is "loss of airway differentiation"
- The KRT5+ basal cell is **not abnormal in the airway** — it's a NORMAL resident. What's abnormal is the **proportion** — it dominates because everything else is gone
- The Visium/Xenium markers work fine here because you're just highlighting the remaining basal cells

**Bruce's quote:** *"That's loss of differentiation in the airway. The markers of that — the KRT5 high, KRT17 — that's absolutely true, that's why the Visium works fine to highlight the aberrant basaloid regions that are compromising normal architecture."*

#### 2. Squamous Metaplasia in PARENCHYMA (Distal/Alveolar)

This is what **your data actually shows** (IPF dataset from Banovich). It's a completely different phenomenon:
- In the distal lung (alveolar parenchyma), there are NO normal KRT5+ basal cells — that cell type doesn't belong there
- Yet in IPF, you see **KRT5−/KRT17+ "aberrant basaloid" cells** appearing in the parenchyma
- These cells are NOT the same as airway basal cells migrating down — they are a **mystery cell type** that has undergone some kind of conversion/transdifferentiation
- Something (unknown cell of origin) goes through a state transition → loses normal distal epithelial programming → ends up resembling the squamous/basaloid phenotype → KRT5−/KRT17+ state
- The **origin of these cells is unknown** — that's the core scientific question

**Bruce's quote:** *"When we say squamous metaplasia in the parenchyma, we're talking about a conversion of some other MYSTERY cell type into what is a very similar cell as to what occurs in the airway metaplasia-dominant uniform cell type... It's not the stem cells of the airway. It's something else that goes into a state that then leads to the loss of distal vs. proximal epithelial programming and then end-states into this KRT5-17 low state."*

#### What Bruce Wants You To Do

1. **DON'T** spend a lot of time on detailed airway biology (mucociliary escalator, goblet cells, etc.) — you can mention it briefly
2. **DO** quickly set up: *"Here's what happens in airways (known). Here's what happens in parenchyma (mystery). Our data is parenchymal."*
3. **Frame the scientific question as:** "How do aberrant basaloid cells originate in the parenchyma? Can we use what we know from airway metaplasia to understand the parenchymal phenomenon? Can we identify these regions more accurately using AI + spatial transcriptomics?"
4. This is **NOT a big change** to your pipeline — it's a **framing/presentation change** that makes the logic clearer for the audience

**Bruce's quote:** *"It's not that much of a change of what you have. But it just lays out the logic so that now we can go from airway to parenchyma and think without constraining the problem to everything we learned in airway — that's not the situation in parenchyma."*

#### The Difference, Visually

![Airway metaplasia vs Parenchymal aberrant basaloids](./images/airway_vs_parenchyma.png)

#### The Difference, In Plain English

Think of it like this. Your lung has two completely different neighborhoods:

- **The Airways** = the breathing tubes (like hallways in a building). These have a natural "janitor" cell called the **KRT5+ basal cell** that lives there full-time. When the airway gets damaged (by smoking, infection, etc.), the specialized cells above the janitor (the ciliated cells that sweep mucus, the goblet cells that make mucus) die off. The janitor is the only one left, so it multiplies and takes over the whole hallway. That's **airway metaplasia** — a janitor doing janitor things, just too many of them. We understand this well. Viral and Jay Rajagopal at MGH are experts on this.

- **The Parenchyma** = the tiny air sacs deep in the lung (like the individual rooms in the building). These rooms have their OWN specialized cells (AT1 for gas exchange, AT2 for surfactant) but **no janitor — the KRT5+ basal cell doesn't live here**. Yet in IPF, mystery cells that LOOK like janitors (KRT5−/KRT17+ "aberrant basaloids") suddenly show up in these rooms. Nobody knows where they came from. Did a room cell transform into a janitor? Did a janitor migrate from the hallway? Did something from the blood settle here? **That's the mystery.** And **that's what your AI is detecting** in the Banovich IPF parenchymal tissue.

Both neighborhoods end up with similar-looking cells (KRT+ basaloid), but the **origin story** is completely different — and the parenchymal one is the unsolved scientific question.

---

## Other Major Feedback Points

### 1. 📊 You Are Statistically Underpowered (But That's OK for a Pilot)

Bruce's first reaction after hearing the setup:

> *"First of all, you are statistically way underpowered."*

**What he means:** 42 samples / 35 donors with 6-fold cross-validation is a small dataset for training and validating a tissue classifier. The results are promising, but you can't make strong generalization claims from this sample size alone.

**His recommended framing:** This is a **pilot study** / **proof of concept**. Say it explicitly. The real validation comes from scaling to the 282-sample dataset.

> *"It is a limited pilot for now... Tell us what you have of full slide images, then we're talking."*

### 2. 🔲 Use Overlapping Patches (You're Leaving Information on the Table)

Bruce specifically asked about overlapping vs. non-overlapping tiles:

> *"Remember I told you something about overlapping versus non-overlapping patches? These are non-overlapping patches. So that means you haven't caught all the information from H&E alone yet. It's a good start but you need to do overlapped patches. Because the models you are trying are all foundation level models. The more overlapped patches, the more information you provide, better for the models."*

**What he means:** With non-overlapping 448×448 tiles, you miss features that fall at tile boundaries. Sliding-window extraction with 50% overlap would capture boundary-spanning features and provide ~4× more training examples. Foundation models benefit from this because they learn from all possible sub-regions.

**Action:** Implement overlapping tile extraction (e.g., stride=224 with tile_size=448) as a pipeline improvement. This is a straightforward change to `src/preprocessing/tile_extraction.py`.

### 3. 🏷️ Be EXTREMELY Explicit About Sample Types

Both Bruce and Prasath were confused multiple times about what "sample" means in your narrative:

> *"You need to be really explicit about that."*
> *"When you say samples, you're starting to talk about what's on the TMA… be just very explicit."*

**The confusion:** You use "sample" to mean three different things:
1. A **TMA core** (3–5mm punch on the TMA slide)
2. A **per-sample registered H&E TIFF** (the individual donor image downloaded from GEO)
3. A **donor/patient** (the biological individual)

**What they want:** Create a **clear sample type hierarchy** in your presentation:
```
Donor (n=35 unique patients)
  └── Sample (n=45 tissue cores from those donors, some paired LA/MA)
        └── TMA position (these 45 were arrayed onto 5 TMA slides)
        └── Per-sample registered H&E TIFF (42 of 45 available on GEO)
              └── Tiles (50–500 per sample, 8,879 total)
```

### 4. 📐 Document Physical Dimensions

Prasath asked repeatedly about physical slide dimensions:

> *"Per patient, how many square millimeters do you have?"*
> *"What's the total square millimeter size that is there for analysis per patient?"*

**What he means:** A pathologist typically wants **≥10 square centimeters** of tissue per patient (multiple 1cm × 3cm sections from different lung regions). TMA cores are only ~0.06 cm² each. He wants you to:
1. Record the physical (mm × mm) dimensions of each per-sample registered H&E TIFF
2. Calculate total tissue area per donor
3. Acknowledge the tissue adequacy limitation

**Action:** Add a data table with per-sample physical dimensions. This is in the TIFF metadata (can be calculated from pixel dimensions × pixel size).

### 5. 🧬 Viral Shah and the Airway vs. Parenchyma Question (More Nuanced Than Bruce Thinks)

Bruce pointed out something about Viral's email:

> *"As soon as he said 'airway metaplasia,' he didn't understand exactly what you're looking at."*

**Bruce's interpretation:** Viral and Jay Rajagopal are airway biologists, so when Viral says "airway squamous metaplasia," he's thinking about the proximal airway problem and not the parenchymal aberrant basaloid phenomenon that your IPF data actually captures.

**However, this interpretation is partially unfair to Viral.** See [Section 8 below](#8-critical-nuance-bruce-is-partially-misreading-viral) for a detailed cross-reference of what Viral actually wrote vs. what Bruce assumed.

**The factual point Bruce is correct about:** Your data (42 IPF tissue sections) is overwhelmingly distal lung parenchyma — alveoli, fibrotic zones, and aberrant basaloid cells. The pathologist annotated "remodeled_epithelium" and "microscopic_honeycombing" — these are parenchymal features. Your AI classifier is finding **parenchymal** remodeling, which is scientifically more novel because the cellular origin of KRT5−/KRT17+ cells in the parenchyma is unknown.

**The presentation advice is still valid regardless:** Frame the distinction clearly for the audience — even if Viral already understands it, the broader group may not.

### 6. 🗂️ The 282-Sample Dataset Is the Real Prize

Bruce and Prasath got excited when you mentioned access to 282 samples from Banovich:

> *"282, that's what you should work on. Tell us what you have of full slide images, then we're talking."*

**What they mean:** The 42-sample pilot is nice, but if you have access to 282 full-slide images (100 BPD + 182 IPF) with paired Xenium, that's where the real statistical power comes from. They want you to:
1. Show them the S3 data access after the trip
2. Clarify: are these whole-slide images or TMA-level images?
3. If whole-slide, this transforms the project from "pilot" to "definitive study"

### 7. 🔬 What the Pathologist Was Asked to Do Is Unusual

Bruce made an important point about the pathologist annotations:

> *"You're asking them to do a task that is not what they normally do. A pathologist would never make a diagnosis from a TMA slice."*

**What he means:** Clinical pathologists look at multiple large sections (1cm × 3cm each) from different lung regions. They see the big picture. Annotating 3–5mm TMA cores with 25 tissue labels is an artificial, research-specific task that doesn't match clinical practice. The annotations are still valuable, but you should acknowledge this limitation.

**His recommendation:** If possible, get the **original pathology reports** for the 35 donors. These would tell you what the pathologist saw on the full surgical specimens and give clinical context that the TMA annotations can't provide.

---

## Summary: What Bruce Said Is Good

Bruce was very clear that the pipeline itself is excellent:

> *"This is all great. The markers for epithelial remodeling were present in those regions. That was excellent."*
> *"It great, it fucking radiantly great."*
> *"You did everything right there. That's absolutely fine."*

His critique is entirely about **framing and presentation**, not about the computational work itself.

---

## Action Items for Presentation

| Priority | Action | Status |
|----------|--------|--------|
| 🔴 **1** | Restructure narrative: Airway metaplasia (known, brief) → Parenchymal aberrant basaloids (mystery, your data) | To do |
| 🟡 **2** | Create explicit sample type hierarchy (Donor → Sample → TMA → Tiles) | To do |
| 🟡 **3** | Add physical dimension table for per-sample H&E TIFFs | To do |
| 🟡 **4** | Frame as "pilot study" with clear scaling path to 282 samples | To do |
| 🟢 **5** | Implement overlapping tile extraction | Future work |
| 🟢 **6** | Investigate 282-sample S3 data (show Bruce/Prasath after trip) | Future work |
| 🟢 **7** | Request original pathology reports for IPF donors | Future work |

---

## 8. 🔍 Critical Nuance: Bruce Is Partially Misreading Viral

After cross-referencing Viral's actual emails with Bruce's critique, there is strong evidence that Bruce **underestimated Viral's understanding** of the problem. This section documents the evidence so you can navigate both advisors' perspectives intelligently.

### What Bruce Claimed

Bruce said: *"As soon as he said airway metaplasia, he didn't understand exactly what you're looking at."* He concluded that Viral is confined to airway thinking and doesn't grasp the parenchymal biology.

### What Viral Actually Wrote (The Evidence)

#### Evidence 1: Viral put "squamous metaplasia" in quotation marks

Viral's exact words: *"There is a gap in actually defining the spectrum of airway **"squamous metaplasia"**"*

The quotation marks around "squamous metaplasia" are deliberate. He's flagging that the term is imprecise and being used as a placeholder because no better terminology exists. This is NOT someone blindly applying an airway concept — this is someone acknowledging terminological inadequacy.

#### Evidence 2: Viral explicitly said the existing definition doesn't exist

> *"Something to discuss with our mentors and potentially the rest of the group is to use this data/pilot approach to **create a definition** (based on both pathology and gene expression) for the spectrum of what we are seeing. **Clearly, one does not exist.** So this description is necessary."*

This is the **exact same insight** Bruce is pushing for — the phenomenon needs a new name/definition. Viral reached this conclusion independently. He's not stuck in airway thinking; he's acknowledging the airway framework is insufficient.

#### Evidence 3: Viral's iterative workflow shows learning, not rigidity

| Step | What They Tried | Result |
|------|----------------|--------|
| 1 | Look at H&E without gene scores | **Failed** — too hard to see with naked eye |
| 2 | "Airway" gene score to find airway regions | **Failed** — "didn't work as well because there is a spectrum of abnormalities" |
| 3 | Squamous gene score (KRT5, KRT17, EREG, S100A9, etc.) | **Better** — identified highest-yield regions |
| 4 | Pathologist evaluation of gene-score-highlighted regions | **Ongoing** — "significant variability across the disease spectrum" |

Viral **tried** the simple airway approach → it FAILED → he PIVOTED to a broader squamous signature. That's scientific learning, not a blind spot. Someone stuck in "airway thinking" would have kept pushing the airway gene score.

#### Evidence 4: Viral already knows this pathology is unusual

In an earlier email, Viral wrote: *"We're still identifying the regions of interest. This is because **the pathology we are looking for is not typically annotated by pathologists and requires re-evaluation**."*

This is Viral explicitly saying this is a novel pathological entity that doesn't fit existing classification schemes — the same point Bruce was making about the parenchymal phenomenon being a mystery.

#### Evidence 5: Viral's squamous gene score actually works IN the parenchyma

Viral's gene score (KRT5, KRT17, KRT6A, TP63, EREG, S100A9) is NOT specific to airway basal cells. Your own Xenium validation proved that these markers light up in **AI-predicted parenchymal AER tiles** — the very regions Bruce says are "not airway." If Viral's gene score only captured airway biology, it would NOT validate in the distal lung parenchyma. But it does, because Viral designed it to capture the broader squamous/basaloid phenotype.

### The Verdict

| Claim | Assessment |
|-------|------------|
| "Viral doesn't understand what you're looking at" | **Partially wrong.** Viral acknowledges the terminology is inadequate, his workflow shows he learned that simple airway markers fail, and his gene score works in parenchyma. |
| "Your data is parenchymal, not airway" | **Correct.** The IPF Banovich tissue sections are overwhelmingly distal lung. This factual point is valid. |
| "Frame it as airway vs. parenchyma" | **Good advice regardless.** Whether Viral gets it or not, the broader audience needs this distinction clearly laid out. |
| "The origin of aberrant basaloids in parenchyma is the core mystery" | **Correct and important.** This is the right scientific question to frame. |

### What's Actually Happening: Both Teams Are Converging

```
Viral's Approach (MGH):                  Your Approach (CCHMC):
─────────────────────────                ─────────────────────────
Molecules → Morphology                   Morphology → Molecules

1. Define squamous gene score            1. Train AI on H&E morphology
2. Find where genes light up             2. Find where AI predicts AER
   in Xenium                                on full tissue
3. Send pathologist to THOSE             3. Map AI predictions into
   regions on H&E                           Xenium space
4. Pathologist validates                 4. Count transcripts there

Result: Gene-guided regions              Result: AI-guided regions
        that need pathology                      that are molecularly
        confirmation                             confirmed

         ↓                                        ↓
         └──────────── SAME REGIONS ──────────────┘
```

Your email to Viral captured this perfectly: *"The two approaches converge from opposite directions — your score goes molecules → morphology, while the AI goes morphology → molecules — and both highlight the same biology."*

This bidirectional convergence is the **strongest result** of the entire project. Bruce didn't fully appreciate it because he wasn't in the email thread.

### How to Handle This Diplomatically

**Don't pick sides.** Both advisors are giving you valuable input:

| Source | What to Take | What to Be Careful About |
|--------|-------------|-------------------------|
| **Bruce** | Frame presentation as airway (known) → parenchyma (mystery). Call this a pilot. Document tissue dimensions. | Don't parrot his claim that Viral "doesn't get it" — Viral's emails contradict this. |
| **Viral** | His gene score is your molecular ground truth. The convergence of approaches is the killer result. He's proposing to create the new definition you need. | Don't assume he fully understands your computational methods yet — explain the pipeline clearly when you meet. |

**When presenting to the Pilot group (with both Bruce and Viral present):**
1. Use Bruce's framing (airway vs. parenchyma distinction) — it genuinely helps the audience
2. Credit Viral's squamous gene score as the molecular anchor that validates your AI predictions
3. Present the convergence as the central result — two independent approaches finding the same biology
4. Frame the open question as: *"Can we use this converging evidence to define the spectrum of epithelial remodeling across both airway and parenchyma?"*
5. This way both advisors feel heard, and the science is correctly positioned

---

## Bruce's Core Message in One Sentence

> **Your AI pipeline is great. Your results are great. But you need to frame the biology as: "Aberrant basaloid cells appear in the lung parenchyma (not the airway) in IPF, their origin is unknown, and our AI+Xenium pipeline can find and molecularly characterize these mystery regions — which is the first step toward understanding where they come from."**

---

## The Full Picture in One Sentence

> **Bruce is right about the framing, but wrong about Viral. Take the presentation advice (airway vs. parenchyma), but don't underestimate your collaborator — Viral is converging on the same insight from the molecular side, and the fact that your two independent approaches find the same biology is the most publishable result you have.**
