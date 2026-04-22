# Foundation Model Selection — LungMAP Metaplasia

> **Purpose:** Select tile-level encoders for the IPF remodeling classification benchmark
> **Last updated:** April 2026
> **Status:** Internal planning document

---

## The Decision

**4 tile-level encoders. Same tiles, same split, same linear head.**

| Model | Role | Lab | Params | Embed dim | Published | Access |
|---|---|---|---|---|---|---|
| **CONCH** | Zero-shot + supervised | MahmoodLab | 86M | 512 | *Nat Med* 2024 | Gated |
| **UNI2-h** | Lead supervised encoder | MahmoodLab | 681M | 1536 | *Nat Med* 2024 | Gated |
| **Virchow2** | Independent supervised encoder | Paige/MSK | 632M | 2560 | arXiv 2024 | Gated |
| **OpenMidnight** | Open reproducibility baseline | Sophont/MedARC | 1.1B | 1536 | Blog 2025 | Open |

Optional 5th: **H-optimus-1** (Bioptimus, ViT-G/14, 1.1B params, gated). Adds a third independent lab.

---

## Why Each Model

### CONCH (MahmoodLab)
- **Unique capability:** Vision-language model — the only tile encoder that can do zero-shot text queries ("is this metaplasia?", "fibrotic tissue", "normal alveoli") with no training at all
- Architecture: ViT-B/16 with CoCa contrastive-captioning objective
- Trained on: 1.17M image-caption pairs from pathology textbooks, papers, and educational sources
- Published: *Nature Medicine* 2024, peer-reviewed
- Why not CONCH v1.5: v1.5 is not yet published. Use v1 for the paper — it's peer-reviewed and the zero-shot capability is identical in design

### UNI2-h (MahmoodLab)
- **Why lead encoder:** Strongest on HEST benchmark (0.414), which tests gene-expression prediction from histology — the closest published benchmark to your H&E → spatial-transcriptomics task
- Architecture: ViT-H/14 with DINOv2 self-supervised objective
- Trained on: 200M+ tiles from 350K+ H&E/IHC slides from Mass General Brigham
- Published: *Nature Medicine* 2024, peer-reviewed
- Training data includes non-cancer tissue from a general academic hospital — likely the best non-neoplastic tissue representations of the group

### Virchow2 (Paige AI / MSK)
- **Why include:** Independent lab (not Mahmood), largest training dataset, multi-magnification training
- Architecture: ViT-H/14 with modified DINOv2 (KDE regularizer, extended context translation)
- Trained on: 2.0B tiles from 3.1M WSIs from Memorial Sloan Kettering
- Published: arXiv 2024 (not peer-reviewed in journal, but widely cited)
- Multi-magnification (5x, 10x, 20x, 40x) — potentially captures both cellular detail and tissue architecture
- Caveat: MSK is a cancer center, so the training data skews heavily neoplastic

### OpenMidnight (Sophont / MedARC)
- **Why include:** Fully open (weights + code + training pipeline), no gated access, strong average benchmark, reproducibility control
- Architecture: ViT-G/14 (1.1B params) initialized from pretrained DINOv2-Giant, then fine-tuned on pathology
- Trained on: 12K TCGA slides (public), H&E only, 32 cancer types
- Published: Blog post Nov 2025 — **not peer-reviewed**
- **Caveats:**
  - Self-reported benchmarks (0.775 average on eva+HEST)
  - **Weakest of top models on HEST** (0.390 vs UNI2-h's 0.414) — the sub-benchmark most relevant to your spatial-transcriptomics work
  - Trained exclusively on TCGA cancer slides — no non-neoplastic tissue
  - Not yet validated by an independent group on non-cancer tasks

---

## What We Explicitly Exclude

### Slide-level / multimodal frameworks (wrong comparison)

| Model | Why exclude |
|---|---|
| TITAN | Slide-level aggregator over CONCH embeddings. Not a tile encoder |
| PRISM | Slide-level Perceiver + BioGPT decoder. Not a tile encoder |
| CHIEF | WSI-level classification with text. Not a tile encoder |
| ABMIL models | Slide-level MIL classifiers. Not base patch encoders |

These operate on whole-slide inputs. Your Aim 1 is tile-level ROI classification — using these as comparators would be an apples-to-oranges comparison.

### Superseded versions

| Model | Why exclude |
|---|---|
| UNI (v1) | Superseded by UNI2-h. Same lab, strictly improved |
| Virchow (v1) | Superseded by Virchow2. Same lab, strictly improved |
| CONCH v1.5 | Not yet published. Use CONCH v1 for a peer-reviewed citation |

### Specialized / wrong modality

| Model | Why exclude |
|---|---|
| KRONOS | Spatial proteomics (CODEX/MIBI). Not H&E |
| hest-tissue-seg | Preprocessing utility, not a foundation model |
| SEAL | Aligns pathology embeddings with spatial transcriptomics — interesting for a follow-up experiment, but not a tile encoder baseline |

### Gen 1 models (outperformed)

CTransPath, Lunit DINO, Phikon, REMEDIS, PLIP, QuiltNet, PathCLIP — all significantly outperformed by Gen 2 models on every benchmark. Including them adds rows to the table without adding insight.

### Models that could be a 5th but are not essential

| Model | Why it could matter | Status | Downloaded? |
|---|---|---|---|
| **Prov-GigaPath** (Microsoft) | *Nature* 2024, 1.1B params, trained on **community hospital** data (Providence Health) — more non-cancer tissue than MSK-trained models, potentially relevant for your non-neoplastic lung task. But does not add a uniquely necessary role: the core 4 already cover zero-shot VLM, lead encoder, independent cancer-center encoder, and open baseline. | Appendix / reviewer-response model | ✅ Downloaded |
| **H-optimus-1** (Bioptimus) | ViT-G/14, 1.1B params. Adds a third independent lab (not Mahmood, not Paige). Strong benchmarks. | Appendix / reviewer-response model | ⏳ Gated — access requested |
| **Phikon-v2** (Owkin) | ViT-L/16, 307M params, public pancancer data. Weaker case than the above two | Skip unless asked | Not downloaded |

---

## Benchmark Leaderboard Context

Based on OpenMidnight's eva+HEST evaluation (self-reported, Nov 2025):

### Average across all benchmarks

| Model | # WSIs | Avg |
|---|---|---|
| OpenMidnight | 12K | 0.775 |
| UNI-2 | 350K | 0.773 |
| Virchow2 | 3.1M | 0.766 |
| H-Optimus-0 | 500K | 0.751 |
| GigaPath | 171K | 0.743 |

### HEST sub-benchmark (gene expression from histology — closest to your task)

| Model | HEST |
|---|---|
| H-Optimus-0 | 0.415 |
| **UNI-2** | **0.414** |
| Virchow2 | 0.398 |
| GigaPath | 0.393 |
| OpenMidnight | 0.390 |

**Key insight:** Average benchmark rank does not predict HEST rank. OpenMidnight is #1 on average but near-last on the benchmark most relevant to your spatial-transcriptomics project. UNI2-h is strongest where it matters for you.

**Caveats on all benchmarks:** These are all cancer-focused classification/segmentation tasks. None test non-neoplastic lung tissue classification. Your results on IPF may not match these rankings.

---

## Benchmark Protocol

```
  RULES — strict for all 4 models:
  
  • Same tiles:         256×256 at 20x, extracted from pathologist polygons
  • Same split:         Donor-held-out cross-validation (no tile leakage)
  • Same linear head:   Logistic regression or small MLP on frozen embeddings
  • Same metrics:       Per-class F1, balanced accuracy, AUROC
  
  PIPELINE:
  
  1. Tile H&E images using pathologist polygon annotations as labels
  2. For each model:
     a. Extract embeddings (frozen model, batch GPU inference)
     b. Train classifier on embeddings
     c. Evaluate with donor-held-out CV
  3. Report per-class results — same table format for all 4
  
  CONCH BONUS:
  
  4. Run CONCH zero-shot with text queries:
     - "squamous metaplasia"
     - "goblet cell metaplasia"
     - "remodeled epithelium"
     - "normal airway epithelium"
     - "fibrosis"
     - "normal alveoli"
```

### Paper results table format

| Model | Mode | Accuracy | F1 (remodeled_epithelium) | F1 (fibrosis) | F1 (normal_alveoli) | AUROC |
|---|---|---|---|---|---|---|
| CONCH | Zero-shot | ... | ... | ... | ... | ... |
| CONCH | Linear probe | ... | ... | ... | ... | ... |
| UNI2-h | Linear probe | ... | ... | ... | ... | ... |
| Virchow2 | Linear probe | ... | ... | ... | ... | ... |
| OpenMidnight | Linear probe | ... | ... | ... | ... | ... |

---

## Action Items

1. **Request HuggingFace gated access** — use CCHMC institutional email (24-48 hr approval):
   - [CONCH](https://huggingface.co/MahmoodLab/CONCH)
   - [UNI2-h](https://huggingface.co/MahmoodLab/UNI2-h)
   - [Virchow2](https://huggingface.co/paige-ai/Virchow2)

2. **Download OpenMidnight** — no approval needed:
   - [Weights](https://huggingface.co/MedARC-AI/OpenMidnight)
   - [Code](https://github.com/Sophont-AI/OpenMidnight)

3. **GPU:** Single A100 (40/80 GB). Embedding extraction is inference-only.

4. **Environment:** All four use `timm` + `torch` + `huggingface_hub`.

5. **Start with OpenMidnight** to build and debug the pipeline (no access delay), then swap in gated models.
