# Executive Synthesis: Interpreting the Shared IPF/BPD UMAP

The pipeline generated shared latent-space UMAPs for **14,344 tissue tiles**:

- **IPF GSE250346:** 8,879 adult full-tissue tiles
- **BPD GSE297945:** 5,465 neonatal whole-TMA tiles
- **Models:** GenBio-PathFM, H-optimus-1, Virchow2, plus a three-model ensemble space

The goal is not to prove biology from UMAP alone. The goal is to visualize whether adult IPF and neonatal BPD occupy the same morphology space after passing through the same foundation-model encoders. The answer is clear: they do not. The UMAPs support the domain-shift interpretation already seen in concordance, entropy, and confidence analyses.

---

## What the UMAP Actually Represents

Each tile starts as a high-dimensional foundation-model embedding. For each model, the pipeline:

1. L2-normalizes embeddings.
2. Reduces each model to up to 50 PCA components.
3. Standardizes the PCA features.
4. Fits a 2D UMAP with cosine distance.

The three-model ensemble concatenates the standardized PCA features from all three models, producing a **150-dimensional consensus feature space** before UMAP.

**Important caveat:** UMAP is a visualization of neighborhood structure, not a statistical test. Distances between clusters are useful descriptive geometry, but they are not p-values and should not be interpreted as literal biological distance. The safest interpretation is: tiles that cluster together are morphologically similar to the models; tiles that separate strongly are consistently different in the learned embedding space.

---

## 1. The Global Domain Shift Is Visible

![Shared UMAP Overview by Cohort](../outputs/cross_disease_umap/shared_latent_space/figures/shared_umap_overview_by_cohort.png)

Across all three model spaces, IPF and BPD form mostly separated manifolds. The three-model ensemble gives a cohort centroid distance of **13.144** in UMAP space.

| Space | UMAP Cohort Centroid Distance | Interpretation |
|---|---:|---|
| GenBio-PathFM | 12.483 | Strong IPF/BPD separation |
| H-optimus-1 | 13.924 | Strongest separation |
| Virchow2 | 12.789 | Strong IPF/BPD separation |
| Three-model ensemble | 13.144 | Cross-model consensus separation |

**Biological intuition:** neonatal BPD tiles are not simply being mixed into the adult IPF tissue manifold. Even when both cohorts are represented with the same embedding pipeline and projected into the same 2D space, the neonatal tissue occupies a distinct region. This is consistent with a real domain shift: BPD reflects developing, simplified, injured neonatal lung architecture, while IPF reflects mature adult lung architecture undergoing fibrotic destruction and aberrant repair.

---

## 2. Same Predicted Label Does Not Mean Same Biology

![Ensemble UMAP by Predicted Class](../outputs/cross_disease_umap/shared_latent_space/figures/three_model_ensemble_umap_by_predicted_class.png)

In the ensemble UMAP, labels are based on cross-model majority vote. The important result is that same-label IPF and BPD tiles remain far apart.

| Ensemble Comparison | IPF Tiles | BPD Tiles | UMAP Centroid Distance |
|---|---:|---:|---:|
| Entire cohort gap | 8,879 | 5,465 | 13.144 |
| Same-label PA | 3,577 | 3,460 | 13.010 |
| Same-label FR | 3,777 | 1,234 | 13.438 |
| Same-label AER | 997 | 504 | 13.089 |
| Same-label normal airway | 340 | 11 | 10.341 |
| No majority | 188 | 256 | 12.851 |

**Biological intuition:** when a BPD tile is labeled **PA**, the model is not saying it is a mature adult alveolus. It is saying that, among the four adult IPF-derived labels, the neonatal structure is closest to the preserved-alveoli class. The same applies to **FR** and **AER**: these are IPF-trained morphology labels projected onto neonatal tissue, not direct BPD pathology categories.

This matters because it prevents overinterpretation. The classifier can still be useful in BPD, but the labels should be read as **IPF-like morphology under domain shift**.

---

## 3. Why BPD AER Is Weak

The concordance analysis found:

- **IPF:** 580 concordant AER tiles, including 234 novel AER and 30 novel high-confidence AER tiles.
- **BPD:** 140 concordant AER tiles, but **0 high-confidence concordant AER** tiles.

The UMAP supports this interpretation. BPD AER-like tiles do not collapse into the adult IPF AER manifold as a clean cross-disease equivalent. Instead, BPD remains geometrically separated, and the AER label behaves like a low-confidence approximation.

**Biological intuition:** adult IPF AER is tied to processes such as bronchiolarization, honeycombing, and KRT5-/KRT17+ aberrant basaloid or transitional epithelial states near fibrotic fronts. The BPD paper does not describe a directly equivalent IPF-like epithelial-detachment niche. Therefore, the absence of high-confidence concordant AER in BPD is biologically plausible rather than surprising.

The right conclusion is not "BPD has no epithelial abnormality." The right conclusion is narrower: **the adult IPF AER label does not transfer cleanly as a validated BPD pathology class.**

---

## 4. Why FR Is the Strongest BPD Transfer Candidate

The BPD analysis found **115 high-confidence concordant FR tiles**. These are the strongest cross-domain candidates because all three models agree on fibrotic-remodeling morphology with mean probability >= 0.70.

The UMAP adds an important nuance: BPD FR is still far from IPF FR in the ensemble space (**13.438** centroid distance). So the model is not claiming identical adult IPF fibrosis. Instead, it suggests that BPD has regions that trigger the adult-trained fibrosis concept despite the neonatal tissue background.

**Biological intuition:** this is plausible because both IPF and severe BPD involve interstitial remodeling, extracellular matrix deposition, and Wnt/beta-catenin-associated injury biology.

> [!NOTE]
> **UPDATE (April 27, 2026): Maturity finding resolved.** Post-registration molecular validation revealed that FR% in BPD correlates with **gestational age** (r=0.760, p=0.017), NOT disease severity (r=−0.729, p=0.026, inverted). The classifier detects **mature neonatal mesenchyme** (thick septa in term babies) as fibrotic remodeling because mature neonatal septa morphologically resemble adult fibrotic tissue on H&E. FR marker genes (COL1A1, POSTN) are NOT enriched in neonatal FR tiles, confirming this is morphological mimicry rather than molecular fibrosis. The adult BPD explant (PDL017, age 30) correctly shows 84.8% FR — validating the classifier on genuinely fibrotic tissue.

---

## 5. What the UMAP Does and Does Not Prove

**Supported by the UMAP:**

- IPF and BPD occupy distinct embedding manifolds across all three models.
- Same-label IPF and BPD tiles remain separated, so labels should not be treated as identical biology.
- The three-model ensemble confirms that domain shift is not driven by a single model.
- The BPD FR signal is worth validating, but it remains neonatal-context FR-like morphology.

**Not proven by the UMAP alone:**

- That BPD FR tiles are molecularly fibrotic.
- That BPD lacks epithelial remodeling.
- That UMAP centroid distances are inferential statistics.
- That any specific tile is biologically positive without Xenium or pathologist validation.

---

## Project Takeaway

The shared UMAPs make the domain shift visually explicit. Adult IPF and neonatal BPD do not occupy the same foundation-model morphology space, even when the same labels are assigned. This strengthens the central interpretation:

- **IPF:** concordant novel AER tiles are strong validation targets — molecularly confirmed by KRT5/KRT17/TP63 enrichment.
- **BPD:** Molecular enrichment is SCRAMBLED in neonatal tissue — keratins (KRT5/KRT17) peak in PA tiles, not AER, and FR markers are flat. The classifier detects **developmental maturity** (r=0.76 vs gestational age), not fibrosis — confirmed by absent FR marker enrichment and the adult BPD explant (PDL017) validation.

The UMAP should be used as a triage and explanation tool. The maturity finding has been molecularly validated. Tissue convergence overlays and figure bundles are produced by `src/generate_tissue_convergence_overlays.py`, `src/generate_convergence_figures.py`, and related validation scripts under `src/` (outputs under dataset-scoped `outputs/.../molecular_validation/`). Remaining priorities include IPF Xenium follow-through on high-confidence novel AER regions, optional BPD latent-space views stratified by donor/PDL, and targeted pathologist review where the narrative calls for it — see [11B_Cross_Disease_Summary.md](11B_Cross_Disease_Summary.md) §7 and [9_Complete_Project_Story.md](9_Complete_Project_Story.md) §9.

**Figures:** Embedded images use paths such as `../outputs/cross_disease_umap/...`. They render locally after running `src/cross_disease_umap.py` (and having the required prediction inputs); that tree is not committed to git by default.

---

**See also:** [Documentation index](README.md) · [9_Complete_Project_Story.md](9_Complete_Project_Story.md) · [11B_Cross_Disease_Summary.md](11B_Cross_Disease_Summary.md)
