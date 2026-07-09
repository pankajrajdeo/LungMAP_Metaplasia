# Documentation index

## Canonical narrative (read these first)

- [9_Complete_Project_Story.md](9_Complete_Project_Story.md) — End-to-end scientific story, pipeline, and output inventory.
- [12_BPD_Complete_Explainer.md](12_BPD_Complete_Explainer.md) — BPD whole-TMA transfer, registration, and molecular validation.
- [10_UMAP_Biological_Intuition.md](10_UMAP_Biological_Intuition.md) — Interpretation of cross-cohort UMAPs.
- [11A_Advisor_Feedback_Summary.md](11A_Advisor_Feedback_Summary.md) — Condensed advisor feedback (airway vs parenchyma framing).
- [11B_Cross_Disease_Summary.md](11B_Cross_Disease_Summary.md) — IPF vs BPD full-tissue audit and concordance.

## Pointers and stubs

- [7_Final_Execution_Plan.md](7_Final_Execution_Plan.md) — Redirects to the archived technical plan and the documents above.
- [AGENTS.md](../AGENTS.md) (repo root) — **Required** output layout: all pipeline artifacts under `outputs/...` by dataset and phase.

## Historical planning (`archive_planning_phase/`)

Earlier planning documents (biology primer, data explainer, model comparison, April 2026 execution plan) live under [archive_planning_phase/](archive_planning_phase/). They may contain legacy directory diagrams; the modular `outputs/` rules in `AGENTS.md` supersede any root-level `tiles/` or `embeddings/` examples in those files.

## Figures in markdown

Some documents embed images from `../outputs/...` (e.g. UMAP figures). Those render after you run the corresponding scripts locally (for example `src/cross_disease_umap.py`) and are not committed to git by default.
