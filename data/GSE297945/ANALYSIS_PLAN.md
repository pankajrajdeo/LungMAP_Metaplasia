# GSE297945 Neonatal Lung Xenium/H&E Analysis Plan

> Last updated: 2026-04-25

## Goal

Use the existing adult IPF H&E tile classifier on neonatal lung TMA H&E slides,
then connect any positive morphology signal back to Xenium genes once
Xenium-to-H&E registration is solved.

## Current Decision

Do not use `region_XX` tissue-island IDs as samples. They are only automated
H&E blobs and do not equal PDL sample IDs.

The current safe path is:

1. Tile all visible/lasso-window H&E tissue without PDL labels.
2. Run embeddings and the adult IPF classifier on those unassigned tiles.
3. Use the classifier output to decide whether neonatal morphology is worth
   transcript-level follow-up.
4. Register Xenium lasso/transcript coordinates to H&E later, then assign
   positive tiles to PDL samples and genes.

This preserves exact SVS pixel coordinates for every tile while avoiding false
sample-level claims before registration is validated.

## Current Status

| Step | Status | Detail |
|---|---:|---|
| H&E SVS slides | Done | Two Aperio SVS files in `data/GSE297945/` |
| Lasso boundary files | Done | `slide1_coordinates.csv` has 12 selections; `slide2_coordinates.csv` has 14 selections |
| Transcript files | Done | All 34 per-PDL sample transcript CSVs are staged under `data/GSE297945/molecular_validation/transcripts/` |
| Processed molecular object | Done | `data/GSE297945/molecular_validation/GSE297945_final_complete_cniches_tniches_allsamples_2025_05_26.rds` |
| Transcript-lasso QC | Pending | Transcript files are present; tile-to-PDL/gene claims still require validated Xenium-to-H&E registration |
| H&E tiling | Done | `outputs/BPD_GSE297945/whole_tma_inference/tiles/metadata.csv` has 5,465 saved tiles |
| Tile QC audit | Done | `outputs/BPD_GSE297945/whole_tma_inference/tiles/qc_rejections.csv` has 1,314 rejected candidates |
| Embeddings/classifier | Done | Three-model BPD predictions are under `outputs/BPD_GSE297945/whole_tma_inference/predictions/` |
| Xenium-H&E registration | Later | Required before PDL/sample/gene claims |

## Current Tile Bank

Path:

```text
outputs/BPD_GSE297945/whole_tma_inference/tiles/
├── metadata.csv
├── qc_rejections.csv
├── GSE297945_slide1/
├── GSE297945_slide2/
└── qc_overlays/
    ├── slide1_whole_tma_unassigned_tiles.png
    └── slide2_whole_tma_unassigned_tiles.png
```

Tile counts:

| Slide | Saved tiles | Rejected candidates |
|---|---:|---:|
| slide1 | 2,846 | 518 |
| slide2 | 2,619 | 796 |
| total | 5,465 | 1,314 |

QC now rejects near-empty/debris/artifact tiles by requiring:

- foreground fraction >= 0.08,
- cleaned foreground fraction >= 0.05,
- a real connected foreground component,
- sparse tiles must have a substantial connected component rather than scattered
  specks,
- sparse edge-strip tiles and over-dark fold/clot artifacts are rejected.

The blue overlay in QC images is a coverage hint from H&E tissue mask plus
manual lasso/sample windows. Yellow rectangles are the saved tiles after
tile-level QC.

## Dataset Notes From GEO README

- Raw transcript files were partitioned by sample ID; all 34 sample-slide
  transcript CSVs are now local in `data/GSE297945/molecular_validation/transcripts/`.
- Coordinate files contain the spatial coordinates used to define transcript
  analysis boundaries, split by slide.
- Cell stats files list cells partitioned into each sample; cells outside those
  boundaries were not used.
- Each of the 17 samples has technical replicate tissue across both slides.
- Local lasso files currently include 12 slide1 selections and 14 slide2
  selections. Sample transcript coverage is complete, but PDL assignment from
  H&E tiles still depends on validated registration.

## Tiling Command

The GSE297945 tiling stage is now intentionally one script:

```bash
python src/gse297945_whole_tma_tiling.py --out-dir outputs/BPD_GSE297945/whole_tma_inference/tiles
```

The molecular download is now handled by
`src/download_xenium_validation_data.py --tier bpd --tier bpd-samples`.
Transcript-density QC, layout QC, registration, and older region-based tiling
scripts are not part of the current BPD tiling handoff.

Do not report PDL-level or gene-level results until the Xenium-to-H&E
registration is validated.
