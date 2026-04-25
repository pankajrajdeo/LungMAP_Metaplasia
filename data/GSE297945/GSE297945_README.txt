XENIUM OUTPUT:
- Raw transcript files have been partitioned by sample ID and are included as '.tar.gz' files.
CELL COORDINATES/STATS:
- Files ending in '_coordinates_06_27_2024.csv' contain all of the spatial coordinates that encompass transcripts used in downstream analyses, split by slide (s1 = 0005123, s2 = 0005297). 
- Files ending in '06_27_2024_cells_stats.csv' contain each cell ID that was partitioned into a sample and used in downstream analyses - cells outside these boundaries were not used. Note, each sample contains a technical replicate split across both slides, so all 17 samples exist on both slides.
DIRECTIONS FOR SAMPLE-LEVEL TRANSCRIPTS.CSV FILES:
- Each "transcript_id" and "cell_id" has the sample name added to it as a prefix, which makes these files different from the original Xenium outputs. 
- Transcripts that were not assigned to a segmented cell or nucleus have "UNASSIGNED" in the "cell_id" slot.
- "overlaps_nucleus" is 1 if the transcript was in a segmented nucleus, and 0 if not.
- The column "qv" contains quality metrics for each transcript. For most purposes, transcripts with qv >= 20 should be retained, and all others should be filtered out.
- In the column "feature_name", some features start with "NegControlProbe", "NegControlCodeword", or "UnassignedCodeword". Again, for most purposes these should be filtered out, as they are not considered real transcripts. 343 unique gene IDs should remain after filtering.
SEURAT OBJECT (RDS FILE):
- 'final_complete_cniches_tniches_allsamples_2025_03_26.rds' is a Seurat object containing spatial transcriptomic data measuring gene expression of 343 genes across 17 human infant lung samples that vary in gestation and disease pathology using the 10X Genomics Xenium platform.
EMBEDDINGS FILES (GRAPHSAGE ANALYSIS):
- Files ending in '_50_embeddings.npy' are the N by 50 embedding matrix where N is the number of transcript per sample, split by sample and slide. 
- The rows within these files correspond to rows in the files ending in '_node_meta.csv', where transcript locations and gene labels can be found.
- Files ending in 'cell_centroid_assigned_to_hex.csv' are the cell IDs within each sample per slide, and which transcript niche each cell was partitioned into.
IMAGES:
- Files ending in '.svs' are high-resolution TIFFs of each TMA slice, split by sample.
