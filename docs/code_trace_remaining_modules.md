# Code trace for remaining modules

This document maps the cleaned scripts for the remaining analyses back to the
original exploratory files.

## GSE159677 pseudotime analysis

Original files:

- `single cell/Monocle.R`

Cleaned location:

- `scripts/11_single_cell_GSE159677_pseudotime.R`

This script builds a Monocle3 trajectory from GSE159677 monocyte/macrophage
cells, roots pseudotime in monocytes, and summarizes BAG2 expression along the
trajectory.

## Virtual BAG2 knockout

Original file:

- `single cell/虚拟敲除.R`

Cleaned location:

- `scripts/12_virtual_BAG2_KO_scTenifoldKnk.R`

The cleaned workflow keeps the scTenifoldKnk run, Top gene robustness checks,
volcano/bar plots, and optional KO-down pseudotime alignment using the output of
script 11. Interactive fragments and duplicated plotting blocks were removed.

## Cell-cell communication

Original files:

- `single cell/CCCA.R`
- `single cell/Align_KO_with_CellChat.R`

Cleaned location:

- `scripts/13_CellChat_GSE159677_communication.R`

The cleaned workflow builds the CellChat object and, if the virtual KO result
from script 12 is available, aligns KO-affected communication genes with
significant CellChat ligand-receptor interactions and SPP1/MIF pathway plots.

## Network analyses

Original files:

- `GEO bag2/PPI/*`
- `GEO bag2/Transcription Factor Prediction.R`
- `R/Transcription Factor Prediction.R`

Cleaned location:

- No runnable R script is provided for this part.

These analyses were performed through web resources and Cytoscape rather than R.
They should be described in the manuscript Methods and, if needed, documented by
uploading exported web-result tables or screenshots separately from the R code.
