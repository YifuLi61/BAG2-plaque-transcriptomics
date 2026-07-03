# Code Trace: GSE159677 Single-Cell Overview

This note records how the original GSE159677 single-cell exploratory scripts map to the cleaned GitHub workflow.

## Original scripts reviewed

- `single cell/单细胞运行.R`
- `single cell/单细胞2.R`
- `single cell/单细胞.R`
- result files under `single cell/结果图/`
- intermediate objects under `single cell/single/`

## Main lineage

The cleaned GSE159677 overview workflow comes from:

- `single cell/单细胞运行.R`

The cleaned replacement is:

- `scripts/07_single_cell_GSE159677_overview_BAG2.R`

## Dataset mapping

The original script manually reads six 10X samples:

- AC1: `GSM4837523`
- AC2: `GSM4837525`
- AC3: `GSM4837527`
- PA1: `GSM4837524`
- PA2: `GSM4837526`
- PA3: `GSM4837528`

The cleaned script preserves the sample grouping used in the original workflow:

- AC samples: atherosclerosis/diseased group
- PA samples: control/healthy group

## Preserved analysis parameters

- `min.cells = 3`
- `min.features = 200`
- mitochondrial gene pattern: `^MT-`
- post-merge QC filter:
  - `nFeature_RNA > 200`
  - `nFeature_RNA < 6000`
  - `nCount_RNA < 30000`
  - `percent.mt < 10`
- normalization: `LogNormalize`, scale factor 10000
- variable genes: 2000 by `vst`
- PCA: 100 PCs calculated
- clustering and UMAP: PCs 1-13
- clustering resolution: 0.1

## Manual annotation

The original cluster annotation is preserved:

```text
0  T cell
1  VSMCs
2  Monocyte
3  Endothelial cell
4  Macrophage
5  B cell
6  Endothelial cell
7  Fibroblast
8  Mast cell
9  Dendritic cell
10 Endothelial cell
```

The cleaned script writes this mapping to:

- `results/figure2_single_cell_GSE159677/GSE159677_cluster_annotation_map.csv`

## Cleaned outputs

The script generates:

- QC plots before and after filtering
- PCA and PC1 sample-level diagnostics
- Elbow plot
- UMAP by cluster and by group
- marker table for all clusters
- top 10 marker genes per cluster
- manually annotated UMAP
- marker validation dot plot
- BAG2 FeaturePlot, DotPlot, VlnPlot
- BAG2 summaries by group, cell type, sample, and macrophage subset

## Upload decision

Upload the cleaned script and this trace note. Do not upload raw 10X matrices, large RDS objects, or exploratory copies of the original scripts.

`single cell/单细胞.R` is an earlier tutorial-style trial script and should not be uploaded as a formal workflow.

`single cell/单细胞2.R` is very close to `单细胞运行.R`; it appears to be a duplicate or alternate copy rather than a separate final workflow.
