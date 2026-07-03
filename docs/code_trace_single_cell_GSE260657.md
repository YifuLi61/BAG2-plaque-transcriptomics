# Code Trace: GSE260657 BAG2 Validation

This note records how the original GSE260657 scripts map to the cleaned GitHub workflow.

## Original scripts reviewed

- `single cell/GSE260657/analysis_gse260657/01_read_filter_elbow_GSE260657.R`
- `single cell/GSE260657/analysis_gse260657/02_cluster_markers_dims14_res0.3.R`
- `single cell/GSE260657/analysis_gse260657/03_annotate_dims14_res0.3.R`
- `single cell/GSE260657/analysis_gse260657/04_macrophage_recluster_PCA.R`
- `single cell/GSE260657/analysis_gse260657/05_macrophage_cluster_markers_dims12_res0.3.R`
- `single cell/GSE260657/analysis_gse260657/06_macrophage_annotation_BAG2_results.R`
- `single cell/GSE260657/analysis_gse260657/07_BAG2_myeloid_state_comparison.R`
- `single cell/GSE260657/analysis_gse260657/08_macrophage_pseudobulk_edgeR.R`
- `single cell/GSE260657/analysis_gse260657/09_subtype_composition_and_pseudobulk_BAG2.R`
- `single cell/GSE260657/analysis_gse260657/10_strict_macrophage_pseudobulk_edgeR.R`

## Cleaned workflow

The cleaned replacement is:

- `scripts/08_single_cell_GSE260657_myeloid_annotation_BAG2_validation.R`

Script 08 covers:

- Smart-seq2 matrix extraction from `GSE260657_RAW.tar`
- sample metadata setup for 15 patients
- QC and filtering
- normalization, variable features, PCA, UMAP
- global cluster marker discovery
- manual global cell-type annotation
- macrophage/myeloid extraction
- myeloid reclustering and marker discovery
- manual myeloid-state annotation
- BAG2 FeaturePlot, DotPlot, and VlnPlot in annotated myeloid cells
- patient-level BAG2 expression summaries
- patient-level Wilcoxon tests
- focused BAG2 changes across selected myeloid states
- myeloid subtype composition comparison
- BAG2 pseudobulk expression validation

## Preserved analysis parameters

Global analysis:

- `min.cells = 3`
- `min.features = 200`
- mitochondrial gene pattern: `^MT-`
- Smart-seq2 QC filter:
  - `nFeature_RNA > 500`
  - `nFeature_RNA < 10000`
  - `nCount_RNA < 99th percentile`
  - `percent.mt < 25`
- variable genes: 2000 by `vst`
- PCA: 50 PCs calculated
- global clustering: PCs 1-14, resolution 0.3

Myeloid analysis:

- macrophage/myeloid extraction based on broad annotation
- PCA: 30 PCs calculated
- myeloid clustering: PCs 1-12, resolution 0.3

## Upload decision

Upload the cleaned scripts and this trace note.

Do not upload:

- `GSE260657_RAW.tar`
- extracted raw TXT matrices
- large RDS objects
- the eleven original exploratory scripts as formal workflow scripts
