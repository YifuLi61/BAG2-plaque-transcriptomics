# BAG2 plaque transcriptomics analysis

This repository contains reproducible analysis scripts for the manuscript:

**Integrative transcriptomics and experimental validation implicate BAG2 suppression in plaque-associated macrophage remodeling**

## Current scope

The cleaned scripts reproduce the main computational analyses in the manuscript:

- Bulk transcriptomic discovery and validation: consensus DEGs from GSE28829/GSE43292, ComBat integration, locked 36-gene signature modeling, external validation in GSE100927, and reduced Top10 + BAG2 nomogram analyses.
- Functional and immune-context analyses: GO/KEGG/GSEA enrichment, CIBERSORT and ssGSEA immune infiltration, and BAG2-related immune-cell correlation analysis.
- Single-cell BAG2 validation: GSE159677 whole-plaque scRNA-seq processing, broad cell-lineage annotation, and overall BAG2 expression comparison between calcified atherosclerotic core and paired adjacent tissue.
- Independent myeloid validation: GSE260657 Smart-seq2 myeloid annotation, patient-level BAG2 comparison between symptomatic and asymptomatic plaques, myeloid subtype composition analysis, and pseudobulk BAG2 expression validation.
- Genetic and locus-level support: BAG2 tibial artery eQTL to CAD Mendelian randomization, SMR/HEIDI, and coloc result summaries.
- Mechanistic single-cell analyses: GSE159677 monocyte/macrophage pseudotime, virtual BAG2 knockout with scTenifoldKnk, and CellChat communication analyses with KO-signature alignment.

## How to run

Run scripts from the repository root.

```r
Rscript scripts/00_check_prerequisites.R
Rscript scripts/01_DEG_GSE28829_GSE43292.R
Rscript scripts/02_merge_ComBat_LASSO_signature.R
Rscript scripts/03_locked_signature_validation.R
Rscript scripts/04_reduced_Top10_BAG2_nomogram.R
Rscript scripts/05_functional_enrichment_consensus_DEGs.R
Rscript scripts/06_immune_infiltration_CIBERSORT_ssGSEA.R
Rscript scripts/07_single_cell_GSE159677_overview_BAG2.R
Rscript scripts/08_single_cell_GSE260657_myeloid_annotation_BAG2_validation.R
Rscript scripts/09_MR_BAG2_Tibial_to_CAD_primary_sensitivity.R
Rscript scripts/10_MR_BAG2_Tibial_locus_support_SMR_coloc.R
Rscript scripts/11_single_cell_GSE159677_pseudotime.R
Rscript scripts/12_virtual_BAG2_KO_scTenifoldKnk.R
Rscript scripts/13_CellChat_GSE159677_communication.R
```

The scripts download public GEO data automatically when possible, write reusable intermediate objects to `data/processed/`, and write manuscript-oriented tables/plots under `results/` and `figures/`. For exact reproduction of submitted figures affected by annotation updates, package versions, or stochastic layouts, the repository also includes locked manuscript matrices and submitted figure panels under `data/locked/`.

The prerequisite checker also recognizes the author's original local project folders when the repository is run from the same parent workspace. Public users should instead place raw GEO/MSigDB/CIBERSORT inputs under the `data/` paths described in `data/README.md`; those raw or license-controlled files are intentionally not committed.

## Output map

| Manuscript item | Script(s) | Main output locations |
| --- | --- | --- |
| Figure 1A-C; Figure S1 | `01_DEG_GSE28829_GSE43292.R` | `results/figure1_deg/`; `figures/figure1/`; `figures/figureS1/` |
| Figure S2A; signature tables | `02_merge_ComBat_LASSO_signature.R` | `figures/figureS2/FigureS2A_LASSO_cv_lambda.pdf`; `results/figure1_S2_signature/`; `data/processed/discovery_ComBat_expression_with_status.tsv`; `data/locked/discovery_ComBat_expression_with_status.tsv` |
| Figure 1D; Figure S2D-G | `03_locked_signature_validation.R` | `figures/figure1/Figure1D_GSE100927_locked36_ROC.pdf`; `figures/figureS2/FigureS2D_GSE100927_permutation_test.pdf`; `FigureS2E_LODO_validation_ROC.pdf`; `FigureS2F_GSE100927_external_model_comparison_ROC.pdf`; `FigureS2G_GSE100927_external_calibration.pdf`; `results/figure1_validation/`; `data/locked/GSE100927_gene_expression.tsv` |
| Figure 1E; Figure S2B-C | `04_reduced_Top10_BAG2_nomogram.R` | `figures/figure1/Figure1E_Top10_BAG2_nomogram.pdf`; `figures/figureS2/FigureS2B_Top10_BAG2_DCA.pdf`; `FigureS2C_Top10_BAG2_internal_calibration.pdf`; `results/figure1_nomogram/`; `data/locked/nomogram_sample_metadata.tsv` |
| Figure S3 | `01_DEG_GSE28829_GSE43292.R` provides consensus DEG input; `05_functional_enrichment_consensus_DEGs.R` generates enrichment outputs | `results/figureS3_enrichment/`; `figures/figureS3/` |
| Figure 2A-B; Figure S4 | `06_immune_infiltration_CIBERSORT_ssGSEA.R` | `figures/figure2/Figure2A_CIBERSORT_relative_percentage_stacked_bar.pdf`; `figures/figure2/Figure2B_BAG2_related_genes_CIBERSORT_spearman_correlation.pdf`; `figures/figureS4/FigureS4A_CIBERSORT_group_boxplots.pdf`; `figures/figureS4/FigureS4B_ssGSEA_group_boxplots.pdf`; `results/figure2_S4_immune/` |
| Figure 2C-D; Figure S5 GSE159677 panels | `07_single_cell_GSE159677_overview_BAG2.R` | `results/figure2_S5_GSE159677/`; `figures/figure2_S5_GSE159677/` |
| Figure 2E-F; Figure S5 GSE260657 panels | `08_single_cell_GSE260657_myeloid_annotation_BAG2_validation.R` | `results/figure2_S5_GSE260657/`; `figures/figure2_S5_GSE260657/` |
| Figure 2G | `01_DEG_GSE28829_GSE43292.R`; `03_locked_signature_validation.R` | `figures/figure2/Figure2G_BAG2_expression_three_bulk_datasets.pdf`; individual panel PDFs: `Figure2G_GSE28829_BAG2_expression.pdf`, `Figure2G_GSE43292_BAG2_expression.pdf`, `Figure2G_GSE100927_BAG2_expression.pdf` |
| Figure 2H | external proteomics analysis | not generated by these R scripts |
| Figure 3A; Figure S6; Table S4 | `09_MR_BAG2_Tibial_to_CAD_primary_sensitivity.R`; `10_MR_BAG2_Tibial_locus_support_SMR_coloc.R` | `results/figure3A_S6_MR/`; `figures/figure3A_S6_MR/` |
| Figure 3B-D | `11_single_cell_GSE159677_pseudotime.R` | `results/figure3_pseudotime_CellChat/`; `figures/figure3_pseudotime_CellChat/` |
| Figure 3E-H | `13_CellChat_GSE159677_communication.R` | `results/figure3_pseudotime_CellChat/`; `figures/figure3_pseudotime_CellChat/` |
| Figure 4A-E; Figure S7 | `12_virtual_BAG2_KO_scTenifoldKnk.R`; `13_CellChat_GSE159677_communication.R` | `results/figure4_virtual_KO/`; `figures/figure4_virtual_KO/`; `results/figureS7_virtual_KO_context/`; `figures/figureS7_virtual_KO_context/` |
| Figure 4F-H; Figure S8 | web resources, Cytoscape, and wet-lab validation | documented in `docs/web_analysis_network_TF.md`; not generated as runnable R outputs |
| Figure 5; Figure 6; uncropped blot supplement | wet-lab and animal validation | not generated by these R scripts; source images and quantification belong with the manuscript supplementary files |
| Figure 7 | schematic workflow/model | not generated by these R scripts |

## Notes

GSE43292 Figure 1 DEG results use the same unpaired limma workflow as the original submitted figure. A paired limma analysis with `duplicateCorrelation` is also generated as the Figure S1 sensitivity check because plaque and intact samples are paired by patient. Figure S1C uses `data/locked/GSE43292_paired_unpaired_logFC_comparison.tsv` to preserve the submitted paired-versus-unpaired logFC comparison.

The merged discovery matrix uses shared genes between GSE28829 and GSE43292. ComBat uses dataset as the batch variable and phenotype as the model term to preserve the plaque/control biological contrast. For exact manuscript reproduction, script 02 preferentially uses the locked ComBat matrix in `data/locked/discovery_ComBat_expression_with_status.tsv`; this avoids small changes caused by updated Bioconductor probe annotations.

The 36-gene manuscript signature is obtained from LASSO logistic regression on the locked ComBat-corrected GSE28829+GSE43292 discovery matrix using `set.seed(12345)` and `lambda.min`. Script 02 exports this LASSO-selected 36-gene set and then treats it as a locked signature for downstream ridge refitting, validation, and nomogram analyses.

External validation in GSE100927 applies predefined alias rules (`MST4->STK26`, `CCDC42B->CFAP73`, `IGJ->JCHAIN`) and evaluates the mappable subset without feature re-selection. Script 03 preferentially uses `data/locked/GSE100927_gene_expression.tsv` for the same reason: regenerating platform annotations can slightly change gene symbols and ROC values. Figure S2E uses the original leave-one-dataset-out robustness workflow: LASSO feature selection is repeated within the training cohort, followed by ridge refitting and testing in the held-out discovery cohort.

The reduced Top10 + BAG2 nomogram script uses the locked reduced panel exported in the original nomogram workflow: BAG2, SERPINB10, KIAA0319L, FRMPD1, CMPK1, DDC-AS1, TRIM50, AK4, ZDHHC3, ABCD4, and CRNKL1. It also uses `data/locked/nomogram_sample_metadata.tsv` to preserve the original training/test split and nomogram axis values. It requires the `rms` and `rmda` packages.

The enrichment script uses consensus DEGs for GO/KEGG. For Figure S3C-E GSEA, the consensus DEG list is ranked by the GSE43292 logFC values from the original unpaired limma workflow, matching the submitted figure workflow. To reproduce Figure S3C-E, place `c5.all.v7.0.entrez.gmt` under `data/msigdb/`; the GMT file is not committed to GitHub.

The immune-infiltration script reuses the ComBat-corrected discovery matrix from script 02 and the precomputed CIBERSORT fractions stored in `data/cibersort/CIBERSORT-Results.txt`, matching the submitted Figure 2A-B workflow. If the CIBERSORT table is absent, the script can optionally rerun CIBERSORT locally when the official `CIBERSORT.R` and `LM22.txt` files are provided by the user. The official CIBERSORT files are license-controlled and are not committed. The ssGSEA marker table is stored at `data/immune_markers/CellMarker_ssGSEA.csv`, derived from Additional file 2.

The GSE159677 single-cell script expects six 10X directories under `data/raw/GSE159677/`, named by GSM accession (`GSM4837523`, `GSM4837524`, `GSM4837525`, `GSM4837526`, `GSM4837527`, `GSM4837528`). It reproduces the cleaned whole-cell Seurat workflow from the original `single cell/单细胞运行.R`: QC, filtering, normalization, PCA, UMAP clustering, manual cell-type annotation, and BAG2 expression summaries. In the manuscript, this dataset is used primarily as whole-plaque single-cell validation of BAG2 expression between AC and PA samples and as broad lineage context; detailed cell-type localization is treated descriptively and placed mainly in the supplementary material.

The GSE260657 single-cell script expects the Smart-seq2 archive `GSE260657_RAW.tar` under `data/raw/GSE260657/`. Script 08 performs QC, global annotation, myeloid extraction, myeloid reclustering, myeloid-state annotation, BAG2 visualization, patient-level BAG2 validation, subtype composition comparison, and pseudobulk BAG2 expression validation.

The MR scripts reproduce the BAG2 tibial artery eQTL to CAD analysis reported in Figure 3A, Figure S6, and Table S4. Script 09 performs forward MR using three tibial-artery BAG2 eQTL instruments (`rs223282`, `rs223293`, `rs79471637`) selected from the upstream BAG2 locus coloc/coloc.susie support analysis. To keep Table S4 stable across package/API versions, the GitHub workflow includes small locked harmonised and sensitivity tables under `data/mr/sensitivity/` and reads them by default; OpenGWAS querying is retained only as a fallback when locked tables are absent. Script 10 summarizes the saved SMR/HEIDI and coloc/coloc.susie outputs that support the instrument choice and locus interpretation.

Script 11 reproduces the GSE159677 monocyte/macrophage Monocle3 pseudotime analysis from the original `single cell/Monocle.R` workflow. Script 12 performs the virtual BAG2 knockout analysis and optionally aligns the KO-down signature with the GSE159677 pseudotime output from script 11. Script 13 performs the GSE159677 CellChat analysis and optionally aligns communication-related genes with the virtual KO result from script 12. For the submitted Figure 3B-H, Figure 4A-E, and Figure S7 panels, scripts 11-13 copy the locked submitted panels from `data/locked/submitted_panels/` after regenerating the supporting tables. This is intentional: Monocle pseudotime, CellChat network layouts, and scTenifoldKnk/UMAP-derived displays can drift across reruns and package versions, while the locked panels preserve the exact manuscript figures.

The STRING/PPI, CTD, miRDB, and transcription-factor prediction analyses were performed through web resources and Cytoscape rather than R scripts. They are therefore documented as external web-analysis steps and are not included as runnable R scripts in this GitHub code folder.
