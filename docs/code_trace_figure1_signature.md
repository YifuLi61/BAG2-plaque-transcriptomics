# Code Trace: Figure 1 Discovery Signature

This note records how the original exploratory scripts map to the cleaned GitHub workflow.

## Original scripts reviewed

- GEO merge script: `GEO bag2/geo*.R`
- 4+2 group-preparation script
- 4+2 differential-expression script
- 4+2 CIBERSORT and group CIBERSORT scripts
- `GEO bag2/lasso_43292+28829.R`
- `GEO bag2/DEG.R`
- `GEO bag2/Nomogram.R`

## Main lineage

The merged discovery dataset used for later modeling comes from the GEO merge script.

Key output:

- `GEO bag2/batch/1exp_status_43292+28829.txt`

Observed structure:

- 93 samples
- 17,174 genes plus status column
- 48 atherosclerosis samples
- 45 control samples

The cleaned replacement is:

- `scripts/02_merge_ComBat_LASSO_signature.R`

## Interpretation of exploratory files

GEO merge script

- Main source for merging GSE43292 and GSE28829.
- Uses common genes, reorders samples, applies ComBat, and adds phenotype status.
- Cleaned into `scripts/02_merge_ComBat_LASSO_signature.R`.

4+2 group-preparation script

- Similar merge logic, but mainly prepares group labels for CIBERSORT and ssGSEA.
- Not the primary source for the LASSO signature.

4+2 differential-expression script

- Runs differential expression and an early LASSO attempt on the merged matrix.
- Useful historically, but not clean enough for the main reproducible workflow.

`lasso_43292+28829.R`

- Early LASSO exploration.
- Contains trial train/test code and undefined objects such as `test_meta`.
- Should not be uploaded as a main analysis script.

`DEG.R`

- Contains later and more complete modeling code, including the locked 36-gene signature, internal validation, leave-one-dataset-out checks, external validation, and comparison models.
- Cleaned into `scripts/03_locked_signature_validation.R` for the validation workflow.
- Future cleaned scripts can continue splitting functional enrichment, immune infiltration, and other downstream modules from this file.

`Nomogram.R`

- Source for the reduced Top10 + BAG2 nomogram workflow.
- Cleaned into `scripts/04_reduced_Top10_BAG2_nomogram.R`.
- Uses the locked reduced panel exported by the original workflow:
  BAG2, SERPINB10, KIAA0319L, FRMPD1, CMPK1, DDC-AS1, TRIM50, AK4, ZDHHC3, ABCD4, CRNKL1.
- Produces the nomogram, internal calibration, internal test ROC, and DCA outputs.

## Supplementary file mapping

`fro/Additional file 1.docx` contains supplementary figure legends and tables.

Model-related supplementary outputs include:

- Figure S2A: LASSO ten-fold cross-validation curve.
- Figure S2B: Decision curve analysis of the reduced nomogram model.
- Figure S2C: Internal calibration curve of the reduced Top10 + BAG2 model.
- Figure S2D: GSE100927 permutation test.
- Figure S2E: Leave-one-dataset-out validation.
- Figure S2F: External model comparisons in GSE100927.
- Figure S2G: External calibration in GSE100927 after logistic recalibration.
- Table S3: Mapping of the 36-gene signature to the GSE100927 platform.

## Functional Enrichment

`go kegg.R`

- Main source for Figure S3.
- Uses consensus DEGs from GSE28829 and GSE43292 for GO/KEGG enrichment.
- Uses MSigDB C5 GMT gene sets for GSEA.
- Cleaned into `scripts/05_functional_enrichment_consensus_DEGs.R`.

`GSEA.R` and the duplicate enrichment trial script

- Appear to be exploratory analyses for string interaction or SPP1-related genes.
- Not part of the main Figure S3 reproducible workflow.

## Immune Infiltration

`4+2cibersort.R`

- Main source for CIBERSORT immune-fraction estimation and BAG2/signature-gene correlation with immune cells.
- Uses the merged discovery expression matrix and the local CIBERSORT output object `res_cibersort.Rdata`.
- The original workflow filters CIBERSORT samples by `P-value < 0.05`, retaining 91 of 93 samples.
- Eosinophils are zero across samples in the original output and are omitted from the final 21-cell display.

`4+2分组cibersort.R`

- Main source for case/control immune-cell group comparisons and ssGSEA immune-signature scoring.
- Uses the CellMarker-derived marker table, now stored as `data/immune_markers/CellMarker_ssGSEA.csv`.

`4+2分组准备.R`

- Mainly prepares group labels for immune-infiltration analysis.
- Not used as the cleaned source for LASSO modeling.

The cleaned replacement is:

- `scripts/06_immune_infiltration_CIBERSORT_ssGSEA.R`

The cleaned script accepts either a saved CIBERSORT result, a saved CIBERSORT result table, or local official CIBERSORT files. Official CIBERSORT files are excluded from GitHub.

## GitHub upload decision

Upload cleaned scripts only. Do not upload exploratory scripts unless they are placed in an archive folder with clear labels.
