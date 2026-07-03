# Code Trace: BAG2 Tibial eQTL Mendelian Randomization

This note records how the original MR scripts map to the cleaned GitHub workflow.

## Original scripts reviewed

Final-result folder:

- `MR/1T结果/找到三个SNP.R`
- `MR/1T结果/主结果.R`
- `MR/1T结果/敏感性分析.R`
- `MR/1T结果/SMR HEIDI.R`
- `MR/1T结果/coloc_susie_Tibial_CAD_Firth_1KG_flanks.R`
- `MR/1T结果/coloc_susie_Tibial_CAD_SPA_1KG_flanks.R`
- `MR/1T结果/反向MR.R`

Other exploratory folders reviewed:

- `MR/MR_BAG2_Artery_Tibial_to_CAD`
- `MR/MR_TIBIAL_singleSNP_sharedHits_to_CAD`
- `MR/SMRHEIDI_BAG2_TIBIAL_vs_CAD`
- `MR/COLOC_ABF_3SNP_LOCAL_250KB`
- `MR/COLOCSUSIE_TIBIAL_CAD_FIRTH_1KG_FLANKS`
- aorta/coronary MR and coloc trial folders

## Cleaned workflow

The cleaned replacements are:

- `scripts/09_MR_BAG2_Tibial_to_CAD_primary_sensitivity.R`
- `scripts/10_MR_BAG2_Tibial_locus_support_SMR_coloc.R`

Script 09 covers:

- BAG2 tibial artery eQTL instrument extraction
- locked instrument-source table for the three coloc-supported SNPs
- forward MR against CAD SPA and Firth OpenGWAS outcomes
- single-SNP Wald-ratio outputs
- heterogeneity, Egger intercept, leave-one-out, Steiger directionality
- instrument strength and partial R2
- MR-RAPS weak-instrument robust sensitivity analysis
- method forest plots and leave-one-out plots

Script 10 covers the saved locus-level evidence used to justify the locked instruments:

- SMR/HEIDI summary readback
- Figure S6B-style SMR effect panel
- coloc.abf three-IV local summary
- coloc.susie support summary

## Main MR lineage

The primary analysis uses BAG2 expression in GTEx Artery Tibial as the exposure and CAD as the outcome.

Locked instruments selected from the upstream BAG2 tibial eQTL locus analysis:

```text
rs223282
rs223293
rs79471637
```

These SNPs are kept as predefined MR instruments in script 09 because they were the shared BAG2 tibial eQTL signals supported by the original coloc/coloc.susie workflow. Script 10 does not choose new instruments; it reads the saved SMR/HEIDI and coloc outputs and exports them as auditable locus-support summaries.

Outcomes:

```text
SPA   ebi-a-GCST90013868
Firth ebi-a-GCST90013864
```

The main result files in the original folder are:

- `MR/MR_TIBIAL_singleSNP_sharedHits_to_CAD/MR_results_all_outcomes.tsv`
- `MR/MR_TIBIAL_singleSNP_sharedHits_to_CAD/SENS_*.tsv`

These correspond to Table S4A-D in Additional file 1.

## Supplementary figure mapping

Additional file 1 maps MR results to:

- Figure S6A: leave-one-out analysis for the SPA CAD outcome.
- Figure S6B: SMR/HEIDI analysis of BAG2 tibial artery eQTL and CAD SPA outcome.
- Table S4A: primary MR results.
- Table S4B: heterogeneity, Egger intercept, and leave-one-out sensitivity analyses.
- Table S4C: instrument strength and Steiger directionality.
- Table S4D: MR-RAPS weak-instrument robust analysis.

## Upload decision

Upload the cleaned scripts and this trace note.

Do not upload:

- 1000 Genomes PLINK reference files
- GTEx BESD archives
- SMR binary folders
- PLINK executable
- large OpenGWAS cache tables
- trial aorta/coronary scripts as formal workflow scripts

The aorta and coronary folders are best treated as exploratory analyses unless the manuscript is revised to include them explicitly.
