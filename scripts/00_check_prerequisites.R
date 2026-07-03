# Check package and input-file prerequisites before running the analysis scripts.
#
# Run from the repository root:
#   Rscript scripts/00_check_prerequisites.R

options(stringsAsFactors = FALSE)

script_packages <- list(
  "01_DEG_GSE28829_GSE43292.R" = c(
    "GEOquery", "limma", "tidyverse", "stringr", "ggrepel",
    "hgu133plus2.db", "hugene10sttranscriptcluster.db"
  ),
  "02_merge_ComBat_LASSO_signature.R" = c("GEOquery", "glmnet", "pROC", "sva", "tidyverse", "stringr"),
  "03_locked_signature_validation.R" = c("GEOquery", "glmnet", "limma", "pROC", "tidyverse", "stringr"),
  "04_reduced_Top10_BAG2_nomogram.R" = c("glmnet", "pROC", "rms", "rmda", "tidyverse"),
  "05_functional_enrichment_consensus_DEGs.R" = c("clusterProfiler", "org.Hs.eg.db", "enrichplot", "tidyverse"),
  "06_immune_infiltration_CIBERSORT_ssGSEA.R" = c("GSVA", "tidyverse", "pheatmap"),
  "07_single_cell_GSE159677_overview_BAG2.R" = c("Seurat", "Matrix", "tidyverse", "patchwork"),
  "08_single_cell_GSE260657_myeloid_annotation_BAG2_validation.R" = c("Seurat", "data.table", "Matrix", "scales", "tidyr", "edgeR"),
  "09_MR_BAG2_Tibial_to_CAD_primary_sensitivity.R" = c("data.table", "dplyr", "ggplot2", "TwoSampleMR"),
  "10_MR_BAG2_Tibial_locus_support_SMR_coloc.R" = c("data.table", "dplyr", "ggplot2"),
  "11_single_cell_GSE159677_pseudotime.R" = c("Seurat", "monocle3", "dplyr", "ggplot2", "readr"),
  "12_virtual_BAG2_KO_scTenifoldKnk.R" = c("Matrix", "Seurat", "dplyr", "readr", "ggplot2", "ggrepel", "scTenifoldKnk"),
  "13_CellChat_GSE159677_communication.R" = c("CellChat", "Seurat", "dplyr", "readr", "ggplot2")
)

check_packages <- function(script_packages) {
  installed <- rownames(installed.packages())
  rows <- do.call(rbind, lapply(names(script_packages), function(script) {
    pkgs <- script_packages[[script]]
    data.frame(
      script = script,
      package = pkgs,
      installed = pkgs %in% installed,
      stringsAsFactors = FALSE
    )
  }))
  rows
}

check_any <- function(paths) {
  any(file.exists(paths) | dir.exists(paths))
}

check_all_files <- function(paths) {
  all(file.exists(paths))
}

check_10x_dirs <- function(gsms) {
  all(vapply(gsms, function(gsm) {
    candidates <- c(
      file.path("data", "raw", "GSE159677", gsm),
      file.path("data", "raw", "GSE159677", gsm, "filtered_feature_bc_matrix"),
      file.path("..", "single cell", "single", "data", gsm),
      file.path("..", "single cell", gsm, "filtered_feature_bc_matrix"),
      file.path("..", "single cell", gsm)
    )
    check_any(file.path(candidates, "matrix.mtx.gz")) ||
      check_any(file.path(candidates, "matrix.mtx"))
  }, logical(1)))
}

input_checks <- data.frame(
  item = c(
    "ssGSEA marker table",
    "CIBERSORT saved result/table or official local files",
    "GSE159677 six 10X directories",
    "GSE260657 Smart-seq2 raw tar",
    "BAG2 tibial eQTL query file",
    "SMR/HEIDI readback tables",
    "coloc or coloc.susie support tables",
    "MSigDB c5 GMT for Figure S3C-E"
  ),
  required_for = c(
    "script 06",
    "script 06",
    "scripts 07, 11, 12, 13",
    "script 08",
    "script 09",
    "script 10",
    "script 10",
    "script 05 GSEA panels"
  ),
  available = c(
    file.exists(file.path("data", "immune_markers", "CellMarker_ssGSEA.csv")),
    check_any(c(
      file.path("data", "cibersort", "CIBERSORT-Results.txt"),
      file.path("data", "cibersort", "res_cibersort.Rdata"),
      file.path("data", "cibersort", "CIBERSORT.R"),
      file.path("..", "GEO bag2", "fzcibosort", "CIBERSORT-results0.txt"),
      file.path("..", "GEO bag2", "cibersort", "res_cibersort.Rdata"),
      file.path("..", "GEO bag2", "cibersort", "CIBERSORT-Results.txt"),
      file.path("..", "GEO bag2", "fzcibosort", "CIBERSORT-Results.txt")
    )),
    check_10x_dirs(c(
      "GSM4837523", "GSM4837524", "GSM4837525", "GSM4837526", "GSM4837527", "GSM4837528"
    )),
    check_any(c(
      file.path("data", "raw", "GSE260657", "GSE260657_RAW.tar"),
      file.path("..", "single cell", "GSE260657", "GSE260657_RAW.tar")
    )),
    check_any(c(
      file.path("data", "mr", "BAG2_ArteryTibial_fromBESD_query1.txt"),
      file.path("..", "MR", "MR_BAG2_Artery_Tibial_to_CAD", "BAG2_ArteryTibial_fromBESD_query1.txt")
    )),
    check_all_files(file.path("data", "mr", "smr", c(
      "R_READBACK_SPA_peqtl3e-4_msmr.tsv",
      "R_READBACK_Firth_peqtl3e-4_msmr.tsv"
    ))) ||
      check_all_files(file.path("..", "MR", "SMRHEIDI_BAG2_TIBIAL_vs_CAD", c(
        "R_READBACK_SPA_peqtl3e-4_msmr.tsv",
        "R_READBACK_Firth_peqtl3e-4_msmr.tsv"
      ))),
    check_any(c(
      file.path("data", "mr", "coloc", "coloc_abf_summary_3SNP_250kb.tsv"),
      file.path("data", "mr", "coloc", "susie_bestpair_summary_flank250000_Firth.tsv"),
      file.path("data", "mr", "coloc", "susie_summary_flank250000_SPA.tsv"),
      file.path("..", "MR", "COLOC_ABF_3SNP_LOCAL_250KB", "coloc_abf_summary_3SNP_250kb.tsv"),
      file.path("..", "MR", "COLOCSUSIE_TIBIAL_CAD_FIRTH_1KG_FLANKS", "susie_bestpair_summary_flank250000.tsv"),
      file.path("..", "MR", "COLOCSUSIE_TIBIAL_CAD_SPA_1KG_FLANKS", "susie_summary_flank250000.tsv")
    )),
    check_any(c(
      file.path("data", "msigdb", "c5.all.v7.0.entrez.gmt"),
      file.path("..", "GEO bag2", "fujifenxi", "msigdb_v7.0_GMTs", "c5.all.v7.0.entrez.gmt")
    ))
  ),
  stringsAsFactors = FALSE
)

pkg_status <- check_packages(script_packages)
missing_pkg <- pkg_status[!pkg_status$installed, ]
missing_inputs <- input_checks[!input_checks$available, ]

cat("\nPackage check\n")
cat("-------------\n")
cat("Installed package requirements:", sum(pkg_status$installed), "/", nrow(pkg_status), "\n")
if (nrow(missing_pkg) > 0) {
  print(missing_pkg, row.names = FALSE)
} else {
  cat("All package requirements are installed.\n")
}

cat("\nInput-file check\n")
cat("----------------\n")
print(input_checks, row.names = FALSE)

cat("\nSummary\n")
cat("-------\n")
if (nrow(missing_pkg) == 0 && nrow(missing_inputs) == 0) {
  cat("All checked prerequisites are available.\n")
} else {
  cat("Missing packages:", length(unique(missing_pkg$package)), "\n")
  cat("Missing input groups:", nrow(missing_inputs), "\n")
  cat("Install/copy these before running the corresponding scripts.\n")
}
