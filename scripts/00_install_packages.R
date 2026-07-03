# Install R package dependencies for the BAG2 analysis workflow.
#
# Run from the repository root:
#   Rscript scripts/00_install_packages.R

options(stringsAsFactors = FALSE)
options(
  repos = c(CRAN = "https://cloud.r-project.org"),
  timeout = 1200
)

install_if_missing <- function(pkgs, installer = install.packages, ...) {
  installed <- rownames(installed.packages())
  missing <- setdiff(pkgs, installed)
  if (length(missing) == 0) {
    message("Already installed: ", paste(pkgs, collapse = ", "))
    return(invisible(character()))
  }
  message("Installing: ", paste(missing, collapse = ", "))
  installer(missing, ...)
  invisible(missing)
}

cran_packages <- c(
  "data.table",
  "dplyr",
  "ggplot2",
  "ggrepel",
  "glmnet",
  "Matrix",
  "patchwork",
  "pheatmap",
  "pROC",
  "readr",
  "remotes",
  "rms",
  "scales",
  "Seurat",
  "stringr",
  "tidyr",
  "tidyverse",
  "scTenifoldKnk"
)

bioc_packages <- c(
  "BiocManager",
  "GEOquery",
  "limma",
  "sva",
  "hgu133plus2.db",
  "hugene10sttranscriptcluster.db",
  "clusterProfiler",
  "org.Hs.eg.db",
  "enrichplot",
  "ComplexHeatmap",
  "GSVA",
  "edgeR"
)

github_packages <- c(
  monocle3 = "cole-trapnell-lab/monocle3",
  CellChat = "sqjin/CellChat"
)

install_if_missing("BiocManager")
install_if_missing(setdiff(cran_packages, "Matrix"))

if (!"Matrix" %in% rownames(installed.packages())) {
  message("Installing Matrix from CRAN.")
  install.packages("Matrix")
}

message("Installing/checking Bioconductor packages.")
BiocManager::install(setdiff(bioc_packages, "BiocManager"), ask = FALSE, update = FALSE)

message("Installing/checking TwoSampleMR from MRCIEU r-universe.")
if (!"TwoSampleMR" %in% rownames(installed.packages())) {
  tryCatch(
    install.packages(
      "TwoSampleMR",
      repos = c(
        MRCIEU = "https://mrcieu.r-universe.dev",
        CRAN = "https://cloud.r-project.org"
      )
    ),
    error = function(e) {
      message("TwoSampleMR r-universe installation failed; trying GitHub.")
      if (!"ieugwasr" %in% rownames(installed.packages())) {
        remotes::install_github("MRCIEU/ieugwasr", upgrade = "never")
      }
      remotes::install_github("MRCIEU/TwoSampleMR", upgrade = "never")
    }
  )
  if (!"TwoSampleMR" %in% rownames(installed.packages())) {
    if (!"ieugwasr" %in% rownames(installed.packages())) {
      remotes::install_github("MRCIEU/ieugwasr", upgrade = "never")
    }
    remotes::install_github(
      c("gqi/MRMix", "rondolab/MR-PRESSO", "WSpiller/RadialMR", "MRCIEU/TwoSampleMR"),
      upgrade = "never"
    )
  }
} else {
  message("Already installed: TwoSampleMR")
}

if (!"remotes" %in% rownames(installed.packages())) {
  install.packages("remotes")
}

if (!"rmda" %in% rownames(installed.packages())) {
  message("Installing rmda from the CRAN archive.")
  remotes::install_version("rmda", version = "1.6", repos = "https://cloud.r-project.org", upgrade = "never")
}

for (pkg in names(github_packages)) {
  if (!pkg %in% rownames(installed.packages())) {
    message("Installing ", pkg, " from GitHub: ", github_packages[[pkg]])
    remotes::install_github(github_packages[[pkg]], upgrade = "never")
  } else {
    message("Already installed: ", pkg)
  }
}

message("Package installation script finished. Run scripts/00_check_prerequisites.R next.")
