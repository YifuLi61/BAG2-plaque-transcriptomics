required_packages <- c("data.table", "dplyr", "ggplot2")

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0) {
  stop("Missing required packages: ", paste(missing_packages, collapse = ", "))
}

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
})

data_dir <- file.path("data", "mr")
result_dir <- file.path("results", "figure3A_S6_MR")
figure_dir <- file.path("figures", "figure3A_S6_MR")

dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

find_first <- function(paths, label) {
  hit <- paths[file.exists(paths)]
  if (length(hit) == 0) {
    stop("Missing ", label, ". Checked: ", paste(paths, collapse = "; "))
  }
  hit[1]
}

save_pdf <- function(plot, path, width = 7, height = 5) {
  ggsave(path, plot, width = width, height = height, device = cairo_pdf)
  preview_dir <- file.path("results", "preview")
  dir.create(preview_dir, recursive = TRUE, showWarnings = FALSE)
  preview_path <- file.path(
    preview_dir,
    paste0(tools::file_path_sans_ext(basename(path)), ".png")
  )
  ggsave(preview_path, plot, width = width, height = height, dpi = 180)
}

read_smr_file <- function(label) {
  file <- find_first(
    c(
      file.path(data_dir, "smr", paste0("R_READBACK_", label, "_peqtl3e-4_msmr.tsv")),
      file.path("..", "MR", "SMRHEIDI_BAG2_TIBIAL_vs_CAD", paste0("R_READBACK_", label, "_peqtl3e-4_msmr.tsv"))
    ),
    paste0("SMR/HEIDI readback for ", label)
  )
  dt <- fread(file)
  dt[, outcome_label := label]
  dt
}

plot_smr_panel <- function(smr_row, label) {
  dt <- as.data.table(smr_row)
  if ("BAG2" %in% dt$Gene) {
    dt <- dt[Gene == "BAG2"]
  }
  dt <- dt[1]
  dt[, `:=`(
    lower = b_SMR - 1.96 * se_SMR,
    upper = b_SMR + 1.96 * se_SMR
  )]

  pad <- 0.1 * abs(dt$upper - dt$lower)
  x_min <- dt$lower - pad
  x_max <- max(0, dt$upper + pad)

  label_text <- sprintf(
    "topSNP: %s\nSMR β = %.3f (SE %.3f)\np_SMR = %.4f\np_HEIDI = %.3f (n=%d)\np_GWAS = %.4g\np_eQTL = %.4g",
    dt$topSNP,
    dt$b_SMR,
    dt$se_SMR,
    dt$p_SMR,
    dt$p_HEIDI,
    dt$nsnp_HEIDI,
    dt$p_GWAS,
    dt$p_eQTL
  )

  ggplot(dt, aes(y = 1)) +
    geom_vline(xintercept = 0, linetype = 2) +
    geom_errorbar(aes(xmin = lower, xmax = upper), orientation = "y", width = 0.12) +
    geom_point(aes(x = b_SMR), size = 2) +
    annotate(
      "label",
      x = x_max,
      y = 1.15,
      label = label_text,
      hjust = 1,
      vjust = 1,
      size = 3.3,
      linewidth = 0.25
    ) +
    coord_cartesian(xlim = c(x_min, x_max)) +
    scale_y_continuous(breaks = NULL) +
    labs(
      title = NULL,
      x = "SMR effect (beta ± 95% CI)",
      y = NULL
    ) +
    theme_bw(base_size = 12) +
    theme(
      panel.grid.major.y = element_blank(),
      panel.grid.minor.y = element_blank()
    )
}

spa_smr <- read_smr_file("SPA")
firth_smr <- read_smr_file("Firth")
smr_summary <- rbindlist(list(spa_smr, firth_smr), fill = TRUE)

smr_out <- smr_summary[, .(
  outcome_label,
  probeID,
  Gene,
  topSNP,
  b_SMR,
  se_SMR,
  p_SMR,
  p_HEIDI,
  nsnp_HEIDI,
  p_GWAS,
  p_eQTL
)]
fwrite(smr_out, file.path(result_dir, "FigureS6B_SMR_HEIDI_summary.tsv"), sep = "\t")

save_pdf(plot_smr_panel(spa_smr, "SPA"), file.path(figure_dir, "FigureS6B_SMR_HEIDI_SPA.pdf"), width = 7, height = 4)

read_optional_table <- function(paths) {
  hit <- paths[file.exists(paths)]
  if (length(hit) == 0) {
    return(NULL)
  }
  fread(hit[1])
}

coloc_abf <- read_optional_table(c(
  file.path(data_dir, "coloc", "coloc_abf_summary_3SNP_250kb.tsv"),
  file.path("..", "MR", "COLOC_ABF_3SNP_LOCAL_250KB", "coloc_abf_summary_3SNP_250kb.tsv")
))
if (!is.null(coloc_abf)) {
  fwrite(coloc_abf, file.path(result_dir, "MR_coloc_abf_3SNP_250kb_summary.tsv"), sep = "\t")
}

susie_firth <- read_optional_table(c(
  file.path(data_dir, "coloc", "susie_bestpair_summary_flank250000_Firth.tsv"),
  file.path("..", "MR", "COLOCSUSIE_TIBIAL_CAD_FIRTH_1KG_FLANKS", "susie_bestpair_summary_flank250000.tsv")
))
if (!is.null(susie_firth)) {
  susie_firth[, outcome_label := "Firth"]
  fwrite(susie_firth, file.path(result_dir, "MR_coloc_susie_bestpair_Firth_250kb.tsv"), sep = "\t")
}

susie_spa <- read_optional_table(c(
  file.path(data_dir, "coloc", "susie_summary_flank250000_SPA.tsv"),
  file.path("..", "MR", "COLOCSUSIE_TIBIAL_CAD_SPA_1KG_FLANKS", "susie_summary_flank250000.tsv")
))
if (!is.null(susie_spa)) {
  susie_spa[, outcome_label := "SPA"]
  fwrite(susie_spa, file.path(result_dir, "MR_coloc_susie_summary_SPA_250kb.tsv"), sep = "\t")
}

coloc_sensitivity <- rbindlist(
  list(
    if (!is.null(coloc_abf)) coloc_abf[, analysis := "ABF, local 250kb around each IV"][],
    if (!is.null(susie_firth)) susie_firth[, analysis := "SuSiE, Firth, eQTL lead 250kb"][],
    if (!is.null(susie_spa)) susie_spa[, analysis := "SuSiE, SPA, eQTL lead 250kb"][]
  ),
  fill = TRUE
)

if (nrow(coloc_sensitivity) > 0) {
  fwrite(coloc_sensitivity, file.path(result_dir, "MR_coloc_supporting_summary_all.tsv"), sep = "\t")
}

message("SMR/HEIDI and coloc support summary complete.")
message("Saved SMR/HEIDI and coloc/coloc.susie summaries document the locus-level support for the locked MR instruments.")
