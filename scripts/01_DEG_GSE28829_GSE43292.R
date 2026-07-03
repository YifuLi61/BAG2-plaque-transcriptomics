# Figure 1A-C: differential expression analysis in GSE28829 and GSE43292
#
# This script downloads the GEO expression sets, maps probes to gene symbols,
# performs limma differential expression analysis, and exports:
#   - per-cohort DEG tables
#   - volcano plots for Figure 1A-B
#   - concordant consensus DEGs for Figure 1C
#
# Run from the repository root:
#   Rscript scripts/01_DEG_GSE28829_GSE43292.R

suppressPackageStartupMessages({
library(GEOquery)
library(limma)
library(tidyverse)
  library(stringr)
  library(ggrepel)
  library(pheatmap)
  library(hgu133plus2.db)
  library(hugene10sttranscriptcluster.db)
})

set.seed(202401)

fdr_cutoff <- 0.05
logfc_cutoff <- 0.75
use_paired_gse43292 <- FALSE

raw_dir <- file.path("data", "raw", "geo")
processed_dir <- file.path("data", "processed")
locked_dir <- file.path("data", "locked")
result_dir <- file.path("results", "figure1_deg")
preview_dir <- file.path("results", "preview")
figure_dir <- file.path("figures", "figure1")
figure_s1_dir <- file.path("figures", "figureS1")
figure_2_dir <- file.path("figures", "figure2")

dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(locked_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(preview_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_s1_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_2_dir, recursive = TRUE, showWarnings = FALSE)

add_deg_status <- function(deg, fdr = fdr_cutoff, logfc = logfc_cutoff) {
  deg %>%
    rownames_to_column("gene") %>%
    mutate(
      change = case_when(
        adj.P.Val < fdr & logFC > logfc ~ "up",
        adj.P.Val < fdr & logFC < -logfc ~ "down",
        TRUE ~ "stable"
      )
    ) %>%
    column_to_rownames("gene")
}

collapse_probes_to_symbols <- function(expr, ids) {
  expr %>%
    as.data.frame(check.names = FALSE) %>%
    rownames_to_column("probe_id") %>%
    inner_join(ids, by = "probe_id") %>%
    filter(!is.na(symbol), symbol != "") %>%
    distinct(symbol, .keep_all = TRUE) %>%
    dplyr::select(-probe_id) %>%
    column_to_rownames("symbol") %>%
    as.matrix()
}

read_gse43292_logfc_comparison <- function(current_paired, current_unpaired) {
  locked_comparison_file <- file.path(locked_dir, "GSE43292_paired_unpaired_logFC_comparison.tsv")
  legacy_unpaired_file <- file.path("..", "GEO bag2", "GSE43292", "deg_all43292.txt")
  legacy_paired_file <- file.path("..", "GEO bag2", "GSE43292", "deg_all43292_paired.txt")

  if (file.exists(locked_comparison_file)) {
    return(read_tsv(locked_comparison_file, show_col_types = FALSE))
  }

  if (file.exists(legacy_unpaired_file) && file.exists(legacy_paired_file)) {
    legacy_unpaired <- read.delim(legacy_unpaired_file, row.names = 1, check.names = FALSE)
    legacy_paired <- read.delim(legacy_paired_file, row.names = 1, check.names = FALSE)
    comparison <- inner_join(
      legacy_paired %>%
        rownames_to_column("gene") %>%
        dplyr::select(gene, logFC_paired = logFC, adj.P.Val_paired = adj.P.Val),
      legacy_unpaired %>%
        rownames_to_column("gene") %>%
        dplyr::select(gene, logFC_unpaired = logFC, adj.P.Val_unpaired = adj.P.Val),
      by = "gene"
    )
    write_tsv(comparison, locked_comparison_file)
    return(comparison)
  }

  inner_join(
    current_paired %>% rownames_to_column("gene") %>% dplyr::select(gene, logFC_paired = logFC, adj.P.Val_paired = adj.P.Val),
    current_unpaired %>% rownames_to_column("gene") %>% dplyr::select(gene, logFC_unpaired = logFC, adj.P.Val_unpaired = adj.P.Val),
    by = "gene"
  )
}

plot_volcano <- function(deg, outfile, preview_outfile = NULL) {
  plot_df <- deg %>%
    rownames_to_column("gene") %>%
    mutate(
      neg_log10_fdr = -log10(adj.P.Val),
      label = if_else(gene == "BAG2", gene, ""),
      change = factor(change, levels = c("down", "stable", "up"))
    )

  p <- ggplot(plot_df, aes(x = logFC, y = neg_log10_fdr, color = change)) +
    geom_point(size = 0.45, alpha = 0.85) +
    geom_hline(yintercept = -log10(fdr_cutoff), linetype = "dashed", linewidth = 0.35) +
    geom_vline(xintercept = c(-logfc_cutoff, logfc_cutoff), linetype = "dashed", linewidth = 0.35) +
    geom_text_repel(
      aes(label = label),
      min.segment.length = 0,
      box.padding = 0.35,
      size = 2.2,
      max.overlaps = Inf,
      show.legend = FALSE
    ) +
    scale_color_manual(values = c(down = "blue", stable = "black", up = "red")) +
    labs(x = "logFC", y = "-log10(Adjust P-value)") +
    theme_bw(base_size = 10) +
    theme(
      panel.grid = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.45),
      axis.line = element_blank(),
      axis.title = element_text(size = 11),
      axis.text = element_text(size = 9),
      legend.title = element_text(size = 10),
      legend.text = element_text(size = 9),
      legend.background = element_blank()
    )

  ggsave(outfile, p, width = 5.2, height = 4.4, bg = "white")
  if (!is.null(preview_outfile)) {
    ggsave(preview_outfile, p, width = 5.2, height = 4.4, dpi = 300, bg = "white")
  }
  p
}

format_p_label <- function(p_value) {
  paste0("p = ", format.pval(p_value, digits = 2, eps = 1e-99))
}

plot_bag2_boxplot <- function(expr, meta, title, outfile, preview_outfile = NULL) {
  plot_df <- tibble(
    sample = colnames(expr),
    BAG2 = as.numeric(expr["BAG2", ]),
    Group = factor(as.character(meta$group), levels = c("Atherosclerosis", "Control"))
  )

  p_value <- wilcox.test(BAG2 ~ Group, data = plot_df, exact = FALSE)$p.value
  y_range <- diff(range(plot_df$BAG2, na.rm = TRUE))
  label_y <- max(plot_df$BAG2, na.rm = TRUE) + 0.08 * y_range

  p <- ggplot(plot_df, aes(x = Group, y = BAG2, fill = Group)) +
    geom_boxplot(outlier.shape = NA, width = 0.42, alpha = 0.85, color = "black", linewidth = 0.45) +
    geom_jitter(width = 0.10, size = 1.15, alpha = 0.68, color = "black") +
    annotate("text", x = 1.5, y = label_y, label = format_p_label(p_value), size = 3.5) +
    scale_fill_manual(values = c(Atherosclerosis = "#F28B85", Control = "#2CCBD3")) +
    scale_y_continuous(expand = expansion(mult = c(0.03, 0.13))) +
    labs(title = title, x = "Group", y = "Expression Level") +
    theme_classic(base_size = 10) +
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5, size = 12, face = "bold"),
      axis.title = element_text(size = 10),
      axis.text = element_text(size = 9, color = "grey25"),
      axis.line = element_line(color = "black", linewidth = 0.55),
      plot.margin = margin(5, 5, 5, 5)
    )

  ggsave(outfile, p, width = 2.3, height = 3.2, bg = "white")
  if (!is.null(preview_outfile)) {
    ggsave(preview_outfile, p, width = 2.3, height = 3.2, dpi = 300, bg = "white")
  }
  p
}

plot_deg_heatmap <- function(expr, deg, group, outfile, preview_outfile = NULL) {
  deg_genes <- rownames(deg)[deg$change %in% c("up", "down")]
  heat_expr <- expr[intersect(deg_genes, rownames(expr)), , drop = FALSE]

  annotation_col <- data.frame(
    group = factor(group, levels = c("Control", "Atherosclerosis"))
  )
  rownames(annotation_col) <- colnames(heat_expr)
  annotation_colors <- list(
    group = c(Control = "#2CCBD3", Atherosclerosis = "#F28B85")
  )

  max_abs <- if (ncol(heat_expr) > 40) 4 else 3
  breaks <- seq(-max_abs, max_abs, length.out = 101)
  heat_cols <- colorRampPalette(c("#243B8F", "white", "#F12B2B"))(100)

  draw_heatmap <- function(filename) {
    pheatmap(
      heat_expr,
      scale = "row",
      color = heat_cols,
      breaks = breaks,
      annotation_col = annotation_col,
      annotation_colors = annotation_colors,
      show_rownames = FALSE,
      show_colnames = FALSE,
      cluster_rows = TRUE,
      cluster_cols = TRUE,
      border_color = NA,
      fontsize = 10,
      filename = filename,
      width = 6.2,
      height = 4.6
    )
  }

  draw_heatmap(outfile)
  if (!is.null(preview_outfile)) {
    draw_heatmap(preview_outfile)
  }
}

plot_consensus_venn <- function(n1, n2, n_intersection, outfile, preview_outfile = NULL) {
  theta <- seq(0, 2 * pi, length.out = 200)
  center_offset <- 0.58
  circle1 <- tibble(x = -center_offset + cos(theta), y = sin(theta), set = "GSE28829")
  circle2 <- tibble(x = center_offset + cos(theta), y = sin(theta), set = "GSE43292")
  left_only <- n1 - n_intersection
  right_only <- n2 - n_intersection
  union_n <- left_only + n_intersection + right_only
  label_text <- function(n) paste0(n, "\n(", sprintf("%.1f", 100 * n / union_n), "%)")

  p <- ggplot() +
    geom_polygon(data = circle1, aes(x, y), fill = "#F4C7C3", alpha = 0.76, color = "black", linewidth = 0.45) +
    geom_polygon(data = circle2, aes(x, y), fill = "#CBEAF0", alpha = 0.76, color = "black", linewidth = 0.45) +
    annotate("text", x = -0.82, y = 0, label = label_text(left_only), size = 3.7, lineheight = 0.9) +
    annotate("text", x = 0, y = 0, label = label_text(n_intersection), size = 3.7, lineheight = 0.9) +
    annotate("text", x = 0.82, y = 0, label = label_text(right_only), size = 3.7, lineheight = 0.9) +
    annotate("text", x = -center_offset, y = -1.16, label = "GSE28829", size = 3.8) +
    annotate("text", x = center_offset, y = -1.16, label = "GSE43292", size = 3.8) +
    coord_fixed(xlim = c(-1.95, 1.95), ylim = c(-1.38, 1.25), clip = "off") +
    theme_void() +
    theme(plot.background = element_rect(fill = "white", color = NA), plot.margin = margin(4, 4, 4, 4))
  ggsave(outfile, p, width = 5.2, height = 3.8, bg = "white")
  if (!is.null(preview_outfile)) {
    ggsave(preview_outfile, p, width = 5.2, height = 3.8, dpi = 300, bg = "white")
  }
  p
}

run_gse28829 <- function() {
  gset <- getGEO("GSE28829", destdir = raw_dir, AnnotGPL = FALSE, getGPL = FALSE)[[1]]
  pdata <- pData(gset)

  group <- if_else(
    str_detect(pdata$title, "advanced atherosclerotic plaque"),
    "Atherosclerosis",
    "Control"
  ) %>%
    factor(levels = c("Control", "Atherosclerosis"))

  expr <- exprs(gset) %>%
    normalizeBetweenArrays()

  ids <- AnnotationDbi::toTable(hgu133plus2SYMBOL)
  expr_gene <- collapse_probes_to_symbols(expr, ids)

  design <- model.matrix(~group)
  fit <- lmFit(expr_gene, design) %>%
    eBayes()

  deg <- topTable(fit, coef = 2, number = Inf, adjust.method = "BH") %>%
    add_deg_status()

  list(expr = expr_gene, pdata = pdata, group = group, deg = deg)
}

extract_patient_id <- function(pdata) {
  char_cols <- grep("^characteristics_ch1", colnames(pdata), value = TRUE)
  char_text <- if (length(char_cols) > 0) {
    apply(pdata[, char_cols, drop = FALSE], 1, paste, collapse = "; ")
  } else {
    rep(NA_character_, nrow(pdata))
  }

  patient_id <- str_extract(char_text, "(?i)(patient|subject|individual)\\s*[:#]?\\s*\\d+")
  patient_id <- str_extract(patient_id, "\\d+")

  missing_id <- is.na(patient_id)
  if (any(missing_id)) {
    patient_id[missing_id] <- str_extract(pdata$title[missing_id], "(?i)patient\\s*\\d+")
    patient_id[missing_id] <- str_extract(patient_id[missing_id], "\\d+")
  }

  if (any(is.na(patient_id))) {
    stop("Could not extract patient IDs for all GSE43292 samples.")
  }

  factor(patient_id)
}

run_gse43292 <- function(use_paired = TRUE) {
  gset <- getGEO("GSE43292", destdir = raw_dir, AnnotGPL = FALSE, getGPL = FALSE)[[1]]
  pdata <- pData(gset)

  group <- if_else(
    str_detect(pdata$title, "Atheroma plaque"),
    "Atherosclerosis",
    "Control"
  ) %>%
    factor(levels = c("Control", "Atherosclerosis"))

  expr <- exprs(gset) %>%
    normalizeBetweenArrays()

  ids <- AnnotationDbi::toTable(hugene10sttranscriptclusterSYMBOL)
  expr_gene <- collapse_probes_to_symbols(expr, ids)

  meta <- tibble(
    sample = rownames(pdata),
    group = group,
    patient = extract_patient_id(pdata)
  ) %>%
    dplyr::slice(match(colnames(expr_gene), sample))

  stopifnot(all(meta$sample == colnames(expr_gene)))

  if (use_paired) {
    design <- model.matrix(~0 + group, data = meta)
    colnames(design) <- levels(meta$group)

    corfit <- duplicateCorrelation(expr_gene, design, block = meta$patient)
    fit <- lmFit(expr_gene, design, block = meta$patient, correlation = corfit$consensus)
    contrast <- makeContrasts(Atherosclerosis - Control, levels = design)
    fit <- contrasts.fit(fit, contrast) %>%
      eBayes()

    deg <- topTable(fit, number = Inf, adjust.method = "BH") %>%
      add_deg_status()
  } else {
    design <- model.matrix(~group, data = meta)
    fit <- lmFit(expr_gene, design) %>%
      eBayes()

    deg <- topTable(fit, coef = 2, number = Inf, adjust.method = "BH") %>%
      add_deg_status()
  }

  list(expr = expr_gene, pdata = pdata, group = group, meta = meta, deg = deg)
}

summarise_deg <- function(deg, cohort) {
  tibble(
    cohort = cohort,
    direction = c("up", "down", "stable", "total_sig"),
    n = c(
      sum(deg$change == "up"),
      sum(deg$change == "down"),
      sum(deg$change == "stable"),
      sum(deg$change %in% c("up", "down"))
    )
  )
}

gse28829 <- run_gse28829()
gse43292 <- run_gse43292(use_paired = use_paired_gse43292)
gse43292_paired <- run_gse43292(use_paired = TRUE)

write_tsv(
  gse28829$deg %>% rownames_to_column("gene"),
  file.path(result_dir, "GSE28829_limma_DEG.tsv")
)
write_tsv(
  gse43292$deg %>% rownames_to_column("gene"),
  file.path(result_dir, if_else(use_paired_gse43292, "GSE43292_paired_limma_DEG.tsv", "GSE43292_limma_DEG.tsv"))
)
write_tsv(
  gse43292$deg %>% rownames_to_column("gene"),
  file.path(result_dir, "GSE43292_unpaired_limma_DEG.tsv")
)
write_tsv(
  gse43292_paired$deg %>% rownames_to_column("gene"),
  file.path(result_dir, "GSE43292_paired_limma_DEG.tsv")
)

write_tsv(
  as.data.frame(gse28829$expr) %>% rownames_to_column("gene"),
  file.path(processed_dir, "GSE28829_gene_expression.tsv")
)
write_tsv(
  as.data.frame(gse43292$expr) %>% rownames_to_column("gene"),
  file.path(processed_dir, "GSE43292_gene_expression.tsv")
)

summary_table <- bind_rows(
  summarise_deg(gse28829$deg, "GSE28829"),
  summarise_deg(gse43292$deg, if_else(use_paired_gse43292, "GSE43292_paired", "GSE43292"))
)
write_tsv(summary_table, file.path(result_dir, "DEG_summary.tsv"))

up_28829 <- rownames(gse28829$deg)[gse28829$deg$change == "up"]
down_28829 <- rownames(gse28829$deg)[gse28829$deg$change == "down"]
up_43292 <- rownames(gse43292$deg)[gse43292$deg$change == "up"]
down_43292 <- rownames(gse43292$deg)[gse43292$deg$change == "down"]

consensus_up <- intersect(up_28829, up_43292)
consensus_down <- intersect(down_28829, down_43292)

consensus_deg <- bind_rows(
  tibble(gene = consensus_up, consensus_direction = "up"),
  tibble(gene = consensus_down, consensus_direction = "down")
) %>%
  arrange(consensus_direction, gene)

write_tsv(consensus_deg, file.path(result_dir, "consensus_DEGs_GSE28829_GSE43292.tsv"))
write_lines(consensus_up, file.path(result_dir, "consensus_up_genes.txt"))
write_lines(consensus_down, file.path(result_dir, "consensus_down_genes.txt"))

plot_volcano(
  gse28829$deg,
  file.path(figure_dir, "Figure1A_GSE28829_volcano.pdf"),
  file.path(preview_dir, "Figure1A_GSE28829_volcano.png")
)
plot_volcano(
  gse43292$deg,
  file.path(figure_dir, "Figure1B_GSE43292_volcano.pdf"),
  file.path(preview_dir, "Figure1B_GSE43292_volcano.png")
)

plot_consensus_venn(
  n1 = sum(gse28829$deg$change %in% c("up", "down")),
  n2 = sum(gse43292$deg$change %in% c("up", "down")),
  n_intersection = nrow(consensus_deg),
  outfile = file.path(figure_dir, "Figure1C_consensus_DEG_venn.pdf"),
  preview_outfile = file.path(preview_dir, "Figure1C_consensus_DEG_venn.png")
)

plot_deg_heatmap(
  gse28829$expr,
  gse28829$deg,
  gse28829$group,
  file.path(figure_s1_dir, "FigureS1A_GSE28829_DEG_heatmap.pdf"),
  file.path(preview_dir, "FigureS1A_GSE28829_DEG_heatmap.png")
)
plot_deg_heatmap(
  gse43292$expr,
  gse43292$deg,
  gse43292$meta$group,
  file.path(figure_s1_dir, "FigureS1B_GSE43292_DEG_heatmap.pdf"),
  file.path(preview_dir, "FigureS1B_GSE43292_DEG_heatmap.png")
)
plot_bag2_boxplot(
  gse28829$expr,
  tibble(sample = colnames(gse28829$expr), group = gse28829$group),
  "GSE28829",
  file.path(figure_2_dir, "Figure2G_GSE28829_BAG2_expression.pdf"),
  file.path(preview_dir, "Figure2G_GSE28829_BAG2_expression.png")
)
plot_bag2_boxplot(
  gse43292$expr,
  gse43292$meta,
  "GSE43292",
  file.path(figure_2_dir, "Figure2G_GSE43292_BAG2_expression.pdf"),
  file.path(preview_dir, "Figure2G_GSE43292_BAG2_expression.png")
)

paired_unpaired <- read_gse43292_logfc_comparison(
  current_paired = gse43292_paired$deg,
  current_unpaired = gse43292$deg
)
write_tsv(paired_unpaired, file.path(result_dir, "GSE43292_paired_vs_unpaired_limma_comparison.tsv"))

r_value <- cor(paired_unpaired$logFC_unpaired, paired_unpaired$logFC_paired, method = "pearson")
paired_unpaired <- paired_unpaired %>%
  mutate(Highlight = if_else(gene == "BAG2", "Target", "Normal"))

p_compare <- ggplot(paired_unpaired, aes(x = logFC_unpaired, y = logFC_paired)) +
  geom_point(
    data = paired_unpaired %>% filter(Highlight == "Normal"),
    color = "grey70",
    size = 1.2,
    alpha = 0.65
  ) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "black", linewidth = 1) +
  geom_smooth(method = "lm", se = FALSE, color = "#00468B", linewidth = 1.35) +
  geom_point(
    data = paired_unpaired %>% filter(Highlight == "Target"),
    color = "#ED0000",
    size = 3
  ) +
  geom_text(
    data = paired_unpaired %>% filter(Highlight == "Target"),
    aes(label = gene),
    vjust = -0.8,
    hjust = 0.35,
    color = "#ED0000",
    fontface = "bold",
    size = 4.5
  ) +
  annotate(
    "text",
    x = -1.95,
    y = 2.45,
    label = paste0("Pearson R = ", round(r_value, 4)),
    hjust = 0,
    vjust = 1,
    size = 4
  ) +
  coord_cartesian(xlim = c(-2.1, 2.6), ylim = c(-2.1, 2.6)) +
  theme_bw(base_size = 13) +
  labs(
    x = "log2 Fold Change (Primary Analysis: Unpaired)",
    y = "log2 Fold Change (Sensitivity Analysis: Paired)"
  ) +
  theme(
    panel.grid.minor = element_blank()
  )
ggsave(file.path(figure_s1_dir, "FigureS1C_GSE43292_paired_vs_unpaired_logFC.pdf"), p_compare, width = 5, height = 4.5)
ggsave(file.path(preview_dir, "FigureS1C_GSE43292_paired_vs_unpaired_logFC.png"), p_compare, width = 5, height = 4.5, dpi = 300)

message("DEG summary:")
print(summary_table)
message("Consensus up DEGs: ", length(consensus_up))
message("Consensus down DEGs: ", length(consensus_down))
message("Consensus total DEGs: ", nrow(consensus_deg))
