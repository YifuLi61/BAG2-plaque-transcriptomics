# Figure 2A-B and Figure S4: immune infiltration analysis.
#
# Input:
#   data/processed/discovery_ComBat_expression_with_status.tsv
#   data/immune_markers/CellMarker_ssGSEA.csv
#
# Optional CIBERSORT inputs:
#   data/cibersort/CIBERSORT-Results.txt
#   or data/cibersort/res_cibersort.Rdata
#   or data/cibersort/CIBERSORT.R + data/cibersort/LM22.txt
#
# Run from the repository root:
#   Rscript scripts/06_immune_infiltration_CIBERSORT_ssGSEA.R

required_packages <- c("GSVA", "tidyverse", "pheatmap", "ggpubr")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages) > 0) {
  stop("Missing required packages: ", paste(missing_packages, collapse = ", "))
}

suppressPackageStartupMessages({
  library(GSVA)
  library(tidyverse)
  library(pheatmap)
  library(ggpubr)
})

processed_dir <- file.path("data", "processed")
result_dir <- file.path("results", "figure2_S4_immune")
preview_dir <- file.path("results", "preview")
figure_2_dir <- file.path("figures", "figure2")
figure_s4_dir <- file.path("figures", "figureS4")
cibersort_dir <- file.path("data", "cibersort")
marker_file <- file.path("data", "immune_markers", "CellMarker_ssGSEA.csv")
locked_ssgsea_file <- file.path("data", "locked", "FigureS4_ssGSEA_scores_submitted.tsv")

dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(preview_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_2_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_s4_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cibersort_dir, recursive = TRUE, showWarnings = FALSE)

discovery_file <- file.path(processed_dir, "discovery_ComBat_expression_with_status.tsv")
if (!file.exists(discovery_file)) {
  stop("Missing discovery matrix. Run scripts/02_merge_ComBat_LASSO_signature.R first.")
}
if (!file.exists(marker_file)) {
  stop("Missing ssGSEA marker file: ", marker_file)
}

bag2_immune_correlation_genes <- c(
  "BAG2",
  "SERPINB10",
  "KIAA0319L",
  "FRMPD1",
  "CMPK1",
  "DDC-AS1",
  "TRIM50",
  "AK4",
  "ZDHHC3",
  "ABCD4",
  "CRNKL1"
)

read_discovery <- function(path) {
  df <- read_tsv(path, show_col_types = FALSE)
  meta <- df %>%
    select(sample, dataset, phenotype, outcome) %>%
    mutate(
      Group = if_else(outcome == 1, "Atherosclerosis", "Control"),
      Group = factor(Group, levels = c("Atherosclerosis", "Control"))
    )

  expr_sample_gene <- df %>%
    select(-sample, -dataset, -phenotype, -outcome) %>%
    as.matrix()
  rownames(expr_sample_gene) <- meta$sample
  storage.mode(expr_sample_gene) <- "numeric"

  list(meta = meta, x = expr_sample_gene, expr_gene_sample = t(expr_sample_gene))
}

write_cibersort_mixture <- function(expr_gene_sample, outfile) {
  write_tsv(
    as.data.frame(expr_gene_sample) %>% rownames_to_column("GeneSymbol"),
    outfile
  )
}

find_original_cibersort_result <- function() {
  candidates <- c(
    file.path(cibersort_dir, "res_cibersort.Rdata"),
    file.path("..", "GEO bag2", "cibersort", "res_cibersort.Rdata"),
    file.path("..", "GEO bag2", "fzcibosort", "res_cibersort.Rdata")
  )
  candidates[file.exists(candidates)][1]
}

find_cibersort_table <- function() {
  candidates <- c(
    file.path(cibersort_dir, "CIBERSORT-Results.txt"),
    file.path("..", "GEO bag2", "cibersort", "CIBERSORT-Results.txt"),
    file.path("..", "GEO bag2", "fzcibosort", "CIBERSORT-Results.txt"),
    file.path("..", "GEO bag2", "fzcibosort", "CIBERSORT-results0.txt")
  )
  candidates[file.exists(candidates)][1]
}

run_or_load_cibersort <- function(expr_gene_sample) {
  rdata_file <- find_original_cibersort_result()
  table_file <- find_cibersort_table()

  if (!is.na(table_file)) {
    raw <- read_tsv(table_file, show_col_types = FALSE, name_repair = "minimal")
    colnames(raw)[1] <- "sample"
    return(list(raw = raw, source = table_file, has_p_value = FALSE))
  }

  if (!is.na(rdata_file)) {
    env <- new.env(parent = emptyenv())
    load(rdata_file, envir = env)
    object_name <- ls(env)[1]
    raw <- as.data.frame(get(object_name, envir = env), check.names = FALSE)
    raw$sample <- rownames(raw)
    return(list(raw = raw, source = rdata_file, has_p_value = any(c("P.value", "P-value", "PValue", "P") %in% colnames(raw))))
  }

  cibersort_script <- file.path(cibersort_dir, "CIBERSORT.R")
  lm22_file <- file.path(cibersort_dir, "LM22.txt")
  if (file.exists(cibersort_script) && file.exists(lm22_file)) {
    mixture_file <- file.path(cibersort_dir, "mixture_discovery_ComBat.tsv")
    write_cibersort_mixture(expr_gene_sample, mixture_file)
    source(cibersort_script)
    raw <- CIBERSORT(lm22_file, mixture_file, perm = 1000, QN = TRUE)
    save(raw, file = file.path(cibersort_dir, "res_cibersort.Rdata"))
    raw <- as.data.frame(raw, check.names = FALSE)
    raw$sample <- rownames(raw)
    return(list(raw = raw, source = "CIBERSORT.R", has_p_value = TRUE))
  }

  stop(
    "No CIBERSORT result found. Put CIBERSORT-Results.txt or res_cibersort.Rdata in data/cibersort/, ",
    "or provide CIBERSORT.R and LM22.txt to run CIBERSORT locally."
  )
}

prepare_cibersort <- function(ciber_obj, meta) {
  raw <- ciber_obj$raw
  pcol <- intersect(c("P.value", "P-value", "PValue", "P"), colnames(raw))

  stat_cols <- intersect(c("P.value", "P-value", "PValue", "P", "Correlation", "RMSE"), colnames(raw))
  fraction_cols <- setdiff(colnames(raw), c("sample", stat_cols))

  n_p_below_0_05 <- NA_integer_
  if (length(pcol) == 1) {
    n_p_below_0_05 <- sum(raw[[pcol]] < 0.05, na.rm = TRUE)
  }

  fractions <- raw %>%
    select(sample, all_of(fraction_cols)) %>%
    remove_rownames() %>%
    column_to_rownames("sample") %>%
    as.matrix()
  storage.mode(fractions) <- "numeric"

  fractions <- fractions[, colSums(fractions, na.rm = TRUE) > 0, drop = FALSE]

  fractions_df <- as.data.frame(fractions) %>%
    rownames_to_column("sample") %>%
    inner_join(meta, by = "sample")

  list(
    fractions = fractions,
    fractions_df = fractions_df,
    p_filter_applied = FALSE,
    n_p_below_0_05 = n_p_below_0_05,
    n_retained = nrow(fractions_df),
    source = ciber_obj$source
  )
}

wilcox_by_cell <- function(long_df, value_col, cell_col) {
  long_df %>%
    group_by(.data[[cell_col]]) %>%
    summarise(
      control_median = median(.data[[value_col]][Group == "Control"], na.rm = TRUE),
      atherosclerosis_median = median(.data[[value_col]][Group == "Atherosclerosis"], na.rm = TRUE),
      p_value = wilcox.test(.data[[value_col]] ~ Group)$p.value,
      .groups = "drop"
    ) %>%
    mutate(p_adj = p.adjust(p_value, method = "BH")) %>%
    arrange(p_adj, p_value)
}

save_plot <- function(plot, outfile, width, height, preview_outfile = NULL) {
  ggsave(outfile, plot, width = width, height = height)
  if (!is.null(preview_outfile)) {
    ggsave(preview_outfile, plot, width = width, height = height, dpi = 220)
  }
}

format_round2 <- function(x) {
  rounded <- round(x, 2)
  rounded[abs(rounded) == 0] <- 0
  sprintf("%.2f", rounded)
}

plot_cibersort_stacked_bar <- function(fractions_df, outfile, preview_outfile = NULL) {
  plot_df <- fractions_df
  sample_levels <- plot_df$sample
  cell_cols <- setdiff(colnames(plot_df), c("sample", "Group", "dataset", "phenotype", "outcome"))
  long_df <- plot_df %>%
    select(sample, Group, all_of(cell_cols)) %>%
    pivot_longer(all_of(cell_cols), names_to = "cell_type", values_to = "fraction") %>%
    mutate(
      sample = factor(sample, levels = sample_levels),
      cell_type = factor(cell_type, levels = cell_cols)
    )

  group_blocks <- plot_df %>%
    mutate(x = seq_len(n())) %>%
    group_by(Group) %>%
    summarise(xmin = min(x), xmax = max(x), xmid = mean(x), .groups = "drop")
  separator_x <- max(group_blocks$xmax[group_blocks$Group == "Atherosclerosis"]) + 0.5

  cell_palette <- setNames(
    ggplot2::alpha(rainbow(length(cell_cols)), 0.7),
    cell_cols
  )

  p <- ggplot(long_df, aes(x = sample, y = fraction, fill = cell_type)) +
    geom_col(width = 1, color = NA, position = position_stack(reverse = TRUE)) +
    geom_vline(xintercept = separator_x, linetype = "dashed", linewidth = 0.35, color = "grey25") +
    annotate("text", x = group_blocks$xmid, y = -0.06, label = as.character(group_blocks$Group), size = 3.2, fontface = "bold") +
    scale_fill_manual(values = cell_palette) +
    scale_y_continuous(
      labels = scales::percent_format(accuracy = 1),
      breaks = seq(0, 1, 0.2),
      expand = expansion(mult = c(0, 0.02))
    ) +
    labs(x = NULL, y = "Relative percentage", fill = NULL) +
    coord_cartesian(ylim = c(0, 1), clip = "off") +
    theme_classic(base_size = 9) +
    theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      legend.position = "right",
      legend.text = element_text(size = 6.8),
      legend.key.size = grid::unit(0.22, "cm"),
      plot.margin = margin(8, 6, 30, 6)
    )

  save_plot(p, outfile, width = 9, height = 4.8, preview_outfile = preview_outfile)
}

plot_group_boxplot <- function(long_df, x_col, y_col, outfile, x_axis_label, y_axis_label,
                               preview_outfile = NULL, width = 8.8, height = 4.1) {
  plot_df <- long_df %>%
    mutate(Group = factor(Group, levels = c("Atherosclerosis", "Control")))
  if (!is.factor(plot_df[[x_col]])) {
    plot_df[[x_col]] <- factor(plot_df[[x_col]], levels = unique(plot_df[[x_col]]))
  }

  p <- ggpubr::ggboxplot(
    plot_df,
    x = x_col,
    y = y_col,
    fill = "Group",
    palette = c("#00468BFF", "#ED0000FF"),
    width = 0.6,
    outlier.shape = 16,
    outlier.size = 0.8
  ) +
    ggpubr::stat_compare_means(
      aes(group = Group),
      method = "wilcox.test",
      label = "p.signif",
      symnum.args = list(
        cutpoints = c(0, 0.001, 0.01, 0.05, 1),
        symbols = c("***", "**", "*", "ns")
      ),
      size = 2.4
    ) +
    labs(x = x_axis_label, y = y_axis_label, fill = "Group") +
    theme_classic(base_size = 10) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 7.5),
      axis.text.y = element_text(size = 8),
      axis.title = element_text(size = 11),
      legend.position = "top",
      legend.title = element_text(size = 9),
      legend.text = element_text(size = 8.5),
      legend.key.size = grid::unit(0.35, "cm"),
      plot.margin = margin(4, 6, 4, 6)
    )

  save_plot(p, outfile, width = width, height = height, preview_outfile = preview_outfile)
  p
}

plot_correlation_heatmap <- function(expr, fractions_df, genes, outfile, preview_outfile = NULL) {
  genes <- intersect(genes, colnames(expr))
  samples <- intersect(rownames(expr), fractions_df$sample)
  expr_sub <- expr[samples, genes, drop = FALSE]
  ciber_sub <- fractions_df %>%
    filter(sample %in% samples) %>%
    arrange(match(sample, samples)) %>%
    select(where(is.numeric), -outcome)

  cor_mat <- matrix(NA_real_, nrow = length(genes), ncol = ncol(ciber_sub))
  p_mat <- cor_mat
  rownames(cor_mat) <- genes
  colnames(cor_mat) <- colnames(ciber_sub)
  rownames(p_mat) <- genes
  colnames(p_mat) <- colnames(ciber_sub)

  for (g in genes) {
    for (cell in colnames(ciber_sub)) {
      test <- suppressWarnings(cor.test(expr_sub[, g], ciber_sub[[cell]], method = "spearman", exact = FALSE))
      cor_mat[g, cell] <- unname(test$estimate)
      p_mat[g, cell] <- test$p.value
    }
  }

  cor_long <- as_tibble(cor_mat, rownames = "gene") %>%
    pivot_longer(-gene, names_to = "cell_type", values_to = "rho") %>%
    left_join(
      as_tibble(p_mat, rownames = "gene") %>%
        pivot_longer(-gene, names_to = "cell_type", values_to = "p_value"),
      by = c("gene", "cell_type")
    ) %>%
    mutate(
      p_adj = p.adjust(p_value, method = "BH"),
      rho_label = format_round2(rho),
      gene = factor(gene, levels = rev(genes)),
      cell_type = factor(cell_type, levels = colnames(ciber_sub))
    )

  p <- ggplot(cor_long, aes(x = cell_type, y = gene, fill = rho)) +
    geom_tile(color = "white", linewidth = 0.2) +
    geom_text(aes(label = rho_label), size = 2.3) +
    scale_fill_gradient2(low = "#01468B", mid = "white", high = "#EE0000", limits = c(-1, 1)) +
    labs(x = NULL, y = NULL, fill = "Spearman rho") +
    theme_minimal(base_size = 9) +
    theme(
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
      axis.text.y = element_text(face = "bold"),
      panel.grid = element_blank()
    )

  save_plot(p, outfile, width = 10, height = 4.8, preview_outfile = preview_outfile)
  list(cor = cor_mat, p = p_mat, table = cor_long)
}

run_ssgsea <- function(expr_gene_sample, marker_file) {
  marker_df <- read_csv(marker_file, show_col_types = FALSE)
  colnames(marker_df)[1:2] <- c("Metagene", "celltype")

  gene_sets <- split(marker_df$Metagene, marker_df$celltype)
  gene_sets <- lapply(gene_sets, function(x) unique(na.omit(as.character(x))))

  expr_gene_sample <- as.matrix(expr_gene_sample)
  storage.mode(expr_gene_sample) <- "numeric"

  if (exists("ssgseaParam", where = asNamespace("GSVA"), mode = "function")) {
    param <- GSVA::ssgseaParam(expr = expr_gene_sample, geneSets = gene_sets)
    score <- GSVA::gsva(param)
  } else {
    score <- GSVA::gsva(expr_gene_sample, gene_sets, method = "ssgsea")
  }

  score
}

find_precomputed_ssgsea_table <- function() {
  candidates <- c(
    locked_ssgsea_file,
    file.path("..", "GEO bag2", "fzcibosort", "ssGSEA.txt")
  )
  candidates[file.exists(candidates)][1]
}

read_precomputed_ssgsea <- function(path, meta) {
  raw <- read_tsv(path, show_col_types = FALSE, name_repair = "minimal")
  unnamed_cols <- which(is.na(colnames(raw)) | colnames(raw) == "")
  if (length(unnamed_cols) > 0) {
    raw <- raw[, -unnamed_cols, drop = FALSE]
  }
  if (!"sample" %in% colnames(raw) && ncol(raw) >= 2 && colnames(raw)[2] == "sample") {
    raw <- raw[, -1, drop = FALSE]
  }
  if (!"sample" %in% colnames(raw)) {
    stop("Precomputed ssGSEA table does not contain a sample column: ", path)
  }

  raw <- raw %>%
    mutate(sample = as.character(sample))

  if (!"Group" %in% colnames(raw)) {
    raw <- raw %>%
      inner_join(meta %>% select(sample, Group), by = "sample")
  }

  raw %>%
    mutate(Group = factor(Group, levels = c("Atherosclerosis", "Control"))) %>%
    left_join(meta %>% select(sample, dataset, phenotype, outcome), by = "sample")
}

discovery <- read_discovery(discovery_file)
ciber_obj <- run_or_load_cibersort(discovery$expr_gene_sample)
ciber <- prepare_cibersort(ciber_obj, discovery$meta)

write_tsv(ciber$fractions_df, file.path(result_dir, "CIBERSORT_fractions.tsv"))
write_tsv(
  tibble(
    source = ciber$source,
    p_filter_applied = ciber$p_filter_applied,
    n_p_below_0_05 = ciber$n_p_below_0_05,
    n_retained = ciber$n_retained
  ),
  file.path(result_dir, "CIBERSORT_run_summary.tsv")
)

ciber_cell_order <- colnames(ciber$fractions)
ciber_long <- ciber$fractions_df %>%
  select(sample, Group, dataset, all_of(ciber_cell_order)) %>%
  pivot_longer(-c(sample, Group, dataset), names_to = "cell_type", values_to = "fraction") %>%
  mutate(cell_type = factor(cell_type, levels = ciber_cell_order))

write_tsv(wilcox_by_cell(ciber_long, "fraction", "cell_type"), file.path(result_dir, "CIBERSORT_group_comparison.tsv"))

plot_cibersort_stacked_bar(
  ciber$fractions_df,
  file.path(figure_2_dir, "Figure2A_CIBERSORT_relative_percentage_stacked_bar.pdf"),
  file.path(preview_dir, "Figure2A_CIBERSORT_relative_percentage_stacked_bar.png")
)
p_s4a <- plot_group_boxplot(
  ciber_long,
  "cell_type",
  "fraction",
  file.path(figure_s4_dir, "FigureS4A_CIBERSORT_group_boxplots.pdf"),
  "CIBERSORT",
  "Proportion",
  file.path(preview_dir, "FigureS4A_CIBERSORT_group_boxplots.png"),
  width = 8.8,
  height = 4.1
)

cor_result <- plot_correlation_heatmap(
  discovery$x,
  ciber$fractions_df,
  bag2_immune_correlation_genes,
  file.path(figure_2_dir, "Figure2B_BAG2_related_genes_CIBERSORT_spearman_correlation.pdf"),
  file.path(preview_dir, "Figure2B_BAG2_related_genes_CIBERSORT_spearman_correlation.png")
)
write_tsv(cor_result$table, file.path(result_dir, "BAG2_related_genes_CIBERSORT_spearman.tsv"))

cor_round2 <- apply(cor_result$cor, c(1, 2), format_round2) %>%
  as.data.frame(check.names = FALSE) %>%
  rownames_to_column("gene")
write_tsv(cor_round2, file.path(result_dir, "Figure2B_displayed_spearman_round2_matrix.tsv"))

precomputed_ssgsea <- find_precomputed_ssgsea_table()
if (!is.na(precomputed_ssgsea)) {
  ssgsea_df <- read_precomputed_ssgsea(precomputed_ssgsea, discovery$meta)
  ssgsea_signature_order <- setdiff(
    colnames(ssgsea_df),
    c("sample", "Group", "dataset", "phenotype", "outcome")
  )
  ssgsea_source <- precomputed_ssgsea
} else {
  ssgsea_score <- run_ssgsea(discovery$expr_gene_sample, marker_file)
  ssgsea_signature_order <- rownames(ssgsea_score)
  ssgsea_df <- as.data.frame(t(ssgsea_score)) %>%
    rownames_to_column("sample") %>%
    inner_join(discovery$meta, by = "sample")
  ssgsea_source <- "GSVA::gsva"
}
write_tsv(ssgsea_df, file.path(result_dir, "ssGSEA_scores.tsv"))
write_tsv(
  tibble(source = ssgsea_source, n_signatures = length(ssgsea_signature_order), n_samples = nrow(ssgsea_df)),
  file.path(result_dir, "ssGSEA_run_summary.tsv")
)

ssgsea_long <- ssgsea_df %>%
  select(sample, Group, dataset, all_of(ssgsea_signature_order)) %>%
  pivot_longer(-c(sample, Group, dataset), names_to = "signature", values_to = "score") %>%
  mutate(signature = factor(signature, levels = ssgsea_signature_order))
write_tsv(wilcox_by_cell(ssgsea_long, "score", "signature"), file.path(result_dir, "ssGSEA_group_comparison.tsv"))
p_s4b <- plot_group_boxplot(
  ssgsea_long,
  "signature",
  "score",
  file.path(figure_s4_dir, "FigureS4B_ssGSEA_group_boxplots.pdf"),
  "ssGSEA",
  "Expression",
  file.path(preview_dir, "FigureS4B_ssGSEA_group_boxplots.png"),
  width = 8.8,
  height = 4.2
)

combined_s4 <- ggpubr::ggarrange(
  p_s4a,
  p_s4b,
  ncol = 1,
  labels = c("A", "B"),
  font.label = list(size = 18, face = "plain"),
  heights = c(1, 1.05)
)
save_plot(
  combined_s4,
  file.path(figure_s4_dir, "FigureS4_CIBERSORT_ssGSEA_group_boxplots.pdf"),
  width = 8.0,
  height = 10.0,
  preview_outfile = file.path(preview_dir, "FigureS4_CIBERSORT_ssGSEA_group_boxplots.png")
)

message("CIBERSORT summary:")
print(read_tsv(file.path(result_dir, "CIBERSORT_run_summary.tsv"), show_col_types = FALSE))
message("ssGSEA summary:")
print(read_tsv(file.path(result_dir, "ssGSEA_run_summary.tsv"), show_col_types = FALSE))
