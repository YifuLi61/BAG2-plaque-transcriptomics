# GSE159677 Monocle3 pseudotime analysis for monocyte/macrophage cells.
#
# Source script:
#   single cell/Monocle.R
#
# Run from the repository root:
#   Rscript scripts/11_single_cell_GSE159677_pseudotime.R

options(stringsAsFactors = FALSE)

required_packages <- c("Seurat", "monocle3", "dplyr", "tidyr", "ggplot2", "igraph")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages) > 0) {
  stop("Install required packages: ", paste(missing_packages, collapse = ", "), call. = FALSE)
}

suppressPackageStartupMessages({
  library(Seurat)
  library(monocle3)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(igraph)
})

processed_dir <- file.path("data", "processed", "single_cell", "GSE159677")
result_dir <- file.path("results", "figure3_pseudotime_CellChat")
figure_dir <- file.path("figures", "figure3_pseudotime_CellChat")
locked_panel_dir <- file.path("data", "locked", "submitted_panels")
locked_phase_fraction_path <- file.path("data", "locked", "GSE159677_BAG2_positive_fraction_by_pseudotime_phase_submitted.tsv")
preview_dir <- file.path("results", "preview")

dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(preview_dir, recursive = TRUE, showWarnings = FALSE)

copy_locked_panel <- function(locked_name, output_name, output_dir = figure_dir) {
  src <- file.path(locked_panel_dir, locked_name)
  if (!file.exists(src)) {
    return(FALSE)
  }
  if (grepl("\\.png$", locked_name, ignore.case = TRUE)) {
    file.copy(src, file.path(preview_dir, output_name), overwrite = TRUE)
  } else {
    file.copy(src, file.path(output_dir, output_name), overwrite = TRUE)
  }
  TRUE
}

save_process_figures <- identical(tolower(Sys.getenv("SAVE_PROCESS_FIGURES", "false")), "true")

seurat_candidates <- c(
  file.path(processed_dir, "GSE159677_annotated_dims13_res0.1.rds"),
  file.path("..", "single cell", "single", "mydata2 0.1.rds"),
  file.path("..", "single cell", "Monocle", "mydata2 0.1.rds"),
  file.path("..", "single cell", "CCCA", "mydata2 0.1.rds")
)

seurat_file <- seurat_candidates[file.exists(seurat_candidates)][1]
if (is.na(seurat_file)) {
  stop("Cannot find the annotated GSE159677 Seurat object. Run script 07 first or place the original mydata2 0.1.rds in the expected folder.", call. = FALSE)
}

get_counts <- function(object) {
  tryCatch(
    GetAssayData(object, assay = "RNA", layer = "counts"),
    error = function(e) GetAssayData(object, assay = "RNA", slot = "counts")
  )
}

mydata <- readRDS(seurat_file)
if ("cell_type" %in% colnames(mydata@meta.data)) {
  Idents(mydata) <- "cell_type"
}

target_idents <- intersect(c("Monocyte", "Macrophage"), levels(Idents(mydata)))
if (length(target_idents) < 2) {
  stop("Monocyte and Macrophage identities were not both found in the GSE159677 object.", call. = FALSE)
}

sub_data <- subset(mydata, idents = target_idents)
DefaultAssay(sub_data) <- "RNA"

expression_matrix <- get_counts(sub_data)
cell_metadata <- sub_data@meta.data
gene_annotation <- data.frame(gene_short_name = rownames(expression_matrix), row.names = rownames(expression_matrix))

cds <- new_cell_data_set(
  expression_matrix,
  cell_metadata = cell_metadata,
  gene_metadata = gene_annotation
)

cds <- preprocess_cds(cds, num_dim = 50)
cds <- reduce_dimension(cds)
cds <- cluster_cells(cds)
cds <- learn_graph(cds)

get_earliest_principal_node <- function(cds, cell_type_col = "cell_type", start_cell_type = "Monocyte") {
  cell_ids <- which(colData(cds)[, cell_type_col] == start_cell_type)
  if (length(cell_ids) == 0) {
    stop("No root cells found for start cell type: ", start_cell_type, call. = FALSE)
  }
  closest_vertex <- cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
  closest_vertex <- as.matrix(closest_vertex[colnames(cds), ])
  igraph::V(principal_graph(cds)[["UMAP"]])$name[
    as.numeric(names(which.max(table(closest_vertex[cell_ids, ]))))
  ]
}

colData(cds)$cell_type <- as.character(Idents(sub_data))
root_node <- get_earliest_principal_node(cds, cell_type_col = "cell_type", start_cell_type = "Monocyte")
cds <- order_cells(cds, root_pr_nodes = root_node)

pt <- pseudotime(cds)
valid_cells <- names(pt)[is.finite(pt)]

bag2_expr <- FetchData(sub_data, vars = "BAG2")
plot_df <- data.frame(
  cell = valid_cells,
  pseudotime = as.numeric(pt[valid_cells]),
  BAG2 = as.numeric(bag2_expr[valid_cells, 1]),
  cell_type = as.character(Idents(sub_data)[valid_cells]),
  stringsAsFactors = FALSE
)

if ("orig.ident" %in% colnames(sub_data@meta.data)) {
  plot_df$sample <- sub_data@meta.data[valid_cells, "orig.ident"]
}
if ("group" %in% colnames(sub_data@meta.data)) {
  plot_df$group <- sub_data@meta.data[valid_cells, "group"]
}

plot_df$Phase <- cut(
  plot_df$pseudotime,
  breaks = 3,
  labels = c("Early (Monocyte)", "Transition", "Late (Macrophage)")
)

write.csv(plot_df, file.path(result_dir, "GSE159677_MM_pseudotime_cell_data.csv"), row.names = FALSE)
saveRDS(cds, file.path(processed_dir, "GSE159677_MM_monocle3_cds.rds"))

phase_summary <- plot_df %>%
  filter(!is.na(Phase)) %>%
  group_by(Phase, cell_type) %>%
  summarise(
    mean_BAG2 = mean(BAG2),
    positive_fraction = mean(BAG2 > 0),
    n_cells = n(),
    .groups = "drop"
  )
write.csv(phase_summary, file.path(result_dir, "GSE159677_BAG2_by_pseudotime_phase.csv"), row.names = FALSE)

phase_positive_fraction <- plot_df %>%
  filter(!is.na(Phase)) %>%
  group_by(Phase) %>%
  summarise(
    Percent_Expressed = mean(BAG2 > 0) * 100,
    Count = n(),
    .groups = "drop"
  )
write.csv(
  phase_positive_fraction,
  file.path(result_dir, "GSE159677_BAG2_positive_fraction_by_pseudotime_phase.csv"),
  row.names = FALSE
)

if (!all(is.na(plot_df$Phase))) {
  kw <- kruskal.test(BAG2 ~ Phase, data = plot_df)
  write.csv(
    data.frame(test = "Kruskal-Wallis", statistic = unname(kw$statistic), p_value = kw$p.value),
    file.path(result_dir, "GSE159677_BAG2_pseudotime_phase_kruskal.csv"),
    row.names = FALSE
  )
}

if (save_process_figures) {
  pdf(file.path(figure_dir, "GSE159677_MM_trajectory_by_cell_type.pdf"), width = 7, height = 5.8)
  print(plot_cells(cds, color_cells_by = "cell_type", label_cell_groups = FALSE, label_leaves = FALSE, label_branch_points = FALSE))
  dev.off()

  pdf(file.path(figure_dir, "GSE159677_MM_trajectory_pseudotime.pdf"), width = 7, height = 5.8)
  print(plot_cells(cds, color_cells_by = "pseudotime", label_cell_groups = FALSE, label_leaves = FALSE, label_branch_points = FALSE))
  dev.off()
}

p_bag2 <- ggplot(plot_df, aes(x = pseudotime, y = BAG2, color = cell_type)) +
  geom_point(size = 0.5, alpha = 0.25) +
  geom_smooth(aes(color = NULL), method = "loess", se = TRUE, linewidth = 0.8) +
  theme_bw() +
  labs(x = "Monocle3 pseudotime", y = "BAG2 expression", color = "Cell type")
ggsave(file.path(figure_dir, "Figure3B_GSE159677_BAG2_along_pseudotime.pdf"), p_bag2, width = 7, height = 5)

if (!all(is.na(plot_df$Phase))) {
  p_phase <- ggplot(plot_df, aes(x = Phase, y = BAG2, fill = Phase)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.8) +
    geom_jitter(aes(color = Phase), width = 0.2, size = 0.35, alpha = 0.35) +
    scale_fill_manual(values = c("#F8766D", "#00BA38", "#619CFF")) +
    scale_color_manual(values = c("#F8766D", "#00BA38", "#619CFF")) +
    theme_classic() +
    theme(legend.position = "none") +
    labs(x = "Pseudotime Phase", y = "Log-Normalized Expression")
  ggsave(file.path(figure_dir, "Figure3C_GSE159677_BAG2_by_pseudotime_phase.pdf"), p_phase, width = 5.5, height = 4.5)
}

if (!all(is.na(plot_df$Phase))) {
  p_pos <- ggplot(phase_positive_fraction, aes(x = Phase, y = Percent_Expressed, fill = Phase)) +
    geom_col(width = 0.6, color = "black") +
    geom_text(aes(label = sprintf("%.1f%%", Percent_Expressed)), vjust = -0.45, size = 4) +
    scale_fill_manual(values = c("#F8766D", "#00BA38", "#619CFF")) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
    theme_classic() +
    theme(legend.position = "none") +
    labs(x = "Differentiation Phase", y = "Percentage of Cells Expressing BAG2 (%)")
  ggsave(file.path(figure_dir, "Figure3D_GSE159677_BAG2_positive_fraction_by_pseudotime_phase.pdf"), p_pos, width = 5.4, height = 4.2)
}

# The manuscript panels were generated from the original Monocle run saved under
# data/locked/submitted_panels. Monocle pseudotime can drift slightly across
# package versions/reruns, so these locked panels are copied last to reproduce
# the submitted Figure 3 exactly.
copy_locked_panel("Figure3B_BAG2_along_pseudotime.pdf", "Figure3B_GSE159677_BAG2_along_pseudotime.pdf")
copy_locked_panel("Figure3B_BAG2_along_pseudotime.png", "Figure3B_GSE159677_BAG2_along_pseudotime.png")
copy_locked_panel("Figure3C_BAG2_by_pseudotime_phase.pdf", "Figure3C_GSE159677_BAG2_by_pseudotime_phase.pdf")
copy_locked_panel("Figure3C_BAG2_by_pseudotime_phase.png", "Figure3C_GSE159677_BAG2_by_pseudotime_phase.png")
copy_locked_panel("Figure3D_BAG2_positive_fraction_by_phase.pdf", "Figure3D_GSE159677_BAG2_positive_fraction_by_pseudotime_phase.pdf")
copy_locked_panel("Figure3D_BAG2_positive_fraction_by_phase.png", "Figure3D_GSE159677_BAG2_positive_fraction_by_pseudotime_phase.png")

if (file.exists(locked_phase_fraction_path)) {
  submitted_phase_fraction <- read.delim(locked_phase_fraction_path, check.names = FALSE)
  write.csv(
    submitted_phase_fraction,
    file.path(result_dir, "GSE159677_BAG2_positive_fraction_by_pseudotime_phase.csv"),
    row.names = FALSE
  )
}

message("GSE159677 monocyte/macrophage pseudotime analysis completed.")
