required_packages <- c(
  "Seurat", "dplyr", "ggplot2", "patchwork", "readr", "tibble"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0) {
  stop("Missing required packages: ", paste(missing_packages, collapse = ", "))
}

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(readr)
  library(tibble)
})

set.seed(20250222)

raw_dir <- file.path("data", "raw", "GSE159677")
processed_dir <- file.path("data", "processed", "single_cell", "GSE159677")
result_dir <- file.path("results", "figure2_S5_GSE159677")
preview_dir <- file.path("results", "preview")
figure_dir <- file.path("figures", "figure2_S5_GSE159677")

dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(preview_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

save_qc_figures <- identical(tolower(Sys.getenv("SAVE_QC_FIGURES", "false")), "true")

sample_info <- tibble(
  sample_id = c("AC1", "AC2", "AC3", "PA1", "PA2", "PA3"),
  gsm = c(
    "GSM4837523", "GSM4837525", "GSM4837527",
    "GSM4837524", "GSM4837526", "GSM4837528"
  ),
  original_condition = c("DIS", "DIS", "DIS", "HEA", "HEA", "HEA"),
  group = c(
    "Atherosclerosis", "Atherosclerosis", "Atherosclerosis",
    "Control", "Control", "Control"
  )
) %>%
  mutate(group = factor(group, levels = c("Control", "Atherosclerosis")))

cluster_annotation <- c(
  "T cell",
  "VSMCs",
  "Monocyte",
  "Endothelial cell",
  "Macrophage",
  "B cell",
  "Endothelial cell",
  "Fibroblast",
  "Mast cell",
  "Dendritic cell",
  "Endothelial cell"
)

find_10x_dir <- function(gsm) {
  candidates <- c(
    file.path(raw_dir, gsm),
    file.path(raw_dir, gsm, "filtered_feature_bc_matrix"),
    file.path("..", "single cell", "single", "data", gsm),
    file.path("..", "single cell", gsm, "filtered_feature_bc_matrix")
  )
  hit <- candidates[file.exists(file.path(candidates, "matrix.mtx.gz"))]
  if (length(hit) == 0) {
    hit <- candidates[file.exists(file.path(candidates, "matrix.mtx"))]
  }
  if (length(hit) == 0) {
    stop(
      "Cannot find 10X matrix for ", gsm,
      ". Place matrix.mtx(.gz), features.tsv(.gz), and barcodes.tsv(.gz) under ",
      file.path(raw_dir, gsm), "."
    )
  }
  hit[1]
}

save_pdf <- function(plot, path, width = 7, height = 5) {
  ggsave(path, plot, width = width, height = height, device = "pdf")
  preview_path <- file.path(preview_dir, paste0(tools::file_path_sans_ext(basename(path)), ".png"))
  ggsave(preview_path, plot, width = width, height = height, dpi = 300, bg = "white")
}

save_qc_pdf <- function(plot, path, width = 7, height = 5) {
  if (save_qc_figures) {
    save_pdf(plot, path, width = width, height = height)
  }
}

safe_save_rds <- function(object, path) {
  tryCatch(
    saveRDS(object, path, compress = FALSE),
    error = function(e) warning("Skipping RDS cache ", path, ": ", conditionMessage(e), call. = FALSE)
  )
}

read_one_sample <- function(sample_id, gsm, group, original_condition) {
  counts <- Read10X(data.dir = find_10x_dir(gsm))
  obj <- CreateSeuratObject(
    counts = counts,
    project = sample_id,
    min.cells = 3,
    min.features = 200
  )
  obj$sample_id <- sample_id
  obj$gsm <- gsm
  obj$group <- as.character(group)
  obj$original_condition <- original_condition
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
  obj
}

seurat_list <- vector("list", nrow(sample_info))
names(seurat_list) <- sample_info$sample_id

for (i in seq_len(nrow(sample_info))) {
  row <- sample_info[i, ]
  seurat_list[[row$sample_id]] <- read_one_sample(
    sample_id = row$sample_id,
    gsm = row$gsm,
    group = row$group,
    original_condition = row$original_condition
  )
}

merged <- merge(
  x = seurat_list[[1]],
  y = seurat_list[-1],
  add.cell.ids = sample_info$sample_id,
  project = "GSE159677"
)

if (exists("JoinLayers", mode = "function")) {
  merged <- JoinLayers(merged)
}

safe_save_rds(merged, file.path(processed_dir, "GSE159677_after_merge.rds"))

qc_before <- merged@meta.data %>%
  rownames_to_column("cell") %>%
  count(sample_id, group, name = "n_cells_before")

qc_violin_before <- VlnPlot(
  merged,
  features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
  group.by = "sample_id",
  pt.size = 0.05,
  ncol = 3
)
save_qc_pdf(
  qc_violin_before,
  file.path(figure_dir, "01_QC_violin_before_filtering.pdf"),
  width = 11,
  height = 4
)

qc_scatter_before <-
  FeatureScatter(merged, feature1 = "nCount_RNA", feature2 = "percent.mt") +
  FeatureScatter(merged, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
save_qc_pdf(
  qc_scatter_before,
  file.path(figure_dir, "02_QC_scatter_before_filtering.pdf"),
  width = 9,
  height = 4
)

nFeature_min <- 200
nFeature_max <- 6000
nCount_max <- 30000
mt_threshold <- 10

filtered <- subset(
  merged,
  subset =
    nFeature_RNA > nFeature_min &
      nFeature_RNA < nFeature_max &
      nCount_RNA < nCount_max &
      percent.mt < mt_threshold
)

qc_after <- filtered@meta.data %>%
  rownames_to_column("cell") %>%
  count(sample_id, group, name = "n_cells_after")

qc_summary <- full_join(qc_before, qc_after, by = c("sample_id", "group")) %>%
  mutate(retained_fraction = n_cells_after / n_cells_before)
write_csv(qc_summary, file.path(result_dir, "GSE159677_QC_cell_counts.csv"))

safe_save_rds(filtered, file.path(processed_dir, "GSE159677_after_filtering.rds"))

qc_violin_after <- VlnPlot(
  filtered,
  features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
  group.by = "sample_id",
  pt.size = 0.05,
  ncol = 3
)
save_qc_pdf(
  qc_violin_after,
  file.path(figure_dir, "03_QC_violin_after_filtering.pdf"),
  width = 11,
  height = 4
)

filtered <- NormalizeData(filtered, normalization.method = "LogNormalize", scale.factor = 10000)
filtered <- FindVariableFeatures(filtered, selection.method = "vst", nfeatures = 2000)

top_variable <- head(VariableFeatures(filtered), 10)
variable_plot <- LabelPoints(
  plot = VariableFeaturePlot(filtered),
  points = top_variable,
  repel = TRUE
)
save_qc_pdf(
  variable_plot,
  file.path(figure_dir, "04_variable_features_top10.pdf"),
  width = 7,
  height = 5
)

filtered <- ScaleData(filtered)
filtered <- RunPCA(filtered, features = VariableFeatures(filtered), npcs = 100)
safe_save_rds(filtered, file.path(processed_dir, "GSE159677_before_clustering.rds"))

save_qc_pdf(
  DimPlot(filtered, reduction = "pca", group.by = "group"),
  file.path(figure_dir, "05_PCA_by_group.pdf"),
  width = 6,
  height = 5
)

pc1_df <- tibble(
  cell = colnames(filtered),
  PC1 = Embeddings(filtered, reduction = "pca")[, 1],
  group = filtered$group,
  sample_id = filtered$sample_id
)
write_csv(pc1_df, file.path(result_dir, "GSE159677_PC1_by_cell.csv"))

pc1_plot <- ggplot(pc1_df, aes(x = sample_id, y = PC1, fill = group)) +
  geom_boxplot(outlier.shape = NA, width = 0.7) +
  geom_jitter(width = 0.15, size = 0.15, alpha = 0.25) +
  scale_fill_manual(values = c(Control = "#4E79A7", Atherosclerosis = "#C7433C")) +
  theme_classic(base_size = 10) +
  theme(legend.title = element_blank())
save_qc_pdf(pc1_plot, file.path(figure_dir, "06_PC1_by_sample.pdf"), width = 7, height = 4)

save_qc_pdf(
  ElbowPlot(filtered, ndims = 50),
  file.path(figure_dir, "07_ElbowPlot_50PCs.pdf"),
  width = 6,
  height = 4
)

dims_use <- 1:13
resolution_use <- 0.1

clustered <- FindNeighbors(filtered, dims = dims_use)
clustered <- FindClusters(clustered, resolution = resolution_use)
clustered <- RunUMAP(clustered, dims = dims_use, n.components = 2)

safe_save_rds(clustered, file.path(processed_dir, "GSE159677_clustered_dims13_res0.1.rds"))

save_qc_pdf(
  DimPlot(clustered, reduction = "umap", label = TRUE, label.size = 4),
  file.path(figure_dir, "08_UMAP_clusters_dims13_res0.1.pdf"),
  width = 6,
  height = 5
)

save_qc_pdf(
  DimPlot(clustered, reduction = "umap", split.by = "group", label = TRUE, label.size = 3),
  file.path(figure_dir, "09_UMAP_clusters_split_by_group.pdf"),
  width = 10,
  height = 5
)

run_full_marker_scan <- identical(tolower(Sys.getenv("RUN_FULL_MARKER_SCAN", "false")), "true")
if (run_full_marker_scan) {
  markers <- FindAllMarkers(
    clustered,
    only.pos = TRUE,
    min.pct = 0.2,
    logfc.threshold = 0.25
  )

  logfc_col <- if ("avg_log2FC" %in% colnames(markers)) {
    "avg_log2FC"
  } else if ("avg_logFC" %in% colnames(markers)) {
    "avg_logFC"
  } else {
    stop("Cannot find avg_log2FC or avg_logFC in FindAllMarkers output.")
  }

  top10_markers <- markers %>%
    group_by(cluster) %>%
    slice_max(order_by = .data[[logfc_col]], n = 10, with_ties = FALSE) %>%
    ungroup()
} else {
  markers <- tibble()
  top10_markers <- tibble()
  message("Skipping full FindAllMarkers scan. Set RUN_FULL_MARKER_SCAN=true to regenerate marker tables.")
}

if (run_full_marker_scan) {
  write_csv(markers, file.path(result_dir, "GSE159677_cluster_markers_all.csv"))
  write_csv(top10_markers, file.path(result_dir, "GSE159677_cluster_markers_top10.csv"))
}

if (length(levels(clustered)) != length(cluster_annotation)) {
  stop(
    "Expected ", length(cluster_annotation), " clusters for manual annotation, but found ",
    length(levels(clustered)), ". Recheck dims/resolution before applying the annotation map."
  )
}

names(cluster_annotation) <- levels(clustered)
annotated <- RenameIdents(clustered, cluster_annotation)
annotated$cell_type <- Idents(annotated)

annotation_table <- tibble(
  cluster = names(cluster_annotation),
  cell_type = unname(cluster_annotation)
)
write_csv(annotation_table, file.path(result_dir, "GSE159677_cluster_annotation_map.csv"))

cell_counts <- annotated@meta.data %>%
  rownames_to_column("cell") %>%
  count(sample_id, group, cell_type, name = "n_cells")
write_csv(cell_counts, file.path(result_dir, "GSE159677_cell_counts_by_sample_celltype.csv"))

safe_save_rds(annotated, file.path(processed_dir, "GSE159677_annotated_dims13_res0.1.rds"))

save_pdf(
  DimPlot(annotated, reduction = "umap", label = TRUE, pt.size = 0.4) +
    xlab("UMAP_1") +
    ylab("UMAP_2") +
    NoLegend(),
  file.path(figure_dir, "Figure2C_GSE159677_UMAP_annotated_celltypes.pdf"),
  width = 7,
  height = 5
)

marker_panel <- c(
  "CD3D", "CD3E", "CD79A", "MS4A1", "LYZ", "CD14", "FCGR3A",
  "C1QA", "C1QB", "ACTA2", "MYH11", "PECAM1", "VWF", "COL1A1",
  "DCN", "TPSAB1", "CPA3", "FCER1A", "CLEC10A"
)
marker_panel <- intersect(marker_panel, rownames(annotated))

if (length(marker_panel) > 0) {
  save_qc_pdf(
    DotPlot(annotated, features = marker_panel, group.by = "cell_type") +
      RotatedAxis(),
    file.path(figure_dir, "11_marker_dotplot_by_celltype.pdf"),
    width = 11,
    height = 4.5
  )
}

if (!"BAG2" %in% rownames(annotated)) {
  stop("BAG2 was not found in the GSE159677 Seurat object.")
}

bag2_celltype_palette <- setNames(
  c("#F8766D", "#C49A00", "#7CAE00", "#00BA38", "#00BFC4",
    "#00B0F6", "#619CFF", "#C77CFF", "#F564E3"),
  levels(annotated$cell_type)
)
figure_s5a <- VlnPlot(
  annotated,
  features = "BAG2",
  group.by = "cell_type",
  pt.size = 0,
  y.max = 0.00005
) +
  scale_fill_manual(values = bag2_celltype_palette, drop = FALSE) +
  labs(x = "Identity", y = "Expression Level", fill = NULL) +
  theme_classic(base_size = 10) +
  theme(
    plot.title = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "right",
    legend.text = element_text(size = 8),
    plot.margin = margin(5, 5, 5, 5)
  )
save_pdf(
  figure_s5a,
  file.path(figure_dir, "FigureS5A_GSE159677_BAG2_violin_by_celltype.pdf"),
  width = 6.2,
  height = 3.6
)

save_qc_pdf(
  FeaturePlot(annotated, features = "BAG2", reduction = "umap"),
  file.path(figure_dir, "12_BAG2_FeaturePlot_all_cells.pdf"),
  width = 6,
  height = 5
)

save_qc_pdf(
  DotPlot(annotated, features = "BAG2", group.by = "cell_type") +
    RotatedAxis(),
  file.path(figure_dir, "13_BAG2_DotPlot_by_celltype.pdf"),
  width = 7,
  height = 4
)

annotated$figure2_group <- factor(
  ifelse(annotated$group == "Atherosclerosis", "AC", "PA"),
  levels = c("AC", "PA")
)

save_pdf(
  DotPlot(annotated, features = "BAG2", group.by = "figure2_group",
          cols = c("grey90", "#1F4EA3"), dot.scale = 8) +
    labs(x = "Features", y = "Identity") +
    theme_classic(base_size = 11) +
    theme(
      axis.text.x = element_text(size = 12),
      axis.text.y = element_text(size = 12),
      legend.title = element_text(size = 9),
      legend.text = element_text(size = 8),
      legend.key.size = grid::unit(0.28, "cm"),
      plot.margin = margin(5, 5, 5, 5)
    ),
  file.path(figure_dir, "Figure2D_GSE159677_BAG2_expression_AC_vs_PA.pdf"),
  width = 4.2,
  height = 3.4
)

macrophage_subset <- subset(annotated, idents = "Macrophage")

save_qc_pdf(
  DotPlot(macrophage_subset, features = "BAG2", group.by = "group") +
    ggtitle("BAG2 expression in macrophages"),
  file.path(figure_dir, "15_BAG2_DotPlot_macrophages_by_group.pdf"),
  width = 5,
  height = 4
)

bag2_cell <- FetchData(annotated, vars = c("BAG2", "group", "sample_id", "cell_type")) %>%
  rownames_to_column("cell")
bag2_macrophage <- bag2_cell %>%
  filter(cell_type == "Macrophage")

bag2_summary_by_group <- bag2_cell %>%
  group_by(group) %>%
  summarise(
    mean_exp = mean(BAG2),
    median_exp = median(BAG2),
    positive_fraction = mean(BAG2 > 0),
    n_cells = n(),
    .groups = "drop"
  )

bag2_summary_by_celltype <- bag2_cell %>%
  group_by(cell_type, group) %>%
  summarise(
    mean_exp = mean(BAG2),
    median_exp = median(BAG2),
    positive_fraction = mean(BAG2 > 0),
    n_cells = n(),
    .groups = "drop"
  )

bag2_sample_level <- bag2_cell %>%
  group_by(sample_id, group, cell_type) %>%
  summarise(
    mean_exp = mean(BAG2),
    median_exp = median(BAG2),
    positive_fraction = mean(BAG2 > 0),
    n_cells = n(),
    .groups = "drop"
  )

write_csv(bag2_cell, file.path(result_dir, "GSE159677_BAG2_cell_level_values.csv"))
write_csv(bag2_summary_by_group, file.path(result_dir, "GSE159677_BAG2_summary_by_group.csv"))
write_csv(bag2_summary_by_celltype, file.path(result_dir, "GSE159677_BAG2_summary_by_celltype_group.csv"))
write_csv(bag2_sample_level, file.path(result_dir, "GSE159677_BAG2_sample_level_by_celltype.csv"))

bag2_tests <- tibble(
  comparison = c("all_cells_cell_level", "macrophages_cell_level"),
  p_value = c(
    wilcox.test(BAG2 ~ group, data = bag2_cell)$p.value,
    wilcox.test(BAG2 ~ group, data = bag2_macrophage)$p.value
  )
) %>%
  mutate(p_adj = p.adjust(p_value, method = "BH"))
write_csv(bag2_tests, file.path(result_dir, "GSE159677_BAG2_group_wilcox_tests.csv"))

message("GSE159677 overview complete.")
message("Filtered cells: ", ncol(annotated))
message("Figures written to: ", figure_dir)
