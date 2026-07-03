required_packages <- c(
  "Seurat", "dplyr", "ggplot2", "patchwork", "readr", "tibble",
  "data.table", "Matrix", "scales", "tidyr", "edgeR"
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
  library(data.table)
  library(Matrix)
  library(scales)
  library(tidyr)
  library(edgeR)
})

set.seed(20250604)

raw_dir <- file.path("data", "raw", "GSE260657")
raw_txt_dir <- file.path(raw_dir, "raw_txt")
processed_dir <- file.path("data", "processed", "single_cell", "GSE260657")
result_dir <- file.path("results", "figure2_S5_GSE260657")
preview_dir <- file.path("results", "preview")
figure_dir <- file.path("figures", "figure2_S5_GSE260657")

dir.create(raw_txt_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(preview_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

save_qc_figures <- identical(tolower(Sys.getenv("SAVE_QC_FIGURES", "false")), "true")

sample_info <- tibble(
  file = c(
    "GSM8121894_athero_human_1.txt.gz",
    "GSM8121895_athero_human_2.txt.gz",
    "GSM8121896_athero_human_3.txt.gz",
    "GSM8121897_athero_human_4.txt.gz",
    "GSM8121898_athero_human_5.txt.gz",
    "GSM8121899_athero_human_6.txt.gz",
    "GSM8121900_athero_human_7.txt.gz",
    "GSM8121901_athero_human_8.txt.gz",
    "GSM8121902_athero_human_9.txt.gz",
    "GSM8121903_athero_human_10.txt.gz",
    "GSM8121904_athero_human_11.txt.gz",
    "GSM8121905_athero_human_12.txt.gz",
    "GSM8121906_athero_human_13.txt.gz",
    "GSM8121907_athero_human_14.txt.gz",
    "GSM8121908_athero_human_15.txt.gz"
  ),
  sample = paste0("Human", 1:15),
  group = c(
    "Asymptomatic", "Asymptomatic", "Asymptomatic", "Symptomatic",
    "Asymptomatic", "Symptomatic", "Symptomatic", "Symptomatic",
    "Asymptomatic", "Symptomatic", "Symptomatic", "Symptomatic",
    "Asymptomatic", "Asymptomatic", "Symptomatic"
  )
) %>%
  mutate(group = factor(group, levels = c("Asymptomatic", "Symptomatic")))

write_csv(sample_info, file.path(result_dir, "GSE260657_sample_meta.csv"))

global_annotation <- tibble(
  cluster = as.character(0:10),
  cell_type_detailed = c(
    "ECM-rich / modulated SMC",
    "Inflammatory SPP1+ macrophage",
    "Contractile SMC",
    "C1QC/FOLR2+ macrophage",
    "PLVAP/ACKR1+ endothelial cell",
    "Pericyte",
    "VWF/GJA5+ endothelial cell",
    "T/NK cell",
    "Proliferating SPP1+ macrophage",
    "Plasma cell",
    "Mast cell"
  ),
  cell_type_broad = c(
    "Smooth muscle cell",
    "Macrophage",
    "Smooth muscle cell",
    "Macrophage",
    "Endothelial cell",
    "Pericyte",
    "Endothelial cell",
    "T/NK cell",
    "Macrophage",
    "Plasma cell",
    "Mast cell"
  ),
  representative_markers = c(
    "LUM, COL1A1, DCN, SFRP2, POSTN, ACTA2, TAGLN",
    "IL1B, CCL3, CXCL8, SPP1, PLIN2, TNF, CD68",
    "MYH11, CNN1, ACTA2, LMOD1, MYL9, TAGLN",
    "C1QA, C1QB, C1QC, FOLR2, MRC1, CD163, HLA-DRA",
    "PLVAP, ACKR1, PECAM1, VWF, CDH5, CCL14",
    "RGS5, NOTCH3, KCNJ8, ABCC9, PDGFRB, CD248",
    "VWF, GJA5, EDN1, PECAM1, PTPRB, SELP",
    "TRAC, CD3D, CD3E, IL7R, NKG7, GNLY, CCL5",
    "MKI67, TOP2A, CENPF, SPP1, MARCO, MMP9",
    "JCHAIN, MZB1, IGKC, XBP1, IGHG1",
    "TPSAB1, TPSB2, CPA3, KIT, HDC, MS4A2"
  )
)

myeloid_annotation <- tibble(
  cluster = as.character(0:5),
  myeloid_subtype = c(
    "C1QC/FOLR2+ macrophage",
    "Activated SPP1+ macrophage",
    "Lipid-associated macrophage",
    "FCN1/VCAN+ monocyte-like cell",
    "Proliferating SPP1+ macrophage",
    "CD1C+ dendritic-like cell"
  ),
  representative_markers = c(
    "C1QA, C1QB, C1QC, FOLR2, MRC1, SELENOP, SLC40A1",
    "NR4A1, CCL3, CCL4, CD83, SPP1, PLIN2",
    "SPP1, CD36, PLIN2, MMP9, MMP12, APOC1, TREM2",
    "FCN1, VCAN, IL1B, OLR1, S100A8, S100A9",
    "MKI67, TOP2A, CENPF, SPP1",
    "CD1C, FCER1A, CLEC10A, CLEC9A, XCR1"
  )
)

myeloid_s5_palette <- c(
  "C1QC/FOLR2+ macrophage" = "#4C78A8",
  "Activated SPP1+ macrophage" = "#E45756",
  "Lipid-associated macrophage" = "#54A24B",
  "FCN1/VCAN+ monocyte-like cell" = "#F58518",
  "Proliferating SPP1+ macrophage" = "#B279A2",
  "CD1C+ dendritic-like cell" = "#72B7B2"
)

figure_group_colors <- c(
  "Asymptomatic" = "#F8766D",
  "Symptomatic" = "#00BFC4"
)

strict_states <- c(
  "C1QC/FOLR2+ macrophage",
  "Activated SPP1+ macrophage",
  "Lipid-associated macrophage",
  "Proliferating SPP1+ macrophage"
)

write_csv(global_annotation, file.path(result_dir, "GSE260657_global_annotation_map.csv"))
write_csv(myeloid_annotation, file.path(result_dir, "GSE260657_myeloid_annotation_map.csv"))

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

run_full_marker_scan <- identical(tolower(Sys.getenv("RUN_FULL_MARKER_SCAN", "false")), "true")

get_counts <- function(object, assay = "RNA") {
  tryCatch(
    GetAssayData(object, assay = assay, layer = "counts"),
    error = function(e) GetAssayData(object, assay = assay, slot = "counts")
  )
}

format_p <- function(p) {
  if (length(p) == 0 || is.na(p)) {
    return("NA")
  }
  signif(p, 3)
}

safe_wilcox <- function(data, variable) {
  n_group <- table(data$group)
  if (length(n_group) == 2 && all(n_group >= 3)) {
    test <- wilcox.test(data[[variable]] ~ data$group, exact = FALSE)
    return(tibble(
      variable = variable,
      n_asymptomatic = unname(n_group["Asymptomatic"]),
      n_symptomatic = unname(n_group["Symptomatic"]),
      median_asymptomatic = median(data[[variable]][data$group == "Asymptomatic"], na.rm = TRUE),
      median_symptomatic = median(data[[variable]][data$group == "Symptomatic"], na.rm = TRUE),
      p_value = test$p.value
    ))
  }

  tibble(
    variable = variable,
    n_asymptomatic = ifelse("Asymptomatic" %in% names(n_group), unname(n_group["Asymptomatic"]), 0),
    n_symptomatic = ifelse("Symptomatic" %in% names(n_group), unname(n_group["Symptomatic"]), 0),
    median_asymptomatic = NA_real_,
    median_symptomatic = NA_real_,
    p_value = NA_real_
  )
}

find_tar_file <- function() {
  candidates <- c(
    file.path(raw_dir, "GSE260657_RAW.tar"),
    file.path("..", "single cell", "GSE260657", "GSE260657_RAW.tar")
  )
  hit <- candidates[file.exists(candidates)]
  if (length(hit) == 0) {
    stop("Missing GSE260657_RAW.tar. Place it under ", raw_dir, ".")
  }
  hit[1]
}

extract_raw_files <- function() {
  existing <- file.exists(file.path(raw_txt_dir, sample_info$file))
  if (all(existing)) {
    return(invisible(raw_txt_dir))
  }

  tar_file <- find_tar_file()
  tar_list <- utils::untar(tar_file, list = TRUE)
  if (!all(sample_info$file %in% tar_list)) {
    stop("Some expected sample files are not found in ", tar_file, ".")
  }
  utils::untar(tar_file, files = sample_info$file, exdir = raw_txt_dir)
  invisible(raw_txt_dir)
}

read_one_sample <- function(file_name, sample_name, group_name) {
  message("Reading ", sample_name, ": ", file_name)
  full_path <- file.path(raw_txt_dir, file_name)
  cell_names <- strsplit(readLines(gzfile(full_path), n = 1), "\t")[[1]]
  cell_names <- gsub('"', "", cell_names, fixed = TRUE)

  mat_df <- fread(
    full_path,
    skip = 1,
    header = FALSE,
    data.table = FALSE,
    check.names = FALSE
  )
  gene_names <- make.unique(as.character(mat_df[[1]]))
  mat_df[[1]] <- NULL

  count_mat <- as.matrix(mat_df)
  storage.mode(count_mat) <- "numeric"
  rownames(count_mat) <- gene_names
  colnames(count_mat) <- paste(sample_name, cell_names, sep = "_")
  count_mat <- Matrix(count_mat, sparse = TRUE)

  obj <- CreateSeuratObject(
    counts = count_mat,
    project = sample_name,
    min.cells = 3,
    min.features = 200
  )
  obj$sample <- sample_name
  obj$group <- as.character(group_name)
  obj$dataset <- "GSE260657"
  obj
}

logfc_column <- function(marker_table) {
  if ("avg_log2FC" %in% colnames(marker_table)) {
    return("avg_log2FC")
  }
  if ("avg_logFC" %in% colnames(marker_table)) {
    return("avg_logFC")
  }
  stop("Cannot find avg_log2FC or avg_logFC in marker table.")
}

extract_raw_files()

obj_list <- lapply(seq_len(nrow(sample_info)), function(i) {
  read_one_sample(
    file_name = sample_info$file[i],
    sample_name = sample_info$sample[i],
    group_name = sample_info$group[i]
  )
})
names(obj_list) <- sample_info$sample

gse <- merge(
  x = obj_list[[1]],
  y = obj_list[-1],
  add.cell.ids = sample_info$sample,
  project = "GSE260657"
)

if (exists("JoinLayers", mode = "function")) {
  gse <- JoinLayers(gse)
}

gse[["percent.mt"]] <- PercentageFeatureSet(gse, pattern = "^MT-")
safe_save_rds(gse, file.path(processed_dir, "GSE260657_after_merge.rds"))

qc_before <- gse@meta.data %>%
  rownames_to_column("cell") %>%
  group_by(sample, group) %>%
  summarise(
    n_cells_before = n(),
    median_nFeature_before = median(nFeature_RNA),
    median_nCount_before = median(nCount_RNA),
    median_percent_mt_before = median(percent.mt),
    .groups = "drop"
  )

save_qc_pdf(
  VlnPlot(gse, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
          group.by = "sample", ncol = 3, pt.size = 0),
  file.path(figure_dir, "01_QC_violin_before_filtering.pdf"),
  width = 12,
  height = 5
)

save_qc_pdf(
  FeatureScatter(gse, feature1 = "nCount_RNA", feature2 = "percent.mt", group.by = "group") +
    FeatureScatter(gse, feature1 = "nCount_RNA", feature2 = "nFeature_RNA", group.by = "group"),
  file.path(figure_dir, "02_QC_scatter_before_filtering.pdf"),
  width = 10,
  height = 5
)

qc_quantiles <- tibble(
  metric = c("nFeature_RNA", "nCount_RNA", "percent.mt")
) %>%
  bind_cols(as_tibble(t(sapply(c("nFeature_RNA", "nCount_RNA", "percent.mt"), function(x) {
    quantile(gse@meta.data[[x]], probs = c(0, 0.01, 0.05, 0.5, 0.95, 0.99, 1))
  }))))
colnames(qc_quantiles)[-1] <- c("min", "q01", "q05", "median", "q95", "q99", "max")
write_csv(qc_quantiles, file.path(result_dir, "GSE260657_QC_quantiles_before_filtering.csv"))

nFeature_min <- 500
nFeature_max <- 10000
nCount_max <- as.numeric(quantile(gse$nCount_RNA, probs = 0.99))
mt_threshold <- 25

gse <- subset(
  gse,
  subset =
    nFeature_RNA > nFeature_min &
      nFeature_RNA < nFeature_max &
      nCount_RNA < nCount_max &
      percent.mt < mt_threshold
)

qc_after <- gse@meta.data %>%
  rownames_to_column("cell") %>%
  group_by(sample, group) %>%
  summarise(
    n_cells_after = n(),
    median_nFeature_after = median(nFeature_RNA),
    median_nCount_after = median(nCount_RNA),
    median_percent_mt_after = median(percent.mt),
    .groups = "drop"
  )

qc_summary <- full_join(qc_before, qc_after, by = c("sample", "group")) %>%
  mutate(retained_fraction = n_cells_after / n_cells_before)
write_csv(qc_summary, file.path(result_dir, "GSE260657_QC_cell_counts.csv"))

safe_save_rds(gse, file.path(processed_dir, "GSE260657_after_filtering.rds"))

save_qc_pdf(
  VlnPlot(gse, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
          group.by = "sample", ncol = 3, pt.size = 0),
  file.path(figure_dir, "03_QC_violin_after_filtering.pdf"),
  width = 12,
  height = 5
)

gse <- NormalizeData(gse, normalization.method = "LogNormalize", scale.factor = 10000)
gse <- FindVariableFeatures(gse, selection.method = "vst", nfeatures = 2000)
gse <- ScaleData(gse)
gse <- RunPCA(gse, features = VariableFeatures(gse), npcs = 50)

safe_save_rds(gse, file.path(processed_dir, "GSE260657_before_clustering.rds"))

save_qc_pdf(
  DimPlot(gse, reduction = "pca", group.by = "group"),
  file.path(figure_dir, "04_PCA_by_group.pdf"),
  width = 7,
  height = 5
)
save_qc_pdf(
  DimPlot(gse, reduction = "pca", group.by = "sample"),
  file.path(figure_dir, "05_PCA_by_sample.pdf"),
  width = 8,
  height = 5
)
save_qc_pdf(
  ElbowPlot(gse, ndims = 50),
  file.path(figure_dir, "06_ElbowPlot_50PCs.pdf"),
  width = 7,
  height = 5
)

gse <- FindNeighbors(gse, dims = 1:14)
gse <- FindClusters(gse, resolution = 0.3)
gse <- RunUMAP(gse, dims = 1:14)
safe_save_rds(gse, file.path(processed_dir, "GSE260657_clustered_dims14_res0.3.rds"))

save_qc_pdf(
  DimPlot(gse, reduction = "umap", label = TRUE, label.size = 5) + NoLegend(),
  file.path(figure_dir, "07_UMAP_clusters_dims14_res0.3.pdf"),
  width = 7,
  height = 6
)
save_qc_pdf(
  DimPlot(gse, reduction = "umap", split.by = "group", label = TRUE, label.size = 3),
  file.path(figure_dir, "08_UMAP_clusters_split_by_group.pdf"),
  width = 12,
  height = 6
)

if (run_full_marker_scan) {
  global_markers <- FindAllMarkers(gse, only.pos = TRUE, min.pct = 0.2, logfc.threshold = 0.25)
  global_logfc_col <- logfc_column(global_markers)
  global_top20 <- global_markers %>%
    group_by(cluster) %>%
    slice_max(order_by = .data[[global_logfc_col]], n = 20, with_ties = FALSE) %>%
    ungroup()
} else {
  global_markers <- tibble()
  global_top20 <- tibble()
  message("Skipping global FindAllMarkers scan. Set RUN_FULL_MARKER_SCAN=true to regenerate marker tables.")
}

if (run_full_marker_scan) {
  write_csv(global_markers, file.path(result_dir, "GSE260657_global_cluster_markers_all.csv"))
  write_csv(global_top20, file.path(result_dir, "GSE260657_global_cluster_markers_top20.csv"))
}

if (length(levels(gse)) != nrow(global_annotation)) {
  stop("Global annotation expects ", nrow(global_annotation), " clusters, but found ", length(levels(gse)), ".")
}

cluster_ids <- as.character(gse$seurat_clusters)
gse$cell_type_detailed <- global_annotation$cell_type_detailed[
  match(cluster_ids, global_annotation$cluster)
]
gse$cell_type_broad <- global_annotation$cell_type_broad[
  match(cluster_ids, global_annotation$cluster)
]
gse$cell_type_detailed <- factor(gse$cell_type_detailed, levels = global_annotation$cell_type_detailed)
gse$cell_type_broad <- factor(gse$cell_type_broad, levels = unique(global_annotation$cell_type_broad))

Idents(gse) <- "cell_type_detailed"
safe_save_rds(gse, file.path(processed_dir, "GSE260657_global_annotated_dims14_res0.3.rds"))

save_qc_pdf(
  DimPlot(gse, reduction = "umap", label = TRUE, repel = TRUE, label.size = 3) +
    NoLegend(),
  file.path(figure_dir, "09_UMAP_detailed_annotation.pdf"),
  width = 10,
  height = 7
)

Idents(gse) <- "cell_type_broad"
save_qc_pdf(
  DimPlot(gse, reduction = "umap", label = TRUE, repel = TRUE, label.size = 4) +
    NoLegend(),
  file.path(figure_dir, "10_UMAP_broad_annotation.pdf"),
  width = 8,
  height = 6
)
save_qc_pdf(
  DimPlot(gse, reduction = "umap", group.by = "cell_type_broad",
          split.by = "group", label = TRUE, repel = TRUE, label.size = 3),
  file.path(figure_dir, "11_UMAP_broad_annotation_split_by_group.pdf"),
  width = 13,
  height = 6
)

annotation_markers <- intersect(
  c(
    "LUM", "COL1A1", "ACTA2", "TAGLN", "MYH11",
    "IL1B", "SPP1", "PLIN2", "CD68", "C1QA", "C1QC", "FOLR2",
    "PLVAP", "ACKR1", "PECAM1", "VWF", "GJA5",
    "RGS5", "PDGFRB", "TRAC", "CD3D", "NKG7",
    "MKI67", "JCHAIN", "MZB1", "TPSAB1", "KIT"
  ),
  rownames(gse)
)
Idents(gse) <- "cell_type_detailed"
save_qc_pdf(
  DotPlot(gse, features = annotation_markers) +
    RotatedAxis() +
    theme(axis.text.x = element_text(size = 9)),
  file.path(figure_dir, "12_DotPlot_global_annotation_markers.pdf"),
  width = 15,
  height = 8
)

cell_counts <- gse@meta.data %>%
  rownames_to_column("cell") %>%
  count(sample, group, cell_type_broad, name = "n_cells") %>%
  group_by(sample) %>%
  mutate(proportion = n_cells / sum(n_cells)) %>%
  ungroup()
write_csv(cell_counts, file.path(result_dir, "GSE260657_cell_type_broad_counts_by_sample.csv"))

save_qc_pdf(
  ggplot(cell_counts, aes(x = sample, y = proportion, fill = cell_type_broad)) +
    geom_col(width = 0.85) +
    scale_y_continuous(labels = percent_format()) +
    labs(x = "Sample", y = "Cell proportion", fill = "Cell type") +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)),
  file.path(figure_dir, "13_Cell_type_proportion_by_sample.pdf"),
  width = 12,
  height = 6
)

myeloid <- subset(gse, subset = cell_type_broad == "Macrophage")
DefaultAssay(myeloid) <- "RNA"
myeloid <- NormalizeData(myeloid, normalization.method = "LogNormalize", scale.factor = 10000)
myeloid <- FindVariableFeatures(myeloid, selection.method = "vst", nfeatures = 2000)
myeloid <- ScaleData(myeloid)
myeloid <- RunPCA(myeloid, features = VariableFeatures(myeloid), npcs = 30)

save_qc_pdf(
  ElbowPlot(myeloid, ndims = 30),
  file.path(figure_dir, "14_Myeloid_ElbowPlot_30PCs.pdf"),
  width = 7,
  height = 5
)
save_qc_pdf(
  DimPlot(myeloid, reduction = "pca", group.by = "group"),
  file.path(figure_dir, "15_Myeloid_PCA_by_group.pdf"),
  width = 7,
  height = 5
)

pca_sd <- Stdev(myeloid, reduction = "pca")
pca_variance <- tibble(
  PC = seq_along(pca_sd),
  stdev = pca_sd,
  percent_variance = pca_sd^2 / sum(pca_sd^2) * 100,
  cumulative_variance = cumsum(pca_sd^2 / sum(pca_sd^2) * 100)
)
write_csv(pca_variance, file.path(result_dir, "GSE260657_myeloid_PCA_variance.csv"))

myeloid <- FindNeighbors(myeloid, dims = 1:12)
myeloid <- FindClusters(myeloid, resolution = 0.3)
myeloid <- RunUMAP(myeloid, dims = 1:12)
safe_save_rds(myeloid, file.path(processed_dir, "GSE260657_myeloid_clustered_dims12_res0.3.rds"))

save_qc_pdf(
  DimPlot(myeloid, reduction = "umap", label = TRUE, label.size = 5) + NoLegend(),
  file.path(figure_dir, "16_Myeloid_UMAP_clusters_dims12_res0.3.pdf"),
  width = 7,
  height = 6
)
save_qc_pdf(
  DimPlot(myeloid, reduction = "umap", split.by = "group", label = TRUE, label.size = 3),
  file.path(figure_dir, "17_Myeloid_UMAP_clusters_split_by_group.pdf"),
  width = 12,
  height = 6
)

if (run_full_marker_scan) {
  myeloid_markers <- FindAllMarkers(myeloid, only.pos = TRUE, min.pct = 0.2, logfc.threshold = 0.25)
  myeloid_logfc_col <- logfc_column(myeloid_markers)
  myeloid_top20 <- myeloid_markers %>%
    group_by(cluster) %>%
    slice_max(order_by = .data[[myeloid_logfc_col]], n = 20, with_ties = FALSE) %>%
    ungroup()
} else {
  myeloid_markers <- tibble()
  myeloid_top20 <- tibble()
  message("Skipping myeloid FindAllMarkers scan. Set RUN_FULL_MARKER_SCAN=true to regenerate marker tables.")
}
if (run_full_marker_scan) {
  write_csv(myeloid_markers, file.path(result_dir, "GSE260657_myeloid_cluster_markers_all.csv"))
  write_csv(myeloid_top20, file.path(result_dir, "GSE260657_myeloid_cluster_markers_top20.csv"))
}

if (length(levels(myeloid)) != nrow(myeloid_annotation)) {
  stop("Myeloid annotation expects ", nrow(myeloid_annotation), " clusters, but found ", length(levels(myeloid)), ".")
}

myeloid_cluster_ids <- as.character(myeloid$seurat_clusters)
myeloid$myeloid_subtype <- myeloid_annotation$myeloid_subtype[
  match(myeloid_cluster_ids, myeloid_annotation$cluster)
]
myeloid$myeloid_subtype <- factor(myeloid$myeloid_subtype, levels = myeloid_annotation$myeloid_subtype)
Idents(myeloid) <- "myeloid_subtype"

safe_save_rds(myeloid, file.path(processed_dir, "GSE260657_myeloid_annotated_dims12_res0.3.rds"))

save_qc_pdf(
  DimPlot(myeloid, reduction = "umap", label = TRUE, repel = TRUE, label.size = 3) +
    NoLegend(),
  file.path(figure_dir, "18_Myeloid_UMAP_annotated.pdf"),
  width = 10,
  height = 7
)
save_pdf(
  DimPlot(myeloid, reduction = "umap", group.by = "myeloid_subtype",
          label = FALSE, pt.size = 0.28) +
    labs(color = "Myeloid subtype") +
    xlab("UMAP_1") +
    ylab("UMAP_2") +
    ggtitle(NULL) +
    scale_color_manual(values = myeloid_s5_palette, drop = FALSE) +
    theme_bw(base_size = 8) +
    theme(
      legend.position = "right",
      legend.title = element_text(size = 6.5),
      legend.text = element_text(size = 5.8),
      legend.key.size = grid::unit(0.22, "cm"),
      axis.title = element_text(size = 9),
      axis.text = element_text(size = 6),
      panel.grid = element_line(linewidth = 0.2, color = "grey90"),
      plot.margin = margin(4, 4, 4, 4)
    ),
  file.path(figure_dir, "FigureS5B_GSE260657_myeloid_UMAP.pdf"),
  width = 5.2,
  height = 3.8
)
save_qc_pdf(
  DimPlot(myeloid, reduction = "umap", group.by = "myeloid_subtype",
          split.by = "group", label = TRUE, repel = TRUE, label.size = 3),
  file.path(figure_dir, "19_Myeloid_UMAP_annotated_split_by_group.pdf"),
  width = 14,
  height = 6
)

myeloid_marker_panel <- intersect(
  c(
    "C1QA", "C1QC", "FOLR2", "SELENOP", "SPP1", "PLIN2", "CD36",
    "MMP9", "APOC1", "TREM2", "FCN1", "VCAN", "IL1B", "OLR1",
    "MKI67", "TOP2A", "CD1C", "FCER1A", "CLEC10A", "XCR1", "BAG2"
  ),
  rownames(myeloid)
)
save_qc_pdf(
  DotPlot(myeloid, features = myeloid_marker_panel) +
    RotatedAxis() +
    theme(axis.text.x = element_text(size = 9)),
  file.path(figure_dir, "20_DotPlot_myeloid_annotation_with_BAG2.pdf"),
  width = 14,
  height = 6
)

myeloid_counts <- myeloid@meta.data %>%
  rownames_to_column("cell") %>%
  count(sample, group, myeloid_subtype, name = "n_cells") %>%
  group_by(sample) %>%
  mutate(proportion = n_cells / sum(n_cells)) %>%
  ungroup()
write_csv(myeloid_counts, file.path(result_dir, "GSE260657_myeloid_subtype_counts_by_sample.csv"))

save_qc_pdf(
  ggplot(myeloid_counts, aes(x = sample, y = proportion, fill = myeloid_subtype)) +
    geom_col(width = 0.85) +
    scale_y_continuous(labels = percent_format()) +
    labs(x = "Patient", y = "Myeloid subtype proportion", fill = "Subtype") +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)),
  file.path(figure_dir, "21_Myeloid_subtype_proportion_by_sample.pdf"),
  width = 12,
  height = 6
)

if (!"BAG2" %in% rownames(myeloid)) {
  stop("BAG2 was not found in the GSE260657 myeloid object.")
}

save_qc_pdf(
  FeaturePlot(myeloid, features = "BAG2", order = TRUE,
              min.cutoff = "q05", max.cutoff = "q95") +
    ggtitle("BAG2 expression in GSE260657 myeloid cells"),
  file.path(figure_dir, "22_BAG2_FeaturePlot_myeloid.pdf"),
  width = 7,
  height = 6
)

save_qc_pdf(
  DotPlot(myeloid, features = "BAG2", group.by = "myeloid_subtype") +
    RotatedAxis(),
  file.path(figure_dir, "23_BAG2_DotPlot_myeloid_subtypes.pdf"),
  width = 9,
  height = 4.5
)
save_pdf(
  DotPlot(myeloid, features = "BAG2", group.by = "myeloid_subtype",
          cols = c("grey90", "#2C7FB8")) +
    RotatedAxis() +
    coord_flip() +
    scale_y_discrete(expand = expansion(add = 0.9)) +
    labs(x = NULL, y = NULL) +
    theme_bw(base_size = 8) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
      axis.text.y = element_text(size = 8),
      axis.title = element_text(size = 9),
      legend.title = element_text(size = 8),
      legend.text = element_text(size = 7),
      legend.key.size = grid::unit(0.28, "cm"),
      panel.grid = element_line(linewidth = 0.2, color = "grey90"),
      plot.margin = margin(4, 4, 60, 60)
    ),
  file.path(figure_dir, "FigureS5C_GSE260657_BAG2_dotplot_myeloid_subtypes.pdf"),
  width = 7,
  height = 3.8
)

save_qc_pdf(
  VlnPlot(myeloid, features = "BAG2", group.by = "myeloid_subtype", pt.size = 0) +
    theme(axis.text.x = element_text(angle = 35, hjust = 1)),
  file.path(figure_dir, "24_BAG2_VlnPlot_myeloid_subtypes_cell_level.pdf"),
  width = 12,
  height = 5
)

save_qc_pdf(
  DotPlot(myeloid, features = "BAG2", group.by = "myeloid_subtype",
          split.by = "group", cols = c("grey90", "#2C7FB8", "#D95F0E")) +
    RotatedAxis(),
  file.path(figure_dir, "25_BAG2_DotPlot_myeloid_subtypes_by_group.pdf"),
  width = 12,
  height = 5
)

bag2_data <- FetchData(
  myeloid,
  vars = c("BAG2", "sample", "group", "myeloid_subtype")
) %>%
  rename(BAG2_log_normalized = BAG2)

strict_cell_bag2 <- bag2_data %>%
  filter(myeloid_subtype %in% strict_states) %>%
  mutate(group = factor(group, levels = c("Asymptomatic", "Symptomatic")))

strict_cell_summary <- strict_cell_bag2 %>%
  group_by(group) %>%
  summarise(
    n_cells = n(),
    BAG2_positive_fraction = mean(BAG2_log_normalized > 0),
    mean_all_cells = mean(BAG2_log_normalized),
    median_all_cells = median(BAG2_log_normalized),
    mean_positive_cells = mean(BAG2_log_normalized[BAG2_log_normalized > 0]),
    median_positive_cells = median(BAG2_log_normalized[BAG2_log_normalized > 0]),
    sd_all_cells = sd(BAG2_log_normalized),
    .groups = "drop"
  )
write_csv(strict_cell_bag2, file.path(result_dir, "GSE260657_BAG2_strict_macrophage_cell_level_values.csv"))
write_csv(strict_cell_summary, file.path(result_dir, "GSE260657_BAG2_strict_macrophage_cell_level_summary.csv"))

strict_cell_p <- wilcox.test(
  BAG2_log_normalized ~ group,
  data = strict_cell_bag2,
  exact = FALSE
)$p.value

save_pdf(
  ggplot(strict_cell_bag2, aes(x = group, y = BAG2_log_normalized, color = group)) +
    geom_jitter(width = 0.18, alpha = 0.55, size = 1.2) +
    geom_text(
      data = strict_cell_summary,
      aes(
        x = group,
        y = 0.48,
        label = paste0("Mean: ", sprintf("%.4f", mean_all_cells), "\nSD: ", sprintf("%.4f", sd_all_cells))
      ),
      inherit.aes = FALSE,
      size = 3.2
    ) +
    annotate("text", x = 1.5, y = 3.65, label = paste0("p = ", sprintf("%.3f", strict_cell_p)), size = 4.2) +
    scale_color_manual(values = figure_group_colors, drop = FALSE) +
    labs(x = "Group", y = "Expression Level") +
    coord_cartesian(ylim = c(-0.15, 3.9)) +
    theme_bw(base_size = 12) +
    theme(
      legend.position = "none",
      panel.grid.minor = element_blank(),
      axis.text.x = element_text(size = 11),
      axis.title = element_text(size = 12)
    ),
  file.path(figure_dir, "Figure2E_GSE260657_BAG2_myeloid_subtypes_cell_level.pdf"),
  width = 5.6,
  height = 4.2
)

state_summary <- bag2_data %>%
  group_by(myeloid_subtype) %>%
  summarise(
    n_cells = n(),
    mean_BAG2 = mean(BAG2_log_normalized),
    median_BAG2 = median(BAG2_log_normalized),
    BAG2_positive_fraction = mean(BAG2_log_normalized > 0),
    .groups = "drop"
  )
write_csv(state_summary, file.path(result_dir, "GSE260657_BAG2_myeloid_state_summary.csv"))

patient_subtype <- bag2_data %>%
  group_by(sample, group, myeloid_subtype) %>%
  summarise(
    n_cells = n(),
    mean_BAG2 = mean(BAG2_log_normalized),
    median_BAG2 = median(BAG2_log_normalized),
    BAG2_positive_fraction = mean(BAG2_log_normalized > 0),
    .groups = "drop"
  )

patient_all <- bag2_data %>%
  group_by(sample, group) %>%
  summarise(
    n_cells = n(),
    mean_BAG2 = mean(BAG2_log_normalized),
    median_BAG2 = median(BAG2_log_normalized),
    BAG2_positive_fraction = mean(BAG2_log_normalized > 0),
    .groups = "drop"
  )

count_mat <- get_counts(myeloid, assay = "RNA")
bag2_counts <- as.numeric(count_mat["BAG2", ])
total_counts <- Matrix::colSums(count_mat)
count_data <- myeloid[[]] %>%
  transmute(
    sample = sample,
    group = group,
    BAG2_count = bag2_counts,
    total_count = total_counts
  ) %>%
  group_by(sample, group) %>%
  summarise(
    BAG2_count = sum(BAG2_count),
    total_count = sum(total_count),
    BAG2_CPM = BAG2_count / total_count * 1e6,
    .groups = "drop"
  )

patient_all <- left_join(patient_all, count_data, by = c("sample", "group"))

write_csv(patient_subtype, file.path(result_dir, "GSE260657_BAG2_patient_level_by_myeloid_subtype.csv"))
write_csv(patient_all, file.path(result_dir, "GSE260657_BAG2_patient_level_all_myeloid.csv"))

patient_all_primary <- patient_all %>%
  filter(n_cells >= 20)

overall_tests <- bind_rows(
  safe_wilcox(patient_all_primary, "mean_BAG2"),
  safe_wilcox(patient_all_primary, "BAG2_positive_fraction"),
  safe_wilcox(patient_all_primary, "BAG2_CPM")
) %>%
  mutate(comparison = "All annotated myeloid cells; patients with >=20 cells") %>%
  select(comparison, everything())

subtype_tests <- bind_rows(lapply(levels(myeloid$myeloid_subtype), function(subtype) {
  dat <- patient_subtype %>%
    filter(myeloid_subtype == subtype, n_cells >= 10)
  bind_rows(
    safe_wilcox(dat, "mean_BAG2"),
    safe_wilcox(dat, "BAG2_positive_fraction")
  ) %>%
    mutate(comparison = subtype) %>%
    select(comparison, everything())
}))

patient_tests <- bind_rows(overall_tests, subtype_tests)
write_csv(patient_tests, file.path(result_dir, "GSE260657_BAG2_patient_level_wilcox_tests.csv"))

p_mean <- ggplot(patient_all_primary, aes(x = group, y = mean_BAG2, color = group)) +
  geom_boxplot(outlier.shape = NA, width = 0.55) +
  geom_jitter(width = 0.12, size = 2.5) +
  labs(
    x = NULL,
    y = "Mean normalized BAG2 per patient",
    title = paste0(
      "Patient-level mean BAG2; Wilcoxon p = ",
      format_p(overall_tests$p_value[overall_tests$variable == "mean_BAG2"])
    )
  ) +
  theme_bw() +
  theme(legend.position = "none", plot.title = element_text(hjust = 0.5))

p_fraction <- ggplot(patient_all_primary, aes(x = group, y = BAG2_positive_fraction, color = group)) +
  geom_boxplot(outlier.shape = NA, width = 0.55) +
  geom_jitter(width = 0.12, size = 2.5) +
  scale_y_continuous(labels = percent_format()) +
  labs(
    x = NULL,
    y = "BAG2-positive myeloid cells",
    title = paste0(
      "Patient-level BAG2-positive fraction; Wilcoxon p = ",
      format_p(overall_tests$p_value[overall_tests$variable == "BAG2_positive_fraction"])
    )
  ) +
  theme_bw() +
  theme(legend.position = "none", plot.title = element_text(hjust = 0.5))

p_cpm <- ggplot(patient_all_primary, aes(x = group, y = BAG2_CPM, color = group)) +
  geom_boxplot(outlier.shape = NA, width = 0.55) +
  geom_jitter(width = 0.12, size = 2.5) +
  labs(
    x = NULL,
    y = "Pseudobulk BAG2 CPM",
    title = paste0(
      "Patient-level pseudobulk BAG2 CPM; Wilcoxon p = ",
      format_p(overall_tests$p_value[overall_tests$variable == "BAG2_CPM"])
    )
  ) +
  theme_bw() +
  theme(legend.position = "none", plot.title = element_text(hjust = 0.5))

save_qc_pdf(
  p_mean + p_fraction + p_cpm,
  file.path(figure_dir, "26_BAG2_patient_level_all_myeloid.pdf"),
  width = 15,
  height = 5
)

p_subtype <- ggplot(
  patient_subtype %>% filter(n_cells >= 10),
  aes(x = group, y = mean_BAG2, color = group)
) +
  geom_boxplot(outlier.shape = NA, width = 0.55) +
  geom_jitter(width = 0.12, size = 1.8) +
  facet_wrap(~ myeloid_subtype, scales = "free_y", ncol = 3) +
  labs(x = NULL, y = "Mean normalized BAG2 per patient") +
  theme_bw() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 30, hjust = 1),
    strip.text = element_text(size = 9)
  )
save_qc_pdf(
  p_subtype,
  file.path(figure_dir, "27_BAG2_patient_level_by_myeloid_subtype.pdf"),
  width = 13,
  height = 8
)

patient_state <- patient_subtype %>%
  filter(n_cells >= 10)

paired_state_test <- function(pair, variable) {
  wide <- patient_state %>%
    filter(myeloid_subtype %in% pair) %>%
    select(sample, myeloid_subtype, all_of(variable)) %>%
    pivot_wider(names_from = myeloid_subtype, values_from = all_of(variable)) %>%
    filter(if_all(all_of(pair), ~ !is.na(.x)))

  if (nrow(wide) >= 3) {
    test <- wilcox.test(wide[[pair[1]]], wide[[pair[2]]], paired = TRUE, exact = FALSE)
    return(tibble(
      state_1 = pair[1],
      state_2 = pair[2],
      variable = variable,
      n_paired_patients = nrow(wide),
      median_state_1 = median(wide[[pair[1]]]),
      median_state_2 = median(wide[[pair[2]]]),
      p_value = test$p.value
    ))
  }

  tibble(
    state_1 = pair[1],
    state_2 = pair[2],
    variable = variable,
    n_paired_patients = nrow(wide),
    median_state_1 = NA_real_,
    median_state_2 = NA_real_,
    p_value = NA_real_
  )
}

focus_states <- c(
  "FCN1/VCAN+ monocyte-like cell",
  "C1QC/FOLR2+ macrophage",
  "Lipid-associated macrophage",
  "Activated SPP1+ macrophage"
)
focus_states <- intersect(focus_states, levels(myeloid$myeloid_subtype))
focus_pairs <- combn(focus_states, 2, simplify = FALSE)

state_tests <- bind_rows(lapply(focus_pairs, function(pair) {
  bind_rows(
    paired_state_test(pair, "mean_BAG2"),
    paired_state_test(pair, "BAG2_positive_fraction")
  )
}))
write_csv(state_tests, file.path(result_dir, "GSE260657_BAG2_focused_myeloid_state_paired_tests.csv"))

focus_data <- patient_state %>%
  filter(myeloid_subtype %in% focus_states)
focus_data$myeloid_subtype <- factor(focus_data$myeloid_subtype, levels = focus_states)

save_qc_pdf(
  ggplot(focus_data, aes(x = myeloid_subtype, y = mean_BAG2,
                         group = sample, color = group)) +
    geom_line(alpha = 0.45) +
    geom_point(size = 2.2) +
    geom_boxplot(aes(group = myeloid_subtype), color = "black",
                 outlier.shape = NA, width = 0.45, alpha = 0) +
    labs(x = NULL, y = "Mean normalized BAG2 per patient", color = "Clinical group") +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 25, hjust = 1)),
  file.path(figure_dir, "28_BAG2_patient_level_across_focused_myeloid_states.pdf"),
  width = 10,
  height = 6
)

all_patient_counts <- myeloid[[]] %>%
  count(sample, group, name = "all_myeloid_cells")

composition <- myeloid[[]] %>%
  count(sample, group, myeloid_subtype, name = "n_cells") %>%
  left_join(all_patient_counts, by = c("sample", "group")) %>%
  mutate(proportion = n_cells / all_myeloid_cells)

composition_tests <- bind_rows(lapply(levels(myeloid$myeloid_subtype), function(subtype) {
  dat <- composition %>% filter(myeloid_subtype == subtype)
  n_group <- table(dat$group)
  if (length(n_group) == 2 && all(n_group >= 3)) {
    test <- wilcox.test(proportion ~ group, data = dat, exact = FALSE)
    return(tibble(
      myeloid_subtype = subtype,
      n_asymptomatic = unname(n_group["Asymptomatic"]),
      n_symptomatic = unname(n_group["Symptomatic"]),
      median_proportion_asymptomatic = median(dat$proportion[dat$group == "Asymptomatic"]),
      median_proportion_symptomatic = median(dat$proportion[dat$group == "Symptomatic"]),
      p_value = test$p.value
    ))
  }
  tibble(
    myeloid_subtype = subtype,
    n_asymptomatic = ifelse("Asymptomatic" %in% names(n_group), unname(n_group["Asymptomatic"]), 0),
    n_symptomatic = ifelse("Symptomatic" %in% names(n_group), unname(n_group["Symptomatic"]), 0),
    median_proportion_asymptomatic = NA_real_,
    median_proportion_symptomatic = NA_real_,
    p_value = NA_real_
  )
}))
write_csv(composition, file.path(result_dir, "GSE260657_myeloid_subtype_proportion_by_patient.csv"))
write_csv(composition_tests, file.path(result_dir, "GSE260657_myeloid_subtype_composition_wilcox_tests.csv"))

run_bag2_pseudobulk <- function(object, min_cells = 20, population_label) {
  counts <- get_counts(object, assay = "RNA")
  meta <- object[[]]
  sample_factor <- factor(meta$sample)
  aggregation_matrix <- sparse.model.matrix(~ 0 + sample_factor)
  colnames(aggregation_matrix) <- levels(sample_factor)
  pseudobulk_counts <- counts %*% aggregation_matrix

  patient_meta <- meta %>%
    count(sample, group, name = "n_cells") %>%
    filter(n_cells >= min_cells) %>%
    arrange(match(sample, colnames(pseudobulk_counts)))
  pseudobulk_counts <- pseudobulk_counts[, patient_meta$sample, drop = FALSE]

  patient_meta$group <- factor(patient_meta$group, levels = c("Asymptomatic", "Symptomatic"))
  design <- model.matrix(~ group, data = patient_meta)
  rownames(design) <- patient_meta$sample

  y <- DGEList(counts = pseudobulk_counts, samples = patient_meta, group = patient_meta$group)
  keep <- filterByExpr(y, design = design)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y)
  y <- estimateDisp(y, design)
  fit <- glmQLFit(y, design, robust = TRUE)
  qlf <- glmQLFTest(fit, coef = "groupSymptomatic")
  results <- topTags(qlf, n = Inf, sort.by = "PValue")$table

  if (!"BAG2" %in% rownames(results)) {
    stop("BAG2 was filtered out of the pseudobulk edgeR analysis for ", population_label, ".")
  }

  bag2 <- results["BAG2", , drop = FALSE]
  bag2_summary <- tibble(
    population = population_label,
    min_cells = min_cells,
    n_asymptomatic = sum(patient_meta$group == "Asymptomatic"),
    n_symptomatic = sum(patient_meta$group == "Symptomatic"),
    BAG2_logFC = bag2$logFC,
    BAG2_logCPM = bag2$logCPM,
    BAG2_PValue = bag2$PValue
  )

  log_cpm <- cpm(y, log = TRUE, prior.count = 2)
  plot_data <- tibble(
    sample = colnames(log_cpm),
    BAG2_logCPM = as.numeric(log_cpm["BAG2", ])
  ) %>%
    left_join(patient_meta, by = "sample") %>%
    mutate(population = population_label)

  list(summary = bag2_summary, plot_data = plot_data)
}

strict_myeloid <- subset(myeloid, subset = myeloid_subtype %in% strict_states)

pseudobulk_all <- run_bag2_pseudobulk(myeloid, min_cells = 20, population_label = "All annotated myeloid cells")
pseudobulk_strict <- run_bag2_pseudobulk(strict_myeloid, min_cells = 20, population_label = "Strict macrophage states")

pseudobulk_summary <- bind_rows(pseudobulk_all$summary, pseudobulk_strict$summary)
pseudobulk_plot_data <- bind_rows(pseudobulk_all$plot_data, pseudobulk_strict$plot_data)

write_csv(pseudobulk_summary, file.path(result_dir, "GSE260657_BAG2_pseudobulk_edgeR_summary.csv"))
write_csv(pseudobulk_plot_data, file.path(result_dir, "GSE260657_BAG2_pseudobulk_logCPM_by_patient.csv"))

save_pdf(
  ggplot(pseudobulk_strict$plot_data, aes(x = group, y = BAG2_logCPM, color = group)) +
    geom_boxplot(outlier.shape = NA, width = 0.55) +
    geom_jitter(width = 0.12, size = 2.8) +
    annotate(
      "text",
      x = 1.5,
      y = max(pseudobulk_strict$plot_data$BAG2_logCPM, na.rm = TRUE) + 0.22,
      label = paste0("P = ", sprintf("%.4f", pseudobulk_strict$summary$BAG2_PValue)),
      size = 4.2
    ) +
    scale_color_manual(values = figure_group_colors, drop = FALSE) +
    labs(x = NULL, y = "BAG2 logCPM") +
    theme_bw(base_size = 12) +
    theme(
      legend.position = "none",
      panel.grid.minor = element_blank(),
      axis.text.x = element_text(size = 11),
      axis.title = element_text(size = 12)
    ),
  file.path(figure_dir, "Figure2F_GSE260657_BAG2_pseudobulk_edgeR_logCPM.pdf"),
  width = 4.2,
  height = 4.2
)

message("GSE260657 myeloid annotation and BAG2 validation workflow complete.")
message("Filtered cells: ", ncol(gse))
message("Annotated myeloid cells: ", ncol(myeloid))
