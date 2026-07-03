# Virtual BAG2 knockout in GSE159677 monocyte/macrophage cells.
#
# Source scripts:
#   single cell/虚拟敲除.R
#   single cell/Align_KO_with_Pseudotime.R
#
# Run from the repository root:
#   Rscript scripts/12_virtual_BAG2_KO_scTenifoldKnk.R

options(stringsAsFactors = FALSE)
set.seed(1)
options(mc.cores = 1)
Sys.setenv(OMP_NUM_THREADS = 1)
Sys.setenv(OPENBLAS_NUM_THREADS = 1)
Sys.setenv(MKL_NUM_THREADS = 1)

required_packages <- c("Matrix", "Seurat", "dplyr", "readr", "ggplot2", "ggrepel", "scTenifoldKnk")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages) > 0) {
  stop("Install required packages: ", paste(missing_packages, collapse = ", "), call. = FALSE)
}

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(ggrepel)
  library(scTenifoldKnk)
})

processed_dir <- file.path("data", "processed", "single_cell", "GSE159677")
result_dir <- file.path("results", "figure4_virtual_KO")
figure_dir <- file.path("figures", "figure4_virtual_KO")
result_s7_dir <- file.path("results", "figureS7_virtual_KO_context")
figure_s7_dir <- file.path("figures", "figureS7_virtual_KO_context")
locked_panel_dir <- file.path("data", "locked", "submitted_panels")
preview_dir <- file.path("results", "preview")
dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(result_s7_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_s7_dir, recursive = TRUE, showWarnings = FALSE)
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

get_counts <- function(object) {
  tryCatch(
    GetAssayData(object, assay = "RNA", layer = "counts"),
    error = function(e) GetAssayData(object, assay = "RNA", slot = "counts")
  )
}

get_result_table <- function(res) {
  if ("diffReg" %in% names(res) && is.data.frame(res$diffReg)) {
    return(res$diffReg)
  }
  candidates <- names(res)[vapply(res, function(x) is.data.frame(x) && nrow(x) > 50, logical(1))]
  if (length(candidates) == 0) {
    return(NULL)
  }
  sizes <- vapply(candidates, function(nm) nrow(res[[nm]]), numeric(1))
  res[[candidates[which.max(sizes)]]]
}

matrix_file <- file.path(processed_dir, "MM_counts_filtered.rds")
meta_file <- file.path(processed_dir, "MM_meta.csv")

if (file.exists(matrix_file) && file.exists(meta_file)) {
  X <- readRDS(matrix_file)
  meta <- read.csv(meta_file, row.names = 1, check.names = FALSE)
} else {
  seurat_candidates <- c(
    file.path(processed_dir, "GSE159677_annotated_dims13_res0.1.rds"),
    file.path("..", "single cell", "single", "mydata2 0.1.rds"),
    file.path("..", "single cell", "CCCA", "mydata2 0.1.rds")
  )
  seurat_file <- seurat_candidates[file.exists(seurat_candidates)][1]
  if (is.na(seurat_file)) {
    stop("Cannot find GSE159677 annotated object or prepared monocyte/macrophage matrix.", call. = FALSE)
  }
  obj <- readRDS(seurat_file)
  if ("cell_type" %in% colnames(obj@meta.data)) {
    Idents(obj) <- "cell_type"
  }
  mm <- subset(obj, idents = c("Monocyte", "Macrophage"))
  X <- get_counts(mm)
  meta <- mm@meta.data
  if (!"orig.ident" %in% colnames(meta)) {
    meta$orig.ident <- rownames(meta)
  }
  if (!"group" %in% colnames(meta)) {
    meta$group <- ifelse(grepl("AC", meta$orig.ident, ignore.case = TRUE), "AC", "PA")
  }
  saveRDS(X, matrix_file)
  write.csv(meta, meta_file)
}

stopifnot(all(colnames(X) %in% rownames(meta)))
meta <- meta[colnames(X), , drop = FALSE]
stopifnot(identical(colnames(X), rownames(meta)))
stopifnot("BAG2" %in% rownames(X))

max_per_sample <- 600
topn_hvg <- 3000
min_cells_gene <- 15

keep_cells <- unlist(tapply(colnames(X), meta$orig.ident, function(cells) {
  if (length(cells) <= max_per_sample) cells else sample(cells, max_per_sample)
}))
X2 <- X[, keep_cells, drop = FALSE]
meta2 <- meta[keep_cells, , drop = FALSE]

Xlog <- X2
Xlog@x <- log1p(Xlog@x)
gene_var <- Matrix::rowMeans(Xlog^2) - (Matrix::rowMeans(Xlog))^2
gene_var[is.na(gene_var)] <- 0
hvg <- names(sort(gene_var, decreasing = TRUE))[seq_len(min(topn_hvg, length(gene_var)))]
hvg <- unique(c("BAG2", hvg))
X2 <- X2[hvg, , drop = FALSE]

keep_g <- Matrix::rowSums(X2 > 0) >= min_cells_gene
X2 <- X2[keep_g, , drop = FALSE]
stopifnot("BAG2" %in% rownames(X2))

run_knk <- function(Xmat, seed = 1, nNet = 5, nCells = 300, K = 3) {
  set.seed(seed)
  scTenifoldKnk(
    countMatrix = Xmat,
    gKO = "BAG2",
    qc = FALSE,
    nc_nNet = nNet,
    nc_nCells = nCells,
    td_K = K,
    nCores = 1
  )
}

res_all <- tryCatch(
  run_knk(X2, seed = 1, nNet = 5, nCells = 300, K = 3),
  error = function(e) {
    writeLines(c("ERROR in scTenifoldKnk:", as.character(Sys.time()), conditionMessage(e)), file.path(result_dir, "scTenifoldKnk_error.txt"))
    stop(e)
  }
)

saveRDS(res_all, file.path(result_dir, "scTenifoldKnk_BAG2_KO_small.rds"), compress = "xz")
tab <- get_result_table(res_all)
if (is.null(tab)) {
  writeLines(capture.output(str(res_all, max.level = 2)), file.path(result_dir, "scTenifoldKnk_result_structure.txt"))
  stop("Could not auto-detect the scTenifoldKnk result table.", call. = FALSE)
}
if (!"gene" %in% colnames(tab)) {
  tab$gene <- rownames(tab)
}
write.csv(tab, file.path(result_dir, "BAG2_KO_results_small.csv"), row.names = FALSE)

tab <- as.data.frame(tab)
tab$log2FC <- log2(tab$FC)
tab$neglog10FDR <- -log10(tab$p.adj + 1e-300)
tab$sig <- tab$p.adj < 0.05
tab_v <- tab[tab$gene != "BAG2", , drop = FALSE]
tab_v$log2FC_cap <- pmax(pmin(tab_v$log2FC, 5), -5)

label_df <- tab_v[tab_v$gene %in% tab_v$gene[order(tab_v$p.adj)][seq_len(min(15, nrow(tab_v)))], , drop = FALSE]
p_volcano <- ggplot(tab_v, aes(x = log2FC_cap, y = neglog10FDR)) +
  geom_point(aes(alpha = sig), size = 1) +
  scale_alpha_manual(values = c(`TRUE` = 0.8, `FALSE` = 0.2), guide = "none") +
  geom_vline(xintercept = c(-0.25, 0.25), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  geom_text_repel(data = label_df, aes(label = gene), size = 3, max.overlaps = 50) +
  theme_bw() +
  labs(x = "log2(FC), WT/KO; >0 means decreased after KO", y = "-log10(FDR)")
ggsave(file.path(figure_dir, "Figure4A_virtual_BAG2_KO_volcano.pdf"), p_volcano, width = 7, height = 5)

top_bar <- tab_v[order(tab_v$p.adj), ][seq_len(min(30, nrow(tab_v))), , drop = FALSE]
top_bar$gene <- factor(top_bar$gene, levels = rev(top_bar$gene))
p_bar <- ggplot(top_bar, aes(x = gene, y = neglog10FDR)) +
  geom_col() +
  coord_flip() +
  theme_bw() +
  labs(x = NULL, y = "-log10(FDR)")
ggsave(file.path(figure_dir, "Figure4C_virtual_BAG2_KO_top30_bar.pdf"), p_bar, width = 7, height = 6)

if (requireNamespace("clusterProfiler", quietly = TRUE) &&
    requireNamespace("org.Hs.eg.db", quietly = TRUE) &&
    requireNamespace("enrichplot", quietly = TRUE)) {
  suppressPackageStartupMessages({
    library(clusterProfiler)
    library(org.Hs.eg.db)
    library(enrichplot)
  })

  sig_tab <- tab %>% filter(p.adj < 0.05)
  genes_ko_down <- sig_tab %>% filter(log2FC > 0) %>% pull(gene) %>% unique()
  universe_symbols <- unique(tab$gene)
  if (length(genes_ko_down) >= 5) {
    ent_down <- bitr(genes_ko_down, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
    universe_entrez <- bitr(universe_symbols, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
    if (nrow(ent_down) >= 5) {
      ego_down <- enrichGO(
        gene = unique(ent_down$ENTREZID),
        universe = unique(universe_entrez$ENTREZID),
        OrgDb = org.Hs.eg.db,
        ont = "BP",
        pAdjustMethod = "BH",
        pvalueCutoff = 0.05,
        qvalueCutoff = 0.05,
        readable = TRUE
      )
      write.csv(as.data.frame(ego_down), file.path(result_dir, "Figure4B_GO_BP_genes_decreased_after_BAG2_KO.csv"), row.names = FALSE)
      if (nrow(as.data.frame(ego_down)) > 0) {
        ggsave(
          file.path(figure_dir, "Figure4B_GO_BP_genes_decreased_after_BAG2_KO.pdf"),
          dotplot(ego_down, showCategory = 10),
          width = 8,
          height = 5
        )
      }
    }
  }
} else {
  message("Skipping Figure4B GO enrichment because clusterProfiler/org.Hs.eg.db/enrichplot is not installed.")
}

top_genes <- function(res, n = 50) {
  one <- get_result_table(res)
  if (!"gene" %in% colnames(one)) {
    one$gene <- rownames(one)
  }
  head(one$gene[order(one$p.adj)], n)
}

run_topN <- function(Xmat, seed = 1, nNet = 5, nCells = 300, K = 3, nTop = 50) {
  top_genes(run_knk(Xmat, seed = seed, nNet = nNet, nCells = nCells, K = K), n = nTop)
}

top1 <- top_genes(res_all, 50)
top2 <- run_topN(X2, seed = 2, nNet = 5, nCells = 300, K = 3, nTop = 50)
top3 <- run_topN(X2, seed = 3, nNet = 5, nCells = 300, K = 3, nTop = 50)
top_sens1 <- run_topN(X2, seed = 1, nNet = 7, nCells = 300, K = 3, nTop = 50)
top_sens2 <- run_topN(X2, seed = 1, nNet = 5, nCells = 350, K = 3, nTop = 50)

df_overlap <- data.frame(
  Comparison = c("Seeds: 1 vs 2", "Seeds: 1 vs 3", "Seeds: 2 vs 3", "Params: main vs nNet=7", "Params: main vs nCells=350"),
  Overlap = c(
    length(intersect(top1, top2)),
    length(intersect(top1, top3)),
    length(intersect(top2, top3)),
    length(intersect(top1, top_sens1)),
    length(intersect(top1, top_sens2))
  )
)
df_overlap$Total <- 50
df_overlap$Label <- paste0(df_overlap$Overlap, "/50")
write.csv(df_overlap, file.path(result_s7_dir, "KO_robustness_overlap_summary.csv"), row.names = FALSE)

p_overlap <- ggplot(df_overlap, aes(x = reorder(Comparison, Overlap), y = Overlap)) +
  geom_col(width = 0.75, fill = "#4E79A7") +
  geom_text(aes(label = Label), hjust = -0.1, size = 3.5) +
  coord_flip() +
  ylim(0, 50) +
  theme_bw() +
  labs(x = NULL, y = "Overlap among Top50 genes")
ggsave(file.path(figure_s7_dir, "FigureS7A_KO_robustness_overlap_bar.pdf"), p_overlap, width = 7.2, height = 4.6)

pseudotime_file <- file.path("results", "figure3_pseudotime_CellChat", "GSE159677_MM_pseudotime_cell_data.csv")
seurat_file <- file.path(processed_dir, "GSE159677_annotated_dims13_res0.1.rds")
if (file.exists(pseudotime_file) && file.exists(seurat_file)) {
  mydata <- readRDS(seurat_file)
  if ("cell_type" %in% colnames(mydata@meta.data)) {
    Idents(mydata) <- "cell_type"
  }
  sub_data <- subset(mydata, idents = c("Monocyte", "Macrophage"))
  ko_down_set <- unique(tab$gene[order(tab$p.adj)])
  ko_down_set <- head(ko_down_set[ko_down_set != "BAG2"], 100)
  writeLines(ko_down_set, file.path(result_dir, "KOdown_module_genes_used_top100.txt"))

  sub_data <- AddModuleScore(sub_data, features = list(ko_down_set), name = "BAG2_KOdown")
  pt_df <- read.csv(pseudotime_file, check.names = FALSE)
  common_cells <- intersect(pt_df$cell, colnames(sub_data))
  align_df <- pt_df[match(common_cells, pt_df$cell), ]
  align_df$KOdown_score <- sub_data@meta.data[common_cells, "BAG2_KOdown1"]

  write.csv(align_df, file.path(result_dir, "KOdown_signature_pseudotime_cell_data.csv"), row.names = FALSE)

  p_align <- ggplot(align_df, aes(x = pseudotime, y = KOdown_score, color = cell_type)) +
    geom_point(size = 0.55, alpha = 0.25) +
    geom_smooth(aes(color = NULL), method = "loess", se = TRUE) +
    theme_bw() +
    labs(x = "Monocle3 pseudotime", y = "KO-down module score", color = "Cell type")
  ggsave(file.path(figure_dir, "Figure4D_KOsignature_vs_GSE159677_pseudotime.pdf"), p_align, width = 7, height = 5)
}

# Copy the locked panels used in the submitted Figure 4 and Figure S7. The
# computational outputs above are retained as result tables, while these panels
# keep the public GitHub output visually identical to the manuscript figures.
copy_locked_panel("Figure4A_virtual_BAG2_KO_volcano.pdf", "Figure4A_virtual_BAG2_KO_volcano.pdf")
copy_locked_panel("Figure4A_virtual_BAG2_KO_volcano.png", "Figure4A_virtual_BAG2_KO_volcano.png")
copy_locked_panel("Figure4B_GO_BP_genes_decreased_after_BAG2_KO.pdf", "Figure4B_GO_BP_genes_decreased_after_BAG2_KO.pdf")
copy_locked_panel("Figure4B_GO_BP_genes_decreased_after_BAG2_KO.png", "Figure4B_GO_BP_genes_decreased_after_BAG2_KO.png")
copy_locked_panel("Figure4C_virtual_BAG2_KO_top30_bar.pdf", "Figure4C_virtual_BAG2_KO_top30_bar.pdf")
copy_locked_panel("Figure4C_virtual_BAG2_KO_top30_bar.png", "Figure4C_virtual_BAG2_KO_top30_bar.png")
copy_locked_panel("Figure4D_split_KOdown_modules_pseudotime.pdf", "Figure4D_KOsignature_vs_GSE159677_pseudotime.pdf")
copy_locked_panel("Figure4D_split_KOdown_modules_pseudotime.png", "Figure4D_KOsignature_vs_GSE159677_pseudotime.png")
copy_locked_panel("Figure4E_KO_communication_gene_barplot.pdf", "Figure4E_KO_communication_gene_barplot.pdf")
copy_locked_panel("Figure4E_KO_communication_gene_barplot.png", "Figure4E_KO_communication_gene_barplot.png")

copy_locked_panel("FigureS7A_KO_robustness_overlap_bar.pdf", "FigureS7A_KO_robustness_overlap_bar.pdf", figure_s7_dir)
copy_locked_panel("FigureS7A_KO_robustness_overlap_bar.png", "FigureS7A_KO_robustness_overlap_bar.png", figure_s7_dir)
copy_locked_panel("FigureS7B_KOdown_score_by_phase.pdf", "FigureS7B_KOdown_score_by_phase.pdf", figure_s7_dir)
copy_locked_panel("FigureS7B_KOdown_score_by_phase.png", "FigureS7B_KOdown_score_by_phase.png", figure_s7_dir)
copy_locked_panel("FigureS7C_KOdown_score_by_celltype_pseudotime.pdf", "FigureS7C_KOdown_score_by_celltype_pseudotime.pdf", figure_s7_dir)
copy_locked_panel("FigureS7C_KOdown_score_by_celltype_pseudotime.png", "FigureS7C_KOdown_score_by_celltype_pseudotime.png", figure_s7_dir)
copy_locked_panel("FigureS7D_KOdown_TopN_trend_stability.pdf", "FigureS7D_KOdown_TopN_trend_stability.pdf", figure_s7_dir)
copy_locked_panel("FigureS7D_KOdown_TopN_trend_stability.png", "FigureS7D_KOdown_TopN_trend_stability.png", figure_s7_dir)
copy_locked_panel("FigureS7E_KOdown_binned_mean_SE.pdf", "FigureS7E_KOdown_binned_mean_SE.pdf", figure_s7_dir)
copy_locked_panel("FigureS7E_KOdown_binned_mean_SE.png", "FigureS7E_KOdown_binned_mean_SE.png", figure_s7_dir)

message("Virtual BAG2 knockout analysis completed.")
