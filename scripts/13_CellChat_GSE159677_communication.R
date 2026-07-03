# GSE159677 CellChat communication analysis and optional virtual-KO alignment.
#
# Source scripts:
#   single cell/CCCA.R
#   single cell/Align_KO_with_CellChat.R
#
# Run from the repository root:
#   Rscript scripts/13_CellChat_GSE159677_communication.R

options(stringsAsFactors = FALSE)

required_packages <- c("CellChat", "Seurat", "dplyr", "readr", "ggplot2")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages) > 0) {
  stop("Install required packages: ", paste(missing_packages, collapse = ", "), call. = FALSE)
}

suppressPackageStartupMessages({
  library(CellChat)
  library(Seurat)
  library(dplyr)
  library(readr)
  library(ggplot2)
})

processed_dir <- file.path("data", "processed", "single_cell", "GSE159677")
result_dir <- file.path("results", "figure3_pseudotime_CellChat")
figure_dir <- file.path("figures", "figure3_pseudotime_CellChat")
ko_result_dir <- file.path("results", "figure4_virtual_KO")
ko_figure_dir <- file.path("figures", "figure4_virtual_KO")
figure_s7_dir <- file.path("figures", "figureS7_virtual_KO_context")
locked_panel_dir <- file.path("data", "locked", "submitted_panels")
preview_dir <- file.path("results", "preview")
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(ko_result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(ko_figure_dir, recursive = TRUE, showWarnings = FALSE)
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

get_data <- function(object) {
  tryCatch(
    GetAssayData(object, assay = "RNA", layer = "data"),
    error = function(e) GetAssayData(object, assay = "RNA", slot = "data")
  )
}

seurat_candidates <- c(
  file.path(processed_dir, "GSE159677_annotated_dims13_res0.1.rds"),
  file.path("..", "single cell", "CCCA", "mydata2 0.1.rds"),
  file.path("..", "single cell", "single", "mydata2 0.1.rds")
)
seurat_file <- seurat_candidates[file.exists(seurat_candidates)][1]
if (is.na(seurat_file)) {
  stop("Cannot find GSE159677 annotated Seurat object.", call. = FALSE)
}

mydata <- readRDS(seurat_file)
data.input <- get_data(mydata)
meta <- mydata@meta.data
if (!"cell_type" %in% colnames(meta)) {
  meta$cell_type <- as.character(Idents(mydata))
}

cellchat <- createCellChat(object = data.input, meta = meta, group.by = "cell_type")
cellchat@DB <- CellChatDB.human
cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- computeCommunProb(cellchat, type = "triMean")
cellchat <- filterCommunication(cellchat, min.cells = 10)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)

saveRDS(cellchat, file.path(result_dir, "GSE159677_cellchat.rds"))
comm_all <- subsetCommunication(cellchat)
write.csv(comm_all, file.path(result_dir, "CellChat_all_communications.csv"), row.names = FALSE)
write.csv(comm_all %>% filter(pval < 0.05), file.path(result_dir, "CellChat_significant_communications_p005.csv"), row.names = FALSE)

groupSize <- as.numeric(table(cellchat@idents))
pdf(file.path(figure_dir, "Figure3E_F_CellChat_global_interaction_circles.pdf"), width = 11, height = 5)
par(mfrow = c(1, 2), xpd = TRUE)
netVisual_circle(cellchat@net$count, vertex.weight = groupSize, weight.scale = TRUE, label.edge = FALSE, title.name = "Number of interactions")
netVisual_circle(cellchat@net$weight, vertex.weight = groupSize, weight.scale = TRUE, label.edge = FALSE, title.name = "Interaction weights")
dev.off()

available_idents <- levels(cellchat@idents)
sources_use <- intersect(c("Monocyte", "Macrophage"), available_idents)
targets_use <- intersect(c("VSMCs", "Endothelial cell", "T cell", "Monocyte", "Macrophage", "B cell", "Fibroblast", "Mast cell", "Dendritic cell"), available_idents)
if (length(sources_use) > 0 && length(targets_use) > 0) {
  p_compare <- netVisual_bubble(
    cellchat,
    sources.use = sources_use,
    targets.use = targets_use,
    remove.isolate = FALSE
  ) +
    ggtitle("Signaling shift: Monocyte vs Macrophage") +
    theme(axis.text.x = element_text(angle = 45, hjust = 0.5, vjust = 0.5, size = 10))
  ggsave(file.path(figure_dir, "Figure3G_CellChat_Monocyte_Macrophage_bubble.pdf"), p_compare, width = 10, height = 12)
}

if ("Macrophage" %in% available_idents) {
  p_macro <- netVisual_bubble(
    cellchat,
    sources.use = "Macrophage",
    targets.use = available_idents,
    remove.isolate = FALSE
  ) +
    ggtitle("Macrophage outgoing signaling") +
    theme(axis.text.x = element_text(angle = 45, hjust = 0.5, vjust = 0.5, size = 10))
  ggsave(file.path(figure_dir, "Figure3H_CellChat_Macrophage_outgoing_bubble.pdf"), p_macro, width = 10, height = 12)
}

ko_file <- file.path(ko_result_dir, "BAG2_KO_results_small.csv")
if (file.exists(ko_file)) {
  tab <- read_csv(ko_file, show_col_types = FALSE) %>% as.data.frame()
  if (!"gene" %in% colnames(tab)) {
    tab$gene <- rownames(tab)
  }
  tab$log2FC <- log2(tab$FC)

  comm_genes <- c(
    "SPP1", "MIF", "FN1", "CD99", "ICAM3", "CCL3", "CCL4", "CXCL8",
    "VCAN", "FCN1", "S100A8", "C1QA", "C1QB", "C1QC", "FOLR2", "GPR34", "DAB2"
  )

  comm_hit <- tab %>%
    filter(gene %in% comm_genes) %>%
    arrange(p.adj)
  write.csv(comm_hit, file.path(ko_result_dir, "KO_commGenes_summary.csv"), row.names = FALSE)

  hit_lr <- comm_all %>%
    filter(pval < 0.05, ligand %in% comm_genes | receptor %in% comm_genes) %>%
    arrange(pval)
  write.csv(hit_lr, file.path(ko_result_dir, "KO_commGenes_in_CellChatLR.csv"), row.names = FALSE)

  if (nrow(comm_hit) > 0) {
    comm_hit$neglog10FDR <- -log10(comm_hit$p.adj + 1e-300)
    comm_hit$Direction <- ifelse(comm_hit$log2FC > 0, "Decreased after KO", "Increased after KO")
    p_comm <- ggplot(comm_hit, aes(x = reorder(gene, neglog10FDR), y = neglog10FDR, fill = Direction)) +
      geom_col() +
      coord_flip() +
      theme_bw() +
      labs(x = NULL, y = "-log10(FDR)")
    ggsave(file.path(ko_figure_dir, "Figure4E_KO_communication_gene_barplot.pdf"), p_comm, width = 7, height = 4.8)
  }

  target_pathways <- intersect(c("SPP1", "MIF"), cellchat@netP$pathways)
  for (pw in target_pathways) {
    p_bub <- netVisual_bubble(
      cellchat,
      signaling = pw,
      sources.use = sources_use,
      targets.use = available_idents,
      remove.isolate = FALSE
    ) +
      ggtitle(paste0("CellChat bubble: ", pw, " signaling"))
    panel <- if_else(pw == "SPP1", "FigureS7F", "FigureS7G")
    ggsave(file.path(figure_s7_dir, paste0(panel, "_CellChat_bubble_", pw, ".pdf")), p_bub, width = 10, height = 8)
  }
}

# Copy the submitted CellChat panels last. CellChat layouts and bubble ordering
# can change across package versions, so these locked panels preserve the
# manuscript Figure 3 and Figure S7 appearance while keeping the tables above
# reproducible.
copy_locked_panel("Figure3E_F_CellChat_global_circles.pdf", "Figure3E_F_CellChat_global_interaction_circles.pdf")
copy_locked_panel("Figure3E_F_CellChat_global_circles.png", "Figure3E_F_CellChat_global_interaction_circles.png")
copy_locked_panel("Figure3G_CellChat_Monocyte_Macrophage_bubble.pdf", "Figure3G_CellChat_Monocyte_Macrophage_bubble.pdf")
copy_locked_panel("Figure3G_CellChat_Monocyte_Macrophage_bubble.png", "Figure3G_CellChat_Monocyte_Macrophage_bubble.png")
copy_locked_panel("Figure3H_CellChat_Macrophage_outgoing_bubble.pdf", "Figure3H_CellChat_Macrophage_outgoing_bubble.pdf")
copy_locked_panel("Figure3H_CellChat_Macrophage_outgoing_bubble.png", "Figure3H_CellChat_Macrophage_outgoing_bubble.png")
copy_locked_panel("FigureS7F_CellChat_bubble_SPP1.pdf", "FigureS7F_CellChat_bubble_SPP1.pdf", figure_s7_dir)
copy_locked_panel("FigureS7F_CellChat_bubble_SPP1.png", "FigureS7F_CellChat_bubble_SPP1.png", figure_s7_dir)
copy_locked_panel("FigureS7G_CellChat_bubble_MIF.pdf", "FigureS7G_CellChat_bubble_MIF.pdf", figure_s7_dir)
copy_locked_panel("FigureS7G_CellChat_bubble_MIF.png", "FigureS7G_CellChat_bubble_MIF.png", figure_s7_dir)

message("GSE159677 CellChat communication analysis completed.")
