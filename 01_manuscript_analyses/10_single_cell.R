
if (!exists("PROJECT_ROOT")) {
  if (!file.exists("config.R")) stop("Run scripts from the repository root.")
  source("config.R")
}
source(file.path(CODE_ROOT, "00_common.R"))
suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(Matrix)
  library(ggplot2)
})

sc_dir <- file.path(DATA_DIR, "single_cell")
mtx_files <- list.files(sc_dir, pattern = "matrix\\.mtx(\\.gz)?$",
                        recursive = TRUE, full.names = TRUE)

if (length(mtx_files) == 0) {
  message("No 10x matrices found under data/single_cell/; skipping single-cell analysis.")
} else {
  sample_dirs <- unique(dirname(mtx_files))
  object_list <- lapply(sample_dirs, function(d) {
    sample_name <- basename(d)
    mat <- Read10X(data.dir = d)
    CreateSeuratObject(counts = mat, project = sample_name,
                       min.cells = 3, min.features = 200)
  })
  names(object_list) <- vapply(sample_dirs, basename, character(1))
  sc <- if (length(object_list) == 1) object_list[[1]] else
    merge(object_list[[1]], y = object_list[-1], add.cell.ids = names(object_list),
          project = "EC_scRNA")
  sc <- tryCatch(JoinLayers(sc), error = function(e) sc)

  sc[["percent.mt"]] <- PercentageFeatureSet(sc, pattern = "^MT-")
  sc <- subset(sc, subset = nFeature_RNA > 200 & nFeature_RNA < 8000 & percent.mt < 20)

  sc <- NormalizeData(sc, normalization.method = "LogNormalize", scale.factor = 10000)
  sc <- FindVariableFeatures(sc, selection.method = "vst", nfeatures = 2000)
  sc <- ScaleData(sc)
  sc <- RunPCA(sc, features = VariableFeatures(sc), verbose = FALSE)

  reduction <- "pca"
  if (requireNamespace("harmony", quietly = TRUE)) {
    sc <- harmony::RunHarmony(sc, group.by.vars = "orig.ident",
                             reduction.use = "pca", verbose = FALSE)
    reduction <- "harmony"
  } else {
    message("Package harmony is not installed; PCA embedding used without batch correction.")
  }

  sc <- FindNeighbors(sc, dims = 1:20, reduction = reduction)
  sc <- FindClusters(sc, resolution = 0.1)
  sc <- RunUMAP(sc, dims = 1:20, reduction = reduction)

  celltype_map <- c(
    "0" = "Fibroblasts",
    "1" = "Epithelial cells",
    "2" = "T cells",
    "3" = "Endothelial cells",
    "4" = "Smooth muscle cells",
    "5" = "Macrophages",
    "6" = "Ciliated epithelial cells",
    "7" = "Malignant",
    "8" = "Endothelial cells"
  )
  cluster_ids <- as.character(sc$seurat_clusters)
  stopifnot(all(unique(cluster_ids) %in% names(celltype_map)))
  sc$celltype <- unname(celltype_map[cluster_ids])

  marker_genes <- list(
    "Epithelial cells" = c("EPCAM", "KRT8", "KRT18", "KRT19"),
    "Malignant" = c("MKI67", "TOP2A", "CDKN2A", "KRT17"),
    "Ciliated epithelial cells" = c("FOXJ1", "PIFO", "TPPP3", "DNAH5"),
    "T cells" = c("CD3D", "CD3E", "TRAC", "CD2"),
    "Macrophages" = c("CD68", "CD163", "C1QA", "LST1"),
    "Fibroblasts" = c("COL1A1", "COL1A2", "DCN", "LUM"),
    "Smooth muscle cells" = c("ACTA2", "TAGLN", "MYH11", "CNN1"),
    "Endothelial cells" = c("PECAM1", "VWF", "CLDN5", "KDR")
  )
  marker_genes <- lapply(marker_genes, function(x) intersect(x, rownames(sc)))
  marker_genes <- Filter(length, marker_genes)

  DefaultAssay(sc) <- "RNA"
  sc <- tryCatch(JoinLayers(sc, assay = "RNA"), error = function(e) sc)

  sc$celltype <- factor(as.character(sc$celltype), levels = names(marker_genes))
  dot_data <- DotPlot(sc, features = marker_genes, group.by = "celltype",
                      assay = "RNA", scale = TRUE)$data
  gene_order <- unique(unlist(marker_genes))
  dot_data$features.plot <- factor(dot_data$features.plot, levels = rev(gene_order))
  dot_data$id <- factor(dot_data$id, levels = names(marker_genes))
  p_dot <- ggplot(dot_data, aes(x = id, y = features.plot)) +
    geom_point(aes(size = pct.exp, fill = avg.exp.scaled), shape = 21,
               color = "#263244", stroke = 0.3) +
    scale_fill_gradient2(low = "#4B9AC4", mid = "#F8F9FB", high = "#D95A75",
                         midpoint = 0, limits = c(-2, 2), oob = scales::squish,
                         name = "Avg.exp.scaled") +
    scale_size(range = c(0.3, 6), limits = c(0, 100), name = "Pct.exp") +
    labs(title = "Cell-type Marker Expression", x = "Cell types", y = NULL) +
    theme_classic(base_size = 11) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"),
          axis.text.x = element_text(angle = 50, hjust = 1, vjust = 1),
          axis.text.y = element_text(face = "italic", size = 9),
          axis.ticks = element_blank(),
          panel.grid.major = element_line(color = "#E9EDF2", linewidth = 0.25),
          legend.position = "right")
  ggsave(file.path(MAIN_FIG, "figure6a_marker_dotplot.pdf"), p_dot,
         width = 11, height = 12, device = cairo_pdf)

  palette <- c("Malignant" = "#B83243", "Epithelial cells" = "#E39B9B",
               "Ciliated epithelial cells" = "#C487C4", "Fibroblasts" = "#D7B46A",
               "Endothelial cells" = "#6FA8C9", "Smooth muscle cells" = "#8FBF9F",
               "Macrophages" = "#9D9AD6", "T cells" = "#5A6B7B")

  sc$celltype <- factor(as.character(sc$celltype), levels = sort(names(marker_genes)))
  p_ct <- DimPlot(sc, reduction = "umap", group.by = "celltype", cols = palette,
                  pt.size = 0.12, label = TRUE, repel = TRUE, label.size = 3.2) +
    labs(title = "Cell types") + theme_classic(base_size = 10) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 11),
          axis.text = element_blank(), axis.ticks = element_blank(),
          axis.line = element_line(colour = "grey40"),
          legend.text = element_text(size = 8),
          legend.key.size = unit(0.35, "cm")) +
    guides(colour = guide_legend(override.aes = list(size = 2.5)))
  ggsave(file.path(MAIN_FIG, "figure6b_UMAP_celltype.pdf"), p_ct,
         width = 5, height = 4.3, device = cairo_pdf)

  p_cen <- FeaturePlot(sc, features = "CENPA", order = TRUE, pt.size = 0.15) +
    scale_colour_gradientn(colours = c("#E6E8EC", "#B8C4DE", "#6C84C9", "#2F3F8F"),
                           limits = c(0, 3), oob = scales::squish, name = "CENPA") +
    labs(title = "CENPA") + theme_classic(base_size = 10) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 11),
          axis.text = element_blank(), axis.ticks = element_blank(),
          axis.line = element_line(colour = "grey40"))
  ggsave(file.path(MAIN_FIG, "figure6c_CENPA_feature.pdf"), p_cen,
         width = 4.6, height = 4.3, device = cairo_pdf)

  sc$CENPA_expr <- FetchData(sc, vars = "CENPA")$CENPA
  sc <- CellCycleScoring(sc, s.features = cc.genes.updated.2019$s.genes,
                         g2m.features = cc.genes.updated.2019$g2m.genes,
                         set.ident = FALSE)
  meta <- sc@meta.data

  qc_tab <- as.data.frame(table(Sample = sc$orig.ident))
  names(qc_tab) <- c("Sample", "Cells_retained_after_QC")
  fwrite(qc_tab, file.path(MAIN_TAB, "singlecell_QC_per_sample.csv"))

  cenpa_tab <- meta %>%
    dplyr::group_by(celltype) %>%
    dplyr::summarise(n_cells = dplyr::n(),
                     CENPA_positive = sum(CENPA_expr > 0),
                     pct = CENPA_positive / n_cells * 100,
                     mean_expr = mean(CENPA_expr), .groups = "drop") %>%
    dplyr::arrange(dplyr::desc(pct))
  fwrite(as.data.frame(cenpa_tab), file.path(MAIN_TAB, "CENPA_by_celltype.csv"))

  sample_tab <- meta %>%
    dplyr::group_by(orig.ident, celltype) %>%
    dplyr::summarise(n_cells = dplyr::n(),
                     CENPA_positive = sum(CENPA_expr > 0),
                     pct = CENPA_positive / n_cells * 100,
                     .groups = "drop") %>%
    dplyr::arrange(celltype, orig.ident)
  fwrite(as.data.frame(sample_tab), file.path(MAIN_TAB, "CENPA_by_sample_celltype.csv"))

  phase_tab <- meta %>%
    dplyr::group_by(Phase) %>%
    dplyr::summarise(n_cells = dplyr::n(),
                     CENPA_positive = sum(CENPA_expr > 0),
                     pct = CENPA_positive / n_cells * 100,
                     .groups = "drop")
  fwrite(as.data.frame(phase_tab), file.path(MAIN_TAB, "CENPA_by_phase.csv"))

  meta$celltype <- factor(as.character(meta$celltype),
                          levels = as.character(cenpa_tab$celltype))
  lab <- meta %>%
    dplyr::group_by(celltype) %>%
    dplyr::summarise(n = dplyr::n(), pct = 100 * mean(CENPA_expr > 0),
                     .groups = "drop")

  p1 <- ggplot(meta, aes(celltype, CENPA_expr, fill = celltype)) +
    geom_violin(scale = "width", trim = TRUE, linewidth = 0.35, colour = "#333333") +
    scale_fill_manual(values = palette[levels(meta$celltype)]) +
    scale_y_continuous(limits = c(0, 2.65), breaks = c(0, 0.5, 1.0, 1.5, 2.0),
                       expand = expansion(mult = c(0, 0.02))) +
    labs(x = NULL, y = "CENPA expression (log-normalized)",
         title = "CENPA expression across cell types") +
    theme_classic(base_size = 10) +
    theme(legend.position = "none",
          axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1, size = 8.5),
          plot.title = element_text(hjust = 0.5, size = 11, face = "bold"),
          axis.title.y = element_text(size = 9)) +
    geom_text(data = lab, aes(x = celltype, y = 2.22, label = sprintf("%.1f%%", pct)),
              inherit.aes = FALSE, size = 3, fontface = "bold") +
    geom_text(data = lab, aes(x = celltype, y = 2.44, label = paste0("n=", n)),
              inherit.aes = FALSE, size = 2.5, colour = "#666666")

  ph <- meta %>%
    dplyr::group_by(Phase) %>%
    dplyr::summarise(n = dplyr::n(), pct = 100 * mean(CENPA_expr > 0),
                     pos = sum(CENPA_expr > 0), .groups = "drop")
  ph$Phase <- factor(ph$Phase, levels = c("G1", "S", "G2M"))
  p2 <- ggplot(ph, aes(Phase, pct, fill = Phase)) +
    geom_col(width = 0.65) +
    geom_text(aes(label = sprintf("%.1f%% (%d/%d)", pct, pos, n)),
              vjust = -0.35, size = 2.9) +
    scale_fill_manual(values = c("G1" = "#B8C4CE", "S" = "#E3B58C", "G2M" = "#B83243")) +
    scale_y_continuous(limits = c(0, 5.3), breaks = seq(0, 5, 1)) +
    labs(x = "Cell-cycle phase", y = "CENPA-positive cells (%)",
         title = "CENPA positivity by phase") +
    theme_classic(base_size = 10) +
    theme(legend.position = "none",
          plot.title = element_text(hjust = 0.5, face = "bold", size = 11))

  meta$CENPA_status <- factor(ifelse(meta$CENPA_expr > 0, "CENPA-positive", "CENPA-negative"),
                              levels = c("CENPA-negative", "CENPA-positive"))
  p3 <- ggplot(meta, aes(CENPA_status, G2M.Score, fill = CENPA_status)) +
    geom_violin(scale = "width", linewidth = 0.35, colour = "#333333") +
    scale_fill_manual(values = c("CENPA-negative" = "#B8C4CE", "CENPA-positive" = "#B83243")) +
    labs(x = NULL, y = "G2M score", title = "G2M programme by CENPA status") +
    theme_classic(base_size = 10) +
    theme(legend.position = "none",
          plot.title = element_text(hjust = 0.5, face = "bold", size = 11))

  p_supp <- (p1 | p2 | p3) + plot_annotation(tag_levels = "a")
  ggsave(file.path(MAIN_FIG, "figureS_CENPA_singlecell.pdf"), p_supp,
         width = 16, height = 4.3, device = cairo_pdf)
}
