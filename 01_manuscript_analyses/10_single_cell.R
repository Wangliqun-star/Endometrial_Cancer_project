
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

  # ---- quality control --------------------------------------------------------
  sc[["percent.mt"]] <- PercentageFeatureSet(sc, pattern = "^MT-")
  sc <- subset(sc, subset = nFeature_RNA > 200 & nFeature_RNA < 5000 & percent.mt < 20)

  # ---- normalisation, dimensionality reduction and integration ----------------
  sc <- NormalizeData(sc, normalization.method = "LogNormalize", scale.factor = 10000)
  sc <- FindVariableFeatures(sc, selection.method = "vst", nfeatures = 2000)
  sc <- ScaleData(sc)
  sc <- RunPCA(sc, features = VariableFeatures(sc), verbose = FALSE)

  reduction <- "pca"
  if (requireNamespace("harmony", quietly = TRUE)) {
    sc <- harmony::RunHarmony(sc, group.by.vars = "orig.ident",
                              dims.use = 1:20, verbose = FALSE)
    reduction <- "harmony"
  } else {
    message("Package harmony is not installed; PCA embedding used without batch correction.")
  }

  sc <- FindNeighbors(sc, dims = 1:20, reduction = reduction)
  sc <- FindClusters(sc, resolution = 0.5)
  sc <- RunUMAP(sc, dims = 1:20, reduction = reduction)

  # ---- marker-based cell-type annotation --------------------------------------
  markers <- list(
    "Epithelial"          = c("EPCAM", "KRT8", "KRT18", "KRT19"),
	"Malignant"          = c("MKI67", "TOP2A", "CDKN2A", "KRT17"),
    "Ciliated epithelial" = c("FOXJ1", "DNAH5", "PIFO", "TPPP3"),
    "T cells"             = c("CD3D", "CD3E", "CD2", "TRAC"),
    "Macrophages"         = c("CD68", "CD163", "C1QA", "LST1"),
    "Fibroblasts"         = c("COL1A1", "COL1A2", "DCN", "LUM"),
	"Smooth muscle"       = c("ACTA2", "TAGLN", "MYH11", "CNN1"),
    "Endothelial"         = c("PECAM1", "VWF", "KDR", "CLDN5")

  )
  sc <- AddModuleScore(sc, features = markers, name = "celltype_score", seed = 123)
  score_cols <- paste0("celltype_score", seq_along(markers))
  scores <- as.matrix(sc@meta.data[, score_cols])
  colnames(scores) <- names(markers)
  sc$celltype <- colnames(scores)[max.col(scores, ties.method = "first")]
  sc$celltype <- factor(sc$celltype, levels = names(markers))

  # ---- CENPA expression across cell populations --------------------------------
  pdf(file.path(MAIN_FIG, "figure6a_UMAP_celltype.pdf"), width = 7, height = 6)
  print(DimPlot(sc, reduction = "umap", group.by = "celltype", label = TRUE,
                repel = TRUE, pt.size = 0.4) + NoLegend() +
          theme_pub() + labs(title = "Cell populations"))
  dev.off()

  pdf(file.path(MAIN_FIG, "figure6a_CENPA_feature.pdf"), width = 6.5, height = 6)
  print(FeaturePlot(sc, features = "CENPA", reduction = "umap",
                    order = TRUE, pt.size = 0.4) +
          theme_pub() + labs(title = "CENPA"))
  dev.off()

  pdf(file.path(MAIN_FIG, "figure6a_CENPA_violin.pdf"), width = 8, height = 5)
  print(VlnPlot(sc, features = "CENPA", group.by = "celltype", pt.size = 0) +
          theme_pub() + labs(x = NULL, title = "CENPA by cell population"))
  dev.off()

  cenpa_data <- FetchData(sc, vars = "CENPA")
  cenpa_data$celltype <- sc$celltype
  cenpa_tab <- cenpa_data %>%
    dplyr::group_by(celltype) %>%
    dplyr::summarise(n_cells = dplyr::n(),
                     mean_CENPA = mean(CENPA, na.rm = TRUE),
                     pct_CENPA_positive = mean(CENPA > 0, na.rm = TRUE))
  fwrite(cenpa_tab, file.path(MAIN_TAB, "CENPA_by_celltype.csv"))
}
