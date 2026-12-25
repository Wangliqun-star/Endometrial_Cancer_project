

if (!exists("PROJECT_ROOT")) {
  if (!file.exists("config.R")) stop("Run scripts from the repository root.")
  source("config.R")
}
source(file.path(CODE_ROOT, "00_common.R"))
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggpubr)
  library(VennDiagram)
  library(ComplexHeatmap)
  library(circlize)
  library(RColorBrewer)
})

deg_sig <- fread(PATHS$deg_signif)
gly <- fread(PATHS$glycolysis_list)
sinfo <- fread(PATHS$sample_info)
expr <- fread(PATHS$expr_gly99)
unicox <- fread(PATHS$unicox)

gene_deg <- deg_sig$gene_name
gene_gly <- gly$GLYCOLYSIS_gene
gene_99 <- sort(intersect(gene_deg, gene_gly))

# ---- Venn diagram (Figure 1c) -------------------------------------------------
venn_plot <- venn.diagram(
  x = list(gene_deg, gene_gly),
  scaled = FALSE, alpha = 0.8, lwd = 1, lty = 1,
  col = c("#8DD3C7", "#FB8072"), label.col = "black",
  cex = 1.5, fontface = "bold", fill = c("#8DD3C7", "#FB8072"),
  category.names = c("DEG", "Glycolysis-related genes"),
  cat.dist = 0.03, cat.cex = 1.5, cat.fontface = "bold", cat.col = "black",
  cat.default.pos = "text", filename = NULL, output = FALSE
)
pdf(file.path(MAIN_FIG, "figure1c_venn.pdf"), width = 6, height = 6)
grid.draw(venn_plot)
dev.off()

# ---- heatmap of the 99 intersecting genes (Figure 1a) -------------------------
norm_data <- as.matrix(expr[, -1, with = FALSE])
rownames(norm_data) <- expr$gene
norm_data <- norm_data[gene_99, sinfo$sample, drop = FALSE]
norm_data <- t(apply(norm_data, 1, function(x) (x - mean(x)) / sd(x)))

type <- factor(sinfo$type, levels = c("tumor", "normal"),
               labels = c("Tumor", "Normal"))
top_annotation <- HeatmapAnnotation(
  Type = type,
  col = list(Type = c(Tumor = "#E64B35", Normal = "#4DBBD5"))
)
colors <- colorRampPalette(rev(brewer.pal(n = 7, name = "RdYlBu")))(100)
col_fun <- colorRamp2(seq(-2, 2, length.out = 100), colors)

pdf(file.path(MAIN_FIG, "figure1a_heatmap.pdf"), width = 9, height = 7)
ComplexHeatmap::Heatmap(
  norm_data,
  cluster_rows = TRUE, cluster_columns = TRUE,
  show_row_dend = TRUE, show_column_dend = FALSE,
  show_row_names = FALSE, show_column_names = FALSE,
  top_annotation = top_annotation, column_split = type,
  col = col_fun, name = "z-score",
  row_names_side = "left", column_title = ""
)
dev.off()

# ---- boxplots of prognostic genes (Figure 1e) --------------------------------
sig_genes <- unicox %>% dplyr::filter(pvalue < 0.05) %>% dplyr::pull(id)
box_genes <- intersect(sig_genes, gene_99)
box_data <- as.data.frame(t(norm_data))
box_data$sample <- rownames(box_data)
box_data <- dplyr::inner_join(as.data.frame(sinfo), box_data, by = "sample")
box_long <- box_data %>%
  dplyr::select(sample, type, dplyr::all_of(box_genes)) %>%
  tidyr::pivot_longer(cols = -c(sample, type), names_to = "gene", values_to = "value")

p_box <- ggplot(box_long, aes(x = type, y = value, fill = type)) +
  geom_boxplot(width = 0.6, outlier.size = 0.4) +
  facet_wrap(~ gene, scales = "free_y", ncol = 4) +
  stat_compare_means(aes(label = ..p.signif..), method = "wilcox.test",
                     hide.ns = TRUE, size = 3.2) +
  scale_fill_manual(values = c(tumor = "#E64B35", normal = "#4DBBD5")) +
  labs(x = NULL, y = "Expression (log2[TPM + 1])") +
  theme_pub() +
  theme(legend.position = "none", strip.text = element_text(face = "bold"))
ggsave(file.path(MAIN_FIG, "figure1e_boxplots.pdf"), p_box,
       width = 10, height = 7.5, device = cairo_pdf)

# table of the prognostic genes
fwrite(unicox %>% dplyr::filter(pvalue < 0.05),
       file.path(MAIN_TAB, "figure1d_univariate_cox_significant.csv"))
