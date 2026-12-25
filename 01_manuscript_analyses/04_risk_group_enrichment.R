

if (!exists("PROJECT_ROOT")) {
  if (!file.exists("config.R")) stop("Run scripts from the repository root.")
  source("config.R")
}
source(file.path(CODE_ROOT, "00_common.R"))
suppressPackageStartupMessages({
  library(dplyr)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(enrichplot)
})

risk <- fread(PATHS$risk_score)

# ---- 1. risk-group DEGs (recomputed when the count matrix is available) ------
count_path <- file.path(MAIN_OUT, "data_prep", "UCEC_exp_count.rds")
if (file.exists(count_path)) {
  suppressPackageStartupMessages(library(edgeR))
  exp_count <- readRDS(count_path)
  group_sample <- risk %>% dplyr::arrange(dplyr::desc(group))
  expr_by_group <- exp_count %>% dplyr::select(group_sample$ID)
  group_list <- factor(group_sample$group, levels = c("low", "high"))
  design <- model.matrix(~ 0 + group_list)
  rownames(design) <- colnames(expr_by_group)
  colnames(design) <- levels(group_list)
  dge <- DGEList(counts = expr_by_group, group = group_list)
  dge <- dge[rowSums(cpm(dge) > 1) >= 0, , keep.lib.sizes = FALSE]
  dge <- calcNormFactors(dge)
  dge <- estimateGLMCommonDisp(dge, design)
  dge <- estimateGLMTrendedDisp(dge, design)
  dge <- estimateGLMTagwiseDisp(dge, design)
  fit <- glmFit(dge, design)
  results <- glmLRT(fit, contrast = c(-1, 1))
  deg_all <- as.data.frame(topTags(results, n = nrow(dge)))
  deg_all$gene <- rownames(deg_all)
  deg_all <- deg_all %>% dplyr::filter(logFC != 0)
  deg_sig <- deg_all %>% dplyr::filter(abs(logFC) > 1, PValue < 0.05)
  fwrite(deg_all, file.path(MAIN_TAB, "risk_group_DEG.csv"))
  fwrite(deg_sig, file.path(MAIN_TAB, "risk_group_DEG_signif.csv"))
} else {
  message("Count matrix not found; using pre-computed risk-group DEG tables in data/.")
  deg_all <- fread(PATHS$rg_deg)
  deg_sig <- fread(PATHS$rg_deg_signif)
  if (!"gene_name" %in% names(deg_all)) setnames(deg_all, names(deg_all)[6], "gene_name")
  if (!"gene_name" %in% names(deg_sig)) setnames(deg_sig, names(deg_sig)[6], "gene_name")
}

if (!"gene_name" %in% names(deg_all)) deg_all$gene_name <- deg_all$gene
if (!"gene_name" %in% names(deg_sig)) deg_sig$gene_name <- deg_sig$gene

# ---- 2. volcano plot (Figure 3a) ----------------------------------------------
deg_plot <- deg_all
n_up <- sum(deg_plot$logFC > 1 & deg_plot$PValue < 0.05)
n_down <- sum(deg_plot$logFC < -1 & deg_plot$PValue < 0.05)
n_ns <- nrow(deg_plot) - n_up - n_down
deg_plot$class <- dplyr::case_when(
  deg_plot$logFC > 1 & deg_plot$PValue < 0.05 ~ sprintf("Up (%d)", n_up),
  deg_plot$logFC < -1 & deg_plot$PValue < 0.05 ~ sprintf("Down (%d)", n_down),
  TRUE ~ sprintf("No (%d)", n_ns)
)
deg_plot$log10P <- -log10(deg_plot$PValue)
p_volcano <- ggplot(deg_plot, aes(x = logFC, y = log10P, colour = class)) +
  geom_point(alpha = 0.9, size = 1.4) +
  scale_colour_manual(values = c("steelblue", "grey", "brown")) +
  geom_vline(xintercept = c(-1, 1), linetype = 4, colour = "black", linewidth = 0.5) +
  geom_hline(yintercept = -log10(0.05), linetype = 4, colour = "black", linewidth = 0.5) +
  labs(x = "log2FC", y = "-log10 P") +
  theme_pub() +
  theme(legend.title = element_blank())
ggsave(file.path(MAIN_FIG, "figure3a_volcano.pdf"), p_volcano,
       width = 6.5, height = 5.5, device = cairo_pdf)

# ---- 3. GSEA of Hallmark gene sets (Figure 3d, 3e) -----------------------------
geneList <- deg_all$logFC
names(geneList) <- deg_all$gene_name
geneList <- sort(geneList, decreasing = TRUE)
geneSet <- clusterProfiler::read.gmt(PATHS$gmt)

gsea <- GSEA(geneList, TERM2GENE = geneSet, pvalueCutoff = 1,
             minGSSize = 5, maxGSSize = 500, eps = 0,
             pAdjustMethod = "fdr")
saveRDS(gsea, file.path(MAIN_TAB, "GSEA_result.rds"))
gsea_df <- as.data.frame(gsea)
fwrite(gsea_df %>% dplyr::filter(p.adjust < 0.05),
       file.path(MAIN_TAB, "GSEA_result_significant.csv"))

gsea_top <- gsea_df %>% dplyr::filter(pvalue < 0.05) %>%
  dplyr::arrange(pvalue) %>% utils::head(11)
if (nrow(gsea_top) > 0) {
  gsea_top$GeneRatio <- gsea_top$setSize / gsea_top$rank
  gsea_top <- gsea_top %>% dplyr::arrange(GeneRatio)
  gsea_top$Description <- factor(gsea_top$Description, levels = gsea_top$Description)
  p_gsea <- ggplot(gsea_top, aes(x = GeneRatio, y = Description,
                                 size = setSize, colour = pvalue)) +
    geom_point(alpha = 0.9) +
    scale_size_continuous(range = c(3, 10)) +
    scale_colour_gradient(low = "#E64B35", high = "#4DBBD5") +
    labs(x = "GeneRatio", y = NULL, title = "GSEA (Hallmark)") +
    theme_pub()
  ggsave(file.path(MAIN_FIG, "figure3d_GSEA_bubble.pdf"), p_gsea,
         width = 7.5, height = 6, device = cairo_pdf)
}

use_path <- c("HALLMARK_KRAS_SIGNALING_DN", "HALLMARK_G2M_CHECKPOINT",
              "HALLMARK_E2F_TARGETS", "HALLMARK_WNT_BETA_CATENIN_SIGNALING",
              "HALLMARK_MYC_TARGETS_V1")
use_path <- intersect(use_path, gsea_df$ID)
if (length(use_path) > 0) {
  pdf(file.path(MAIN_FIG, "figure3e_GSEA_curves.pdf"), width = 9, height = 7)
  print(gseaplot2(gsea, use_path,
                  color = c("#C6B3D3", "#ED9F9B", "#80BABA", "#6BB7E8", "#998DB7"),
                  pvalue_table = TRUE))
  dev.off()
}

# ---- 4. GO and KEGG enrichment (Figure 3b, 3c) ---------------------------------
gene.df <- bitr(deg_sig$gene_name, fromType = "SYMBOL",
                toType = "ENTREZID", OrgDb = org.Hs.eg.db)

go_all <- enrichGO(gene = gene.df$ENTREZID, keyType = "ENTREZID",
                   OrgDb = org.Hs.eg.db, ont = "ALL",
                   pvalueCutoff = 0.05, pAdjustMethod = "BH",
                   minGSSize = 10, maxGSSize = 500,
                   qvalueCutoff = 0.05, readable = TRUE)
go_result <- as.data.frame(go_all)
fwrite(go_result, file.path(MAIN_TAB, "GO_result.csv"))
go_top <- go_result %>% dplyr::group_by(ONTOLOGY) %>%
  dplyr::slice_min(pvalue, n = 10, with_ties = FALSE) %>% dplyr::ungroup()
if (nrow(go_top) > 0) {
  p_go <- ggplot(go_top, aes(x = reorder(Description, Count), y = Count,
                             fill = ONTOLOGY)) +
    geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.6) +
    facet_grid(ONTOLOGY ~ ., scale = "free_y", space = "free_y") +
    coord_flip() +
    scale_fill_manual(values = c(CC = "skyblue", BP = "pink", MF = "lightgreen")) +
    labs(x = NULL, y = "Gene number", title = "Top GO terms") +
    theme_pub()
  ggsave(file.path(MAIN_FIG, "figure3b_GO.pdf"), p_go,
         width = 8, height = 8, device = cairo_pdf)
}

kegg <- tryCatch(
  enrichKEGG(gene = gene.df$ENTREZID, organism = "hsa", pvalueCutoff = 1,
             pAdjustMethod = "BH", minGSSize = 3, maxGSSize = 500,
             qvalueCutoff = 1, use_internal_data = FALSE),
  error = function(e) NULL
)
if (!is.null(kegg)) {
  kegg_result <- as.data.frame(kegg)
  kegg_sig <- kegg_result %>% dplyr::filter(pvalue < 0.05)
  fwrite(kegg_sig, file.path(MAIN_TAB, "KEGG_result.csv"))
  if (nrow(kegg_sig) > 0) {
    kegg_sig$pvalue_group <- cut(kegg_sig$pvalue,
                                 breaks = c(0, 0.001, 0.01, 0.05),
                                 labels = c("p < 0.001", "0.001 <= p < 0.01",
                                            "0.01 <= p < 0.05"))
    p_kegg <- ggplot(kegg_sig, aes(x = reorder(Description, -log10(pvalue)),
                                   y = -log10(pvalue))) +
      geom_point(aes(size = Count, colour = pvalue_group), alpha = 0.7) +
      scale_size_continuous(range = c(1, 10)) +
      scale_colour_manual(values = c("p < 0.001" = "#DC0000",
                                     "0.001 <= p < 0.01" = "#F39B7F",
                                     "0.01 <= p < 0.05" = "#4DBBD5")) +
      labs(x = NULL, y = "-log10(P-value)", size = "Count", colour = "P-value",
           title = "KEGG enrichment") +
      coord_flip() +
      theme_pub()
    ggsave(file.path(MAIN_FIG, "figure3c_KEGG.pdf"), p_kegg,
           width = 8, height = 6, device = cairo_pdf)
  }
}
