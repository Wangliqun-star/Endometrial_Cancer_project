
if (!exists("PROJECT_ROOT")) source("config.R")
source(file.path(CODE_ROOT, "00_common.R"))

gly <- fread(PATHS$glycolysis_list)
deg <- fread(PATHS$deg_table)

deg_sig <- deg[abs(logFC) > DEG_LOGFC_CUTOFF & FDR < DEG_FDR_CUTOFF]
genes99 <- sort(intersect(gly[["GLYCOLYSIS_gene"]], deg_sig$gene_name))

use_cox <- readRDS(PATHS$use_cox)
model_genes <- colnames(use_cox)[-(1:3)]
stopifnot(setequal(genes99, model_genes))

out <- deg_sig[gene_name %in% genes99,
               .(gene = gene_name, logFC = round(logFC, 3), FDR = signif(FDR, 3))]
setorder(out, FDR, gene)
fwrite(out, file.path(DIR_TABLES, "gene_set_glycolysis_DEG.csv"))

message(sprintf("Glycolysis genes: %d; DEGs: %d; intersection: %d",
                nrow(gly), nrow(deg_sig), length(genes99)))
