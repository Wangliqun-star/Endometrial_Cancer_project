

if (!exists("PROJECT_ROOT")) source("config.R")
source(file.path(CODE_ROOT, "00_common.R"))

base <- read_analysis_cohort()
ids <- base$ID
hi <- base$group == "High"
nh <- sum(hi)
nl <- sum(!hi)

summ_bh <- function(name, pv) {
  qv <- p.adjust(pv, "BH")
  data.table(dataset = name, n_tests = length(pv),
             n_p_lt_005 = sum(pv < 0.05, na.rm = TRUE),
             n_q_lt_005 = sum(qv < 0.05, na.rm = TRUE))
}

# ---- 1. Univariate Cox of the 99 glycolysis-related genes (training split) -----
cox <- fread(file.path(DIR_TABLES, "univariate_cox_training.csv"))
cox[, q := p.adjust(p, "BH")]
fwrite(cox[, .(gene, HR, CI_low, CI_high, p, q, sig_p = selected,
               sig_q = as.integer(q < 0.05))],
       file.path(DIR_TABLES, "N5_unicoX_BH.csv"))
p_cox <- cox$p

# ---- 2. GSEA across all Hallmark gene sets ------------------------------------
g <- as.data.frame(readRDS(PATHS$gsea_rds))
setDT(g)
g[, q_bh := p.adjust(pvalue, "BH")]
if (!"qvalue" %in% names(g)) g[, qvalue := NA_real_]
fwrite(g[, .(gene_set = ID, setSize, NES = round(NES, 3), p = signif(pvalue, 3),
             q_bh = signif(q_bh, 3), q_original = qvalue, p_adj_original = p.adjust)],
       file.path(DIR_TABLES, "N5_GSEA_BH.csv"))
p_gsea <- g$pvalue

# ---- 3. CIBERSORT immune cell subsets (22 cell types, Wilcoxon) ----------------
hdr <- names(fread(PATHS$immune, nrows = 0))
cnames <- grep("_CIBERSORT$", hdr, value = TRUE)
inf <- fread(PATHS$immune, select = c(hdr[1], cnames), showProgress = FALSE)
setnames(inf, 1, "sample")
inf[, key15 := substr(sample, 1, 15)]
idx <- match(substr(ids, 1, 15), inf$key15)
cat("immune matched:", sum(!is.na(idx)), "of", length(ids), " cell types:", length(cnames), "\n")
inf_m <- inf[idx]
imm <- rbindlist(lapply(cnames, function(cn) {
  v <- suppressWarnings(as.numeric(inf_m[[cn]]))
  a <- v[hi]
  b <- v[!hi]
  wt <- suppressWarnings(wilcox.test(a, b, exact = FALSE))
  data.table(cell_type = sub("_CIBERSORT$", "", cn),
             median_high = round(median(a, na.rm = TRUE), 4),
             median_low = round(median(b, na.rm = TRUE), 4),
             diff = round(median(a, na.rm = TRUE) - median(b, na.rm = TRUE), 4),
             p = wt$p.value)
}))
p_imm <- imm$p
imm[, q := p.adjust(p, "BH")]
setorder(imm, p)
imm[, `:=`(p = signif(p, 3), q = signif(q, 3))]
fwrite(imm, file.path(DIR_TABLES, "N5_immune_BH.csv"))

# ---- 4. Somatic mutations (Fisher exact) and TMB (Wilcoxon) --------------------
# Use the compact three-column mutation table when present; the full MAF is not
# stored in the repository because of its size.
maf_path <- if (file.exists(PATHS$maf_minimal)) PATHS$maf_minimal else PATHS$maf
maf <- fread(maf_path, sep = ",",
             select = c("Hugo_Symbol", "Variant_Classification", "Tumor_Sample_Barcode"),
             showProgress = FALSE)
nonsyn <- c("Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins",
            "Splice_Site", "In_Frame_Del", "In_Frame_Ins", "Nonstop_Mutation",
            "Translation_Start_Site")
maf[, bc := substr(Tumor_Sample_Barcode, 1, 16)]
maf <- maf[bc %in% ids & Variant_Classification %in% nonsyn]

cnt <- maf[, .N, by = bc]
tmb <- cnt$N[match(ids, cnt$bc)]
tmb[is.na(tmb)] <- 0
wt <- wilcox.test(tmb[hi], tmb[!hi], exact = FALSE)
z_tmb <- (unname(wt$statistic) - nh * nl / 2) / sqrt(nh * nl * (nh + nl + 1) / 12)
fwrite(data.table(metric = "Nonsynonymous mutation count per sample",
                  median_high = median(tmb[hi]), median_low = median(tmb[!hi]),
                  median_all = median(tmb), wilcoxon_z = round(z_tmb, 3),
                  p = signif(wt$p.value, 3), n = length(ids)),
       file.path(DIR_TABLES, "N5_TMB_wilcoxon.csv"))

gm <- unique(maf[, .(Hugo_Symbol, bc)])
gm_list <- split(gm$bc, gm$Hugo_Symbol)
gene_n <- lengths(gm_list)
cand_genes <- names(gene_n)[gene_n >= 27]   # mutated in >= 5% of the 535 samples
cat("mutation candidate genes (>=27 samples):", length(cand_genes), "\n")

fisher_rows <- rbindlist(lapply(cand_genes, function(gene) {
  mut <- gm_list[[gene]]
  in_mut <- ids %in% mut
  a <- sum(hi & in_mut)
  b <- sum(hi & !in_mut)
  c <- sum(!hi & in_mut)
  d <- sum(!hi & !in_mut)
  ft <- fisher.test(matrix(c(a, b, c, d), nrow = 2, byrow = TRUE))
  data.table(gene = gene, mut_high = a, wt_high = b, mut_low = c, wt_low = d,
             freq_high = round(a / max(a + b, 1), 4),
             freq_low = round(c / max(c + d, 1), 4),
             OR = unname(ft$estimate), p = ft$p.value)
}))
fisher_rows[, q := p.adjust(p, "BH")]
all_f <- copy(fisher_rows)[order(p)]
all_f[, `:=`(OR = round(OR, 3), p = signif(p, 3), q = signif(q, 3))]
fwrite(all_f, file.path(DIR_TABLES, "N5_mutation_Fisher_all.csv"))

top <- fisher_rows[order(-(mut_high + mut_low))][1:20]
top[, q := p.adjust(p, "BH")]
p_mut_top <- top$p
top <- top[order(p)]
setcolorder(top, c("gene", "mut_high", "wt_high", "mut_low", "wt_low",
                   "freq_high", "freq_low", "OR", "p", "q"))
top[, `:=`(OR = round(OR, 3), p = signif(p, 3), q = signif(q, 3))]
fwrite(top, file.path(DIR_TABLES, "N5_mutation_Fisher_BH.csv"))

# ---- 5. Predicted drug sensitivity (oncoPredict GDSC IC50, Wilcoxon) -----------
drug <- fread(PATHS$drug)
setnames(drug, 1, "ID")
drug <- drug[match(ids, drug$ID)]
stopifnot(all(drug$ID == ids))
dnames <- setdiff(names(drug), "ID")
drug_rows <- rbindlist(lapply(dnames, function(dn) {
  v <- suppressWarnings(as.numeric(drug[[dn]]))
  a <- v[hi]
  b <- v[!hi]
  wt <- suppressWarnings(wilcox.test(a, b, exact = FALSE))
  data.table(drug = dn, median_high = round(median(a, na.rm = TRUE), 4),
             median_low = round(median(b, na.rm = TRUE), 4),
             diff = round(median(a, na.rm = TRUE) - median(b, na.rm = TRUE), 4),
             p = wt$p.value)
}))
p_drug <- drug_rows$p
drug_rows[, q := p.adjust(p, "BH")]
setorder(drug_rows, p)
drug_rows[, `:=`(p = signif(p, 3), q = signif(q, 3))]
fwrite(drug_rows, file.path(DIR_TABLES, "N5_drug_BH.csv"))

# ---- Summary ------------------------------------------------------------------
summary_dt <- rbindlist(list(
  summ_bh("Univariate Cox (99 glycolysis genes)", p_cox),
  summ_bh("GSEA (Hallmark)", p_gsea),
  summ_bh("Immune cells (22 CIBERSORT, Wilcoxon)", p_imm),
  summ_bh("Somatic mutations (Fisher, top-20 mutated genes)", p_mut_top),
  summ_bh("Drug sensitivity (GDSC predicted IC50, Wilcoxon)", p_drug)
))
fwrite(summary_dt, file.path(DIR_TABLES, "N5_BH_summary.csv"))
print(summary_dt)
