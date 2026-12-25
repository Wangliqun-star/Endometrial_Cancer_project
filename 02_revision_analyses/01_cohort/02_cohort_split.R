

if (!exists("PROJECT_ROOT")) source("config.R")
source(file.path(CODE_ROOT, "00_common.R"))

# ---- 1. Model input matrix ----------------------------------------------------
use_cox <- as.data.table(readRDS(PATHS$use_cox))
setnames(use_cox, 1, "ID")
stopifnot(nrow(use_cox) == 535L, !anyNA(use_cox))
ids <- use_cox$ID
genes99 <- setdiff(colnames(use_cox), c("ID", "OS_time", "OS"))

# ---- 2. Clinical annotation ---------------------------------------------------
parse_stage <- function(s) {
  s <- trimws(sub("^Stage ", "", ifelse(is.na(s), "", s)))
  out <- rep("", length(s))
  out[grepl("^IV", s)] <- "IV"
  out[grepl("^III", s) & out == ""] <- "III"
  out[grepl("^II", s) & out == ""] <- "II"
  out[grepl("^I", s) & out == ""] <- "I"
  out
}

parse_hist <- function(d) {
  d <- trimws(ifelse(is.na(d), "", d))
  dl <- tolower(d)
  out <- rep("", length(d))
  out[d != ""] <- "Other"
  out[grepl("endometrioid", dl)] <- "Endometrioid"
  out[grepl("serous", dl)] <- "Serous"
  out
}

cl <- fread(PATHS$clinical, sep = "\t")
cl <- cl[match(ids, cl$sample)]

cohort <- data.table(
  ID        = ids,
  OS_time   = as.numeric(use_cox$OS_time),
  OS        = as.integer(use_cox$OS),
  age       = suppressWarnings(as.numeric(cl[["age_at_index.demographic"]])),
  stage     = parse_stage(cl[["figo_stage.diagnoses"]]),
  histology = parse_hist(cl[["primary_diagnosis.diagnoses"]])
)

# ---- 3. Random 8:2 split (seed fixed; applied before feature selection) ------
set.seed(SPLIT_SEED)
train_index <- sample(seq_len(nrow(cohort)), size = as.integer(TRAIN_FRACTION * nrow(cohort)))
cohort[, split := "test"]
cohort[train_index, split := "train"]
cohort[, split := factor(split, levels = c("train", "test"))]

fwrite(cohort, file.path(DIR_CACHE, "cohort.csv"))

chr <- data.table(
  item = c("Patients", "Deaths", "Age, median (IQR)", "FIGO stage I / II / III / IV",
           "Histology endometrioid / serous / other",
           "Training split: patients", "Training split: deaths",
           "Internal test split: patients", "Internal test split: deaths"),
  value = c(
    nrow(cohort), sum(cohort$OS),
    sprintf("%.1f (%.1f-%.1f)", median(cohort$age, na.rm = TRUE),
            quantile(cohort$age, 0.25, na.rm = TRUE), quantile(cohort$age, 0.75, na.rm = TRUE)),
    sprintf("%d / %d / %d / %d", sum(cohort$stage == "I"), sum(cohort$stage == "II"),
            sum(cohort$stage == "III"), sum(cohort$stage == "IV")),
    sprintf("%d / %d / %d", sum(cohort$histology == "Endometrioid"),
            sum(cohort$histology == "Serous"), sum(cohort$histology == "Other")),
    sum(cohort$split == "train"), sum(cohort$OS[cohort$split == "train"]),
    sum(cohort$split == "test"), sum(cohort$OS[cohort$split == "test"])
  )
)
fwrite(chr, file.path(DIR_TABLES, "cohort_characteristics.csv"))
print(chr)

# ---- 4. Expression subset for downstream modules ------------------------------
# The raw STAR TPM matrix is large and is not stored in the repository. If it is
# absent (or the probe map is missing), the pre-built 541-gene subset shipped in
# data/use_data/expression_subset.csv is copied into outputs/revision/cache.
if (file.exists(PATHS$tpm) && file.exists(PATHS$probemap)) {
  gmt_txt <- fread(PATHS$gmt, sep = "\n", header = FALSE)[[1]]
  gmt_list <- lapply(strsplit(gmt_txt, "\t"), function(x) x[-c(1, 2)])
  names(gmt_list) <- vapply(strsplit(gmt_txt, "\t"), `[`, character(1), 1)
  hallmark <- gmt_list[c("HALLMARK_GLYCOLYSIS", "HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT")]
  wanted <- unique(c(genes99, unlist(hallmark)))

  pm <- fread(PATHS$probemap, select = c("id", "gene"))
  pm[, ens := sub("\\..*$", "", id)]
  pm <- pm[!duplicated(gene)]
  sym2ens <- setNames(pm$ens, pm$gene)
  ens2sym <- setNames(pm$gene, pm$ens)
  need_ens <- unique(sym2ens[intersect(wanted, names(sym2ens))])

  tpm <- fread(PATHS$tpm, select = c("Ensembl_ID", ids), showProgress = FALSE)
  tpm[, ens := sub("\\..*$", "", Ensembl_ID)]
  sub <- tpm[ens %in% need_ens]
  sub[, gene := ens2sym[ens]]
  num <- as.matrix(sub[, ids, with = FALSE])
  agg <- rowsum(num, group = sub$gene, reorder = FALSE)
  agg <- agg / as.vector(table(sub$gene)[rownames(agg)])
  expr <- data.table(gene = rownames(agg), agg)
  fwrite(expr, file.path(DIR_CACHE, "expression_subset.csv"))
  message(sprintf("Expression subset: %d genes x %d samples", nrow(expr), ncol(expr) - 1))
} else if (file.exists(PATHS$expr_subset)) {
  file.copy(PATHS$expr_subset, file.path(DIR_CACHE, "expression_subset.csv"), overwrite = TRUE)
  message("Raw STAR TPM not found; using data/use_data/expression_subset.csv")
} else {
  stop("Neither the raw STAR TPM matrix nor data/use_data/expression_subset.csv is available")
}
