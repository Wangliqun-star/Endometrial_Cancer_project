

if (!exists("PROJECT_ROOT")) {
  if (!file.exists("config.R")) stop("Run scripts from the repository root.")
  source("config.R")
}
source(file.path(CODE_ROOT, "00_common.R"))

scripts <- c(
  "01_manuscript_analyses/01_data_preparation.R",
  "01_manuscript_analyses/02_gene_selection_figures.R",
  "01_manuscript_analyses/03_model_development.R",
  "01_manuscript_analyses/04_risk_group_enrichment.R",
  "01_manuscript_analyses/05_immune_infiltration.R",
  "01_manuscript_analyses/06_drug_sensitivity.R",
  "01_manuscript_analyses/07_mutation_analysis.R",
  "01_manuscript_analyses/08_nomogram.R",
  "01_manuscript_analyses/09_clinical_associations.R",
  "01_manuscript_analyses/10_single_cell.R"
)

for (s in scripts) {
  cat("\n==========", s, "==========\n")
  source(file.path(CODE_ROOT, s), encoding = "UTF-8")
}
