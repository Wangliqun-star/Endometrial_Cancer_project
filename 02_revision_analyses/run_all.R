

if (!exists("PROJECT_ROOT")) source("config.R")
source(file.path(CODE_ROOT, "00_common.R"))

scripts <- c(
  "02_revision_analyses/01_cohort/01_gene_set.R",
  "02_revision_analyses/01_cohort/02_cohort_split.R",
  "02_revision_analyses/02_model/03_univariate_cox.R",
  "02_revision_analyses/02_model/04_model_development.R",
  "02_revision_analyses/02_model/05_internal_validation.R",
  "02_revision_analyses/03_reviewer_analyses/06_N1_multivariable_cox.R",
  "02_revision_analyses/03_reviewer_analyses/07_N2_signature_cox.R",
  "02_revision_analyses/03_reviewer_analyses/08_N3_cutoff_sensitivity.R",
  "02_revision_analyses/03_reviewer_analyses/09_N4_rescreen.R",
  "02_revision_analyses/03_reviewer_analyses/10_N5_multiple_testing.R",
  "02_revision_analyses/03_reviewer_analyses/11_N6_glycolysis_proliferation.R",
  "02_revision_analyses/03_reviewer_analyses/12_N7_CENPA.R",
  "02_revision_analyses/04_external_validation/13_C1_cptac_external.R",
  "02_revision_analyses/05_response_figures/14_response_figures.R"
)

for (s in scripts) {
  cat("\n==========", s, "==========\n")
  source(file.path(CODE_ROOT, s), encoding = "UTF-8")
}

writeLines(capture.output(sessionInfo()), file.path(OUT_ROOT, "sessionInfo.txt"))
cat("\nPipeline finished.\n")
