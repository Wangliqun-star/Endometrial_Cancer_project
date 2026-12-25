# ------------------------------------------------------------------------------
# Run the revised workflow (model reconstruction, reviewer-response analyses and
# response-letter figures) in order.
#
# Run from the repository root:
#   Rscript run_all.R
#
# To regenerate the original manuscript panels as well, run:
#   Rscript 01_manuscript_analyses/run_all.R
# ------------------------------------------------------------------------------

if (!exists("PROJECT_ROOT")) {
  if (!file.exists("config.R")) stop("Run scripts from the repository root.")
  source("config.R")
}
source(file.path(CODE_ROOT, "00_common.R"))

source(file.path(CODE_ROOT, "02_revision_analyses/run_all.R"), encoding = "UTF-8")
