# Code for the endometrial cancer glycolysis-related prognostic signature

Analysis code for the manuscript "Machine Learning-Based Identification of a
Glycolysis-Related Prognostic Signature and CENPA in Endometrial Cancer"
(TCGA-UCEC, CPTAC-UCEC and scRNA-seq datasets).

The repository contains two self-contained parts:

- `01_manuscript_analyses/` — the analyses reported in the manuscript
  (Figures 1–7 and supplementary clinical panels).
- `02_revision_analyses/` — the corrected model-development workflow and the
  additional analyses prepared for the revision.

All paths are relative to the repository root and are defined in `config.R`;

## Repository layout

```
.
├── config.R                        paths, parameters, output directories
├── 00_common.R                     shared plotting theme and helper functions
├── run_all.R                       runs the revised workflow
├── 01_manuscript_analyses/
│   ├── run_all.R
│   ├── 01_data_preparation.R       expression matrices, survival, edgeR DEGs, univariate Cox
│   ├── 02_gene_selection_figures.R Venn, heatmap, prognostic-gene boxplots
│   ├── 03_model_development.R      Mime1 117-combination model, core-feature screen
│   ├── 04_risk_group_enrichment.R  risk-group DEGs, GSEA, GO, KEGG
│   ├── 05_immune_infiltration.R    CIBERSORT fractions, group comparison, correlations
│   ├── 06_drug_sensitivity.R       oncoPredict drug sensitivity
│   ├── 07_mutation_analysis.R      MAF landscape, oncoplots, TMB
│   ├── 08_nomogram.R               nomogram and calibration
│   ├── 09_clinical_associations.R  CENPA / YY1 expression versus age, stage and OS
│   └── 10_single_cell.R            GSE179640 / GSE173682 single-cell analysis
├── 02_revision_analyses/
│   ├── run_all.R
│   ├── 01_cohort/                  01_gene_set.R, 02_cohort_split.R
│   ├── 02_model/                   03_univariate_cox.R, 04_model_development.R,
│   │                               05_internal_validation.R, README.md (model files not uploaded)
│   ├── 03_reviewer_analyses/       06_N1 ... 12_N7
│   ├── 04_external_validation/     13_C1_cptac_external.R
│   └── 05_response_figures/        14_response_figures.R
├── data/                           small input and intermediate tables (see data/README.md)
├── models/                         fitted model objects (see models/README.md)
└── outputs/                        written when scripts run (manuscript/ and revision/)
```

## Requirements and running

- R >= 4.5 (developed with R 4.5.1)
- Packages: `data.table`, `dplyr`, `tidyr`, `ggplot2`, `patchwork`, `survival`,
  `survminer`, `timeROC`, `Mime1`, `randomForestSRC`, `gbm`, `ragg`, `magick`,
  `edgeR`, `limma`, `clusterProfiler`, `org.Hs.eg.db`, `enrichplot`, `ggpubr`,
  `VennDiagram`, `ComplexHeatmap`, `circlize`, `RColorBrewer`, `rms`, `regplot`,
  `maftools`, `Seurat`, `harmony`, `oncoPredict`

Run from the repository root:

```bash
# revised workflow (cohort split -> model -> reviewer analyses -> response figures)
Rscript run_all.R

# original manuscript analyses (Figures 1-7)
Rscript 01_manuscript_analyses/run_all.R
```

## Note

##### Owing to the large size of the dataset, the raw data cannot be uploaded; all raw and intermediate data, as well as the code for reproducing this study, are available from the author upon request.
