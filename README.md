# Prestwick Yeast Screen — Analysis Code

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.20702473.svg)](https://doi.org/10.5281/zenodo.20702473)
[![License: MIT](https://img.shields.io/badge/License--code-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![License: CC-BY 4.0](https://img.shields.io/badge/License--data-CC--BY%204.0-blue.svg)](https://creativecommons.org/licenses/by/4.0/)

## Revised analysis for PLOS ONE (PONE-D-26-39244), version 1.2.0

The folder [`revision_PLOSONE/`](revision_PLOSONE/) contains the raw OD600 recordings of all 60 plate-runs, the plate map,
all scripts of the revised analysis (00-18), the document builder and the supporting tables S1-S16 of the article
*Calibrating hit calling in 96-well kinetic growth screens: a re-analysis of a yeast drug-library screen with positional
correction and replicate-level inference* (Parras-Moltó and García-Ríos). It is identical to Zenodo version 1.2.0
(https://doi.org/10.5281/zenodo.25004050). See [`revision_PLOSONE/README.md`](revision_PLOSONE/README.md) for the order in which the
scripts are run. The folders `code/00_robust_pipeline` and `code/01_validation` hold the first analysis and are kept for reference;
the rest of this README describes that first analysis (version 1.0.0).

The first version of this repository accompanied the manuscript:

> Parras-Moltó M, García-Ríos E. *Triangulating compound effects in
> 96-well growth-curve phenotypic screens: a benchmarked,
> simulation-validated pipeline combining within-plate B-score
> correction, median-of-controls normalisation and linear mixed
> modelling*. (under review, 2026).
> doi:10.5281/zenodo.20702473.

It contains all the analysis code required to regenerate every
numerical result and every figure of the paper. Raw OD600 kinetics for all 57 plate-runs are openly deposited at Zenodo (doi:10.5281/zenodo.21506548), as raw_OD600_kinetics_57_plate_runs.zip.;
all intermediate tables are produced deterministically by running
the deposited scripts.

The reusable analysis pipeline is distributed separately as the R
package [`gcscreen`][gcscreen]
(doi:10.5281/zenodo.20702376).

[gcscreen]: https://github.com/mparmol/gcscreen

## Summary of the study

A 1,513-compound phenotypic screen of the Prestwick Chemical
Library against *Saccharomyces cerevisiae* in 96-well plates with
high-resolution OD600 kinetics over 60 hours. The contribution is
a benchmarked, simulation-validated pipeline for kinetic 96-well
screens that combines plate-level quality control, within-plate
B-score positional correction, median-of-controls normalisation,
per-plate ANOVA and a library-wide linear mixed model with plate
identity as a random effect, requiring convergence between two
inferential frameworks before calling a hit. Eighteen reproducible
core hits are reported as an applied case study.

## Repository structure

```
prestwick-yeast-screen/
├── code/
│   ├── 00_robust_pipeline/         # primary pipeline (P2.1–P2.4)
│   │   ├── P2.1_P2.2_robust_pipeline.R
│   │   ├── P2.3_mixed_model.R
│   │   ├── P2.4_kinetic_params.R
│   │   ├── P2.4_kinetic_figures.R
│   │   ├── generate_final_figures.R
│   │   └── generate_fig1_workflow.R
│   └── 01_validation/              # seven validation analyses
│       ├── 01_zprime_ssmd.R        # plate quality (Z', SSMD, RZ', CV)
│       ├── 02_benchmark_norm.R     # six normalisation strategies
│       ├── 03_monte_carlo.R        # FDR / sensitivity simulation
│       ├── 04_functional_data_analysis.R
│       ├── 05_bscore_vs_spline.R   # B-score vs thin-plate spline
│       ├── 06_auc_vs_gompertz.R    # AUC vs logistic-model k
│       └── 07_bayesian_lmm.R       # brms hierarchical model
├── data/
│   └── design/
│       └── plate_design.csv        # 96-well layout (Tr1/Tr2)
├── environment/
│   ├── README.md                   # how to regenerate the env files
│   ├── sessionInfo.txt             # R session info
│   └── packages.csv                # R packages and versions used
├── README.md                       # this file
├── LICENSE                         # MIT (code)
├── LICENSE-data                    # CC-BY 4.0 (data)
├── CITATION.cff                    # citation metadata
└── .gitignore
```

The folders `data/raw/` and `data/intermediate/` are not part of
the public repository (see the next two sections); the analysis
scripts create the intermediate folder automatically on first run.

## Raw data

Raw OD600 kinetics for all 57 plate-runs are openly deposited at Zenodo
(doi:10.5281/zenodo.21506548), as `raw_OD600_kinetics_57_plate_runs.zip`.
No raw measurement is withheld.

The archive contains 57 CSV files (`raw_OD600/plate_01_rep_1.csv` … `plate_19_rep_3.csv`)
covering plate layouts 1–19. Plates 1 and 18 **are included in the deposit** and are excluded
*a priori* by the pipeline itself, on the basis of within-plate control CV > 45%.
Column 1 is `hours` (hours since assay start); columns 2–97 are the 96 OD600 well readings.

> **File naming.** The deposited files use English names and an `hours` column, whereas the
> analysis scripts in this repository expect the original names (`placa_*.csv`) and a `horas`
> column. The archive ships **`restore_pipeline_naming.R`** for exactly this: run it from the
> folder containing `raw_OD600/` and it writes a `Placas_wd/` directory with the naming the
> scripts expect. The full original ↔ deposited correspondence is in `filename_mapping.csv`.

## Intermediate tables — regenerated by the scripts

The intermediate analytical tables (per-well AUC, per-compound
ANOVA / LMM p-values, kinetic parameters, normalisation-benchmark
numbers, Monte Carlo iterations, fPCA scores, spatial-correction
diagnostics, logistic-fit summaries, Bayesian posterior summaries,
and the S1–S9 supplementary tables) are **not deposited here**.
They are produced deterministically by running the analysis
scripts on the raw OD600 data, with fixed seeds
(`set.seed(2026)`), so every result is bit-for-bit reproducible
from the code in this repository.

## Reproducibility

### Software environment

- R version 4.5.x (see `environment/sessionInfo.txt` for the exact
  version used for the published analyses).
- All R packages, with versions, are listed in
  `environment/packages.csv`.
- The pipeline is platform-independent; it has been run on
  Windows for the original analyses and is expected to behave
  identically on macOS and Linux.

### Regenerating all figures and tables

From the repository root, with the raw data already in
`data/raw/`:

```r
# 1. Install the gcscreen package (R implementation of the pipeline)
remotes::install_github("mparmol/gcscreen")

# 2. Run the primary pipeline scripts in numerical order
source("code/00_robust_pipeline/P2.1_P2.2_robust_pipeline.R")
source("code/00_robust_pipeline/P2.3_mixed_model.R")
source("code/00_robust_pipeline/P2.4_kinetic_params.R")
source("code/00_robust_pipeline/P2.4_kinetic_figures.R")
source("code/00_robust_pipeline/generate_final_figures.R")
source("code/00_robust_pipeline/generate_fig1_workflow.R")

# 3. Run the validation scripts (independent — any order)
source("code/01_validation/01_zprime_ssmd.R")
source("code/01_validation/02_benchmark_norm.R")
source("code/01_validation/03_monte_carlo.R")
source("code/01_validation/04_functional_data_analysis.R")
source("code/01_validation/05_bscore_vs_spline.R")
source("code/01_validation/06_auc_vs_gompertz.R")
source("code/01_validation/07_bayesian_lmm.R")
```

Each script creates its outputs under `data/intermediate/`
(`primary_pipeline/` for the 00 scripts, `validation/` for the 01
scripts, with a `validation/definitive/` subfolder for the S1–S9
supplementary tables) and writes its PDF figures alongside. The
header of every script documents the exact list of files it
produces.

## Eighteen core hits

The dual-convergence pipeline surfaces eighteen reproducible core
hits (BH-FDR < 0.05 in both per-plate ANOVA and library-wide LMM,
after exclusion of Chicago sky blue 6B as a colorimetric artefact
and of Tiratricol as a borderline non-convergent compound in the
final re-run). The list includes canonical positive controls
(cycloheximide, four azole antifungals, ciclopirox, hexachlorophene,
alexidine, thimerosal, thonzonium, merbromin), known antimicrobial
repurposing candidates (amiodarone, nitroxoline, clioquinol,
dequalinium, doxorubicin) and two mechanistically unexpected
molecules (clomiphene citrate, tolcapone). See Table 3 of the
manuscript for the full ranked list. Per-compound posterior
summaries (Bayesian framework) are written to
`data/intermediate/validation/Table_bayesian_hits.txt` on a fresh
run of `code/01_validation/07_bayesian_lmm.R`.

## Citation

When using any part of this repository, please cite the manuscript
and, if you use the analysis pipeline, the `gcscreen` package. A
`CITATION.cff` file is provided for automated citation tools
(GitHub "Cite this repository" button, Zotero, Citation.js, …).

```
Parras-Moltó M, García-Ríos E. Triangulating compound effects in
96-well growth-curve phenotypic screens. doi:10.5281/zenodo.20702473
```

## Licences

- **Code** under `code/` and the `gcscreen` package: MIT licence
  (see `LICENSE`).
- **Data** (the plate layout under `data/design/` and the raw
  OD600 recordings shared on request): Creative Commons
  Attribution 4.0 International (CC-BY 4.0; see `LICENSE-data`).

## Contact

- **Marcos Parras-Moltó** — mparmol@gmail.com — ORCID
  [0000-0003-0529-627X](https://orcid.org/0000-0003-0529-627X) —
  Leitat Technological Center, Applied Microbiology and
  Biotechnologies, Barcelona, Spain.
- **Estéfani García-Ríos** — egarcia@icvv.es — ORCID
  [0000-0001-9028-055X](https://orcid.org/0000-0001-9028-055X) —
  Instituto de Ciencias de la Vid y del Vino (CSIC, Universidad
  de La Rioja, Gobierno de La Rioja), Logroño 26007, Spain.

Issues and questions welcome via the GitHub issue tracker.
