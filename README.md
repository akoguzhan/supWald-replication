# Replication package: Post-clustering homogeneity testing (sup-Wald test)

Oğuzhan Akgün, Université Bourgogne Europe.

This folder reproduces every table and figure of the paper (main text, appendix
and supplement).

## Contents

| folder / file | content |
| --- | --- |
| `Paper/` | created by `make_paper_output.R` and `run_everything.R`: `Tables/` (table rows read by the paper) and `Figures/`. The LaTeX sources of the paper are not part of this repository; to compile the paper, place them here |
| `R/` | shared code: configuration (`00_config.R`), sup-Wald statistics and asymptotic / Monte Carlo calibration (`asymptotic_tests.R`), long-run covariance estimation shared by simulations and applications (`feasible_covariance.R`), data-generating processes, wrappers for the comparators, parallel and progress utilities |
| `Critical Values/` | Table S.1 (centering constants and pivotal critical values) |
| `Simulation/` | Section 6: one script per experiment, `run_all.R`, `make_paper_output.R` (Tables 1-2 and S.2-S.10, Figures 1, S.1 and S.2), and `Results/` |
| `Application/` | Section 7: vehicle manufacturers, Fama-French industries, OECD macroeconomic profiles; `Data/` (cached data) and `Results/` |
| `Data/External/` | the Yun-He source files. The other two comparators are R packages installed from GitHub at fixed tags: SCI-PK from `akoguzhan/PanelKmeansInference@v0.2.4`, SCI-PCR from `akoguzhan/ClusterwiseInference@v0.3.0` |
| `run_everything.R` | runs all of the above in order |

## Requirements

R (4.3 or later). Install the packages once with

```
Rscript R/install_dependencies.R
```

The same script installs the comparator packages PanelKmeansInference (tag v0.2.4) and
ClusterwiseInference (tag v0.3.0) from GitHub and checks their commits; the scripts stop if
another version is installed. The Yun-He comparator also needs the GitHub packages
`KmeansInference` and `bazar` (installed by the same script). Open `supWaldTest.Rproj`, or run the scripts
from this folder; paths are resolved with the `here` package.

## Reproducing the results

```
Rscript run_everything.R
```

or step by step:

| step | command | produces |
| --- | --- | --- |
| 1 | `Rscript "Critical Values/table1_pivotal_critical_values.R"` | Table S.1 |
| 1b | `Rscript "Critical Values/edgeworth_constants.R"` | Edgeworth constants used by the corrected asymptotic tests (Table S.1, correction constants and the row for q = 1, G = 5) |
| 2 | `Rscript Simulation/run_all.R` | `Simulation/Results/*.csv`, `*.xlsx` |
| 3 | `Rscript Simulation/make_paper_output.R` | `Paper/Tables/sim_*.tex`, `Paper/Figures/sim_*.pdf` (Tables 1-2 and S.2-S.10, Figures 1, S.1 and S.2) |
| 4 | `Rscript Application/run_all.R` | `Application/Results/` (Tables 3 and S.11-S.13, Figures S.3-S.5) |
| 5 | copy `cars_pca.pdf`, `ff_industry_beta_pca.pdf`, `oecd_macro_pca.pdf` to `Paper/Figures` (done by `run_everything.R`) | |
| 6 | optional, only with the LaTeX sources (not included): in `Paper/`, run `latexmk`. By hand: pdflatex on `main_sup_wald.tex`, then pdflatex, bibtex, pdflatex twice on `supplement_sup_wald.tex`, then the same four runs on `main_sup_wald.tex` | the paper, with the supplement appended |

Recommended order: a pilot run with `SUPWALD_MODE=pilot` (reduced replications
and reference draws, same output files), then the paper run with
`SUPWALD_MODE=paper` (the default). On Windows (PowerShell):
`$env:SUPWALD_MODE="pilot"; Rscript run_everything.R`.
`SUPWALD_MODE=quick` runs a fast smoke test of steps 2 and 4. The number of
parallel workers, replication counts and other settings can be changed with
environment variables documented in `R/00_config.R` and `Simulation/README.md`.
Long experiments write checkpoints to `Simulation/Results/checkpoints`, so an
interrupted run resumes where it stopped. All random seeds are fixed in the code.

Running times on a 2-core machine: Table S.1 a few minutes; simulations about a
day in total, most of it in experiments 07 and 10 and in the selective
comparators; applications a few hours, most of it in the Monte Carlo test with
9,999 reference samples.

## Data

* Vehicle manufacturers: `cars` data of the R package `VisCollin`, as used by Patton and Weller (2023); cached in `Application/Data/Cars`.
* Fama-French: daily 49 industry portfolios, three factors and momentum, Kenneth French Data Library; cached in `Application/Data/FamaFrench` (downloaded with `frenchdata` if missing).
* OECD: quarterly real GDP growth, monthly CPI inflation and unemployment, OECD Data Explorer (SDMX API); cached in `Application/Data/OECD_Macro`.
