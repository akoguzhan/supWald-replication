# Empirical applications (Sections 7 and S.5)

```
Rscript Application/run_all.R
```

| script | paper | content |
| --- | --- | --- |
| `01_cars_location.R` | Table S.13, Figure S.5 | vehicle manufacturers, q = 6, unbalanced, G = 2, 3 |
| `02_ff_industries_regression.R` | Tables 3 and S.11, Figure S.3 | factor loadings of the 49 Fama-French industries, q = 4, G = 2, 3 (two-step procedure for grouped slopes; SCI-PCR comparator) |
| `04_oecd_macro_profiles.R` | Table S.12, Figure S.4 | OECD macroeconomic profiles, 29 countries, q = 3, G = 2, 3 (SCI-PK comparator) |
| `00_test_implementation.R` | – | common implementation of the tests used by the three scripts |

Common settings (`00_test_implementation.R`):

* every weighted Kmeans fit uses 100 random initializations and at most 10 Lloyd iterations; the Monte Carlo test reruns exactly this routine on each of its 9,999 Gaussian reference samples;
* long-run covariance matrices: industry portfolios and OECD profiles use the EB-AR(1) estimator of `R/feasible_covariance.R` (`fc_eb_ar1`), the estimator used in the simulations with serially correlated errors; the Monte Carlo test generates each reference sample from the fitted autoregressions and re-estimates the covariance matrices in it (`fc_ar1_reference_draw`). Vehicles: pooled within-manufacturer covariance, redrawn from its Wishart law (exact under Gaussian errors);
* industry portfolios: Pesaran CD statistic of the residuals, and a Monte Carlo test with the full 196 x 196 EWC covariance matrix of the stacked scores (cross-sectional dependence of any form; Driscoll-Kraay-type), K >= 2nq, Wishart redraws, 999 reference samples, 20 starts; switch off with `SUPWALD_FF_FULL_COV=false`;
* AS-H uses the directional evaluation set for G = 2 and the numerical evaluation set of Section S.2.3 of the supplement for G = 3;
* split-sample (Patton-Weller) test: clustering on the first half of the sample, testing on the second;
* SCI-PK (PanelKmeansInference 0.2.4): joint selective homogeneity test, 100 initializations, EWC long-run variance;
* SCI-PCR (ClusterwiseInference 0.3.0): general-covariance decomposition, unrestricted kernel (Driscoll-Kraay type) covariance of the unit-level scores (`variance_method = "full"`), Bartlett bandwidth floor(T^(1/3)).

Data are read from `Application/Data` and downloaded only if a cached file is missing.
Results (CSV, Excel workbooks with an `implementation` sheet, and figures) are written to
`Application/Results/<application>/`. `run_everything.R` copies the three PCA figures to `Paper/Figures`.
