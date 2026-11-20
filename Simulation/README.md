# Simulation design for the sup-Wald paper

The scripts follow Section 6 of the paper. The asymptotic test is the main
procedure; the Monte Carlo (MC) test is run in the focused comparisons and in
two dedicated MC experiments. Every MC p-value is a genuine MC test: each
replication draws its own B Gaussian reference samples and reruns the same
clustering routine (same starts, iteration cap and Kmeans seed) on each.

| script | paper | content |
| --- | --- | --- |
| `00_dgp_sanity_check.R` | – | covariance construction checks |
| `01_location_baseline.R` | Fig. 1 | AS-P, split and oracle size and local power by n, q = G = 2, n in {30,...,240}, d in {0,...,5}; with naive, split, oracle |
| `02_location_robustness.R` | Table 6 | AS-P with true vs pooled covariance under Gaussian, t5, chi2(4) errors; directional AS-H with known common-shape and heterogeneous-shape arrays |
| `03_location_number_groups.R` | Table 7 | AS-P for q = 1, G = 2,...,5 (exact 1-d Kmeans by dynamic programming) |
| `04_regression_static_grouped.R` | Table 8, Fig. 3 | static grouped-slope model, n = 64, T = 256: AS-P, MC (B = 199, exact with estimated sigma^2), split, SCI-PCR, naive, oracle |
| `07_location_comparators.R` | Table 2, Fig. 2 | focused location comparison, n = 60, T = 100: AS-P, MC (B = 199), split, Yun-He, SCI-PK (APUY), naive, oracle |
| `08_location_mc_finite_sample.R` | Table 3 | AS-P vs MC (B = 999) under the spherical Gaussian null, n in {15,30,60,120} |
| `09_location_rate_condition.R` | Table 5 | Bernoulli(0.1) innovations on the paths T ~ sqrt(n), T = n, T = n^2 |
| `10_location_mc_small_B.R` | Table 4 | MC test with B in {19,29,39,99}: spherical (10 starts / single start), heterogeneous known covariances, feasible chi2(4) with estimated covariance; power for B in {19,39,99,499} |
| `make_paper_output.R` | Tables 2-8, Figs. 1-3 | writes the table rows (`Tables/sim_*.tex`) and the figures (`Figures/sim_location_power_by_n.pdf`, `sim_location_power.pdf`, `sim_regression_power.pdf`: power and accuracy of the estimated partition) to `SUPWALD_PAPER_DIR` (default `Paper/`) |

## Comparator code

* SCI-PK (APUY): R package PanelKmeansInference 0.2.4, installed from
  `akoguzhan/PanelKmeansInference@v0.2.4` (joint selective homogeneity test,
  decomposition in the metric of the estimated long-run covariance; Rcpp is
  used for the truncation-set walk if available).
* SCI-PCR (Akgun-Okui): R package ClusterwiseInference 0.3.0, installed from
  `akoguzhan/ClusterwiseInference@v0.3.0` (general-covariance decomposition).
* Yun-He: `Data/External/YunHe` (needs `KmeansInference` and `bazar` from GitHub).

A comparator whose code cannot be loaded is reported as NA with a warning; the
run continues.

## Running

```
Rscript Simulation/run_all.R           # all paper experiments (SUPWALD_MODE=paper)
Rscript Simulation/make_paper_output.R # tables and figures for Section 6
```

The output goes to `Paper/Tables` and `Paper/Figures`, which `Paper/main_sup_wald.tex`
reads. The paper shows a placeholder for any table or figure whose file does not
exist yet, so it compiles at every stage.

`SUPWALD_MODE=quick` gives a smoke test. Replication counts can be overridden
with `SUPWALD_AS_MAIN_REPS`, `SUPWALD_AS_POWER_REPS`, `SUPWALD_AS_ROBUST_REPS`,
`SUPWALD_AS_RATE_REPS`, `SUPWALD_AS_GENERAL_G_REPS`, `SUPWALD_COMPARATOR_REPS`,
`SUPWALD_TARGET_MC_REPS`, `SUPWALD_TARGET_MC_DRAWS`, `SUPWALD_SMALL_B_REPS`,
`SUPWALD_SMALL_B_POWER_REPS`; Kmeans and MC settings of the focused comparisons
with `SUPWALD_COMPARISON_NSTART` and `SUPWALD_COMPARISON_MC_DRAWS`. Individual
experiments are switched off with `SUPWALD_RUN_COMPARATORS=false`,
`SUPWALD_RUN_TARGETED_MC=false`, `SUPWALD_RUN_SMALL_B=false`, and
`SUPWALD_RUN_YUN_HE=false`.

The long experiments (04, 07, 08, 10) write checkpoints to
`Results/checkpoints`, so an interrupted run resumes where it stopped.

Experiments 07 and 10 account for most of the running time; on a 2-core Linux
machine each takes on the order of an hour.
