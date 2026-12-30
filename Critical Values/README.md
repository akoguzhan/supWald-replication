# Table S.1: pivotal critical values

```
Rscript "Critical Values/table1_pivotal_critical_values.R"
```

computes six of the seven rows of Table S.1 (the row `(q, G) = (1, 5)` and the correction constants come from `edgeworth_constants.R`) with the settings stated in its notes and writes
`Results/table1_pivotal_critical_values.csv` and `Results/table1_pivotal_critical_values_rows.tex`.

* `q = 1`: exact. The Lloyd-Max quantizer of N(0,1) and the variance of the limit are computed by numerical integration (`as_scalar_reference()` in `R/asymptotic_tests.R`).
* `G = 2`, `q = 2, 3`: the optimal configurations are the antipodal pairs (Proposition 4(i)); the limit is the maximum of the Gaussian process with covariance (23) over 720 directions of the half circle (`q = 2`, 10^6 draws) or 3,000 directions of the sphere (`q = 3`, 4 x 10^5 draws).
* `q = 2`, `G = 3`: the equilateral triangle with circumradius 3 sqrt(3) / (2 sqrt(2 pi)) = 1.0365 and kappa = 27 / (8 pi) = 1.0743; 240 rotations, covariance in closed form up to a one-dimensional integral, 4 x 10^5 draws.

`SUPWALD_TABLE1_DRAW_SCALE=0.01` runs a quick check with 1% of the draws.

# Edgeworth constants

```
Rscript "Critical Values/edgeworth_constants.R"
```

estimates the second-order constants b_{q,G}(alpha) of the corrected critical
values c(alpha) + b(alpha) / sqrt(n) for (q, G) in {(1,2), (1,3), (1,4), (1,5),
(2,2), (2,3)} and alpha in {0.01, ..., 0.20}. For each n in {30, 60, 120, 240,
480} it simulates the centred statistic under the Gaussian null with identity
covariance and regresses sqrt(n) (q_n(1 - alpha) - c(1 - alpha)) on a constant
over n >= 60. Output: `Results/edgeworth_constants.csv` (used by `R/edgeworth.R`)
and `Results/edgeworth_constants_by_n.csv`. Replications per n: 20,000
(`paper`), 5,000 (`pilot`), 1,000 (`quick`); override with `SUPWALD_EW_REPS`.
