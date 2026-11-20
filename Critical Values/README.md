# Table 1: pivotal critical values

```
Rscript "Critical Values/table1_pivotal_critical_values.R"
```

computes the six rows of Table 1 with the settings stated in its notes and writes
`Results/table1_pivotal_critical_values.csv` and `Results/table1_pivotal_critical_values_rows.tex`.

* `q = 1`: exact. The Lloyd-Max quantizer of N(0,1) and the variance of the limit are computed by numerical integration (`as_scalar_reference()` in `R/asymptotic_tests.R`).
* `G = 2`, `q = 2, 3`: the optimal configurations are the antipodal pairs (Proposition 3(i)); the limit is the maximum of the Gaussian process with covariance (3.4) over 720 directions of the half circle (`q = 2`, 10^6 draws) or 3,000 directions of the sphere (`q = 3`, 4 x 10^5 draws).
* `q = 2`, `G = 3`: the equilateral triangle with circumradius 3 sqrt(3) / (2 sqrt(2 pi)) = 1.0365 and kappa = 27 / (8 pi) = 1.0743; 240 rotations, covariance in closed form up to a one-dimensional integral, 4 x 10^5 draws.

`SUPWALD_TABLE1_DRAW_SCALE=0.01` runs a quick check with 1% of the draws.
