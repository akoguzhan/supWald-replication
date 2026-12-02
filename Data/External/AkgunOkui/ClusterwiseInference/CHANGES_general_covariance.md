# ClusterwiseInference: general-covariance version

`original/` is an unmodified copy of `ClusterwiseInference/R` from
`Nextcloud/Codes for Papers/Homogeneity Testing for GFE/Functions` (copied
19 October 2026). `R/` is the version used by this project. It implements
Option A of R. Okui's memo "Should We Restate the Theory for a General
Covariance Matrix?" for the PCR, TSK and GFE procedures. Every change is marked
`GENERAL-COVARIANCE CHANGE` in the source.

## What changed

**Before.** The perturbation direction was the homoskedastic one,
`v = X_gamma (X_gamma'X_gamma)^{-1} R' A^{-1} (R Sigma_hat R')^{1/2} j` for PCR
(and its TSK analogue). The DK / independent variance estimators entered only
through `R Sigma_hat R'`. For a dependence-robust `Sigma_hat`, `eta` and the
nuisance `w` were therefore not independent, even in the Gaussian model with
known covariance (memo, Section 2.3). This answers the memo's check (1): the old
code used the homoskedastic `P_0`, rescaled by `Omega_D` alone.

**Now.** With `Lambda = Var(S)`, `S = (X_i'y_i)_i` for PCR, and
`Upsilon = Var(beta_hat)` for TSK, the decomposition is the one in Theorem 1'
of the memo:

```
eta      = C S - r,                C = R A,  theta_hat = A S
Omega    = C Lambda C'             (= R Sigma_hat R')
v        = Lambda C' Omega^{-1/2} dir(Omega^{-1/2} eta)
U_Lambda = S - Lambda C' Omega^{-1} eta = S - sqrt(W) v,   W = eta' Omega^{-1} eta
```

For GFE, `S = y` itself, because the assignment step depends on `y_i` through
the group-time effects and not only through `X_i'y_i`. Then `Lambda = Var(y | X)`
is NT x NT, `C = R_full (Z'Z)^{-1} Z'`, and only `M = Lambda C'` is needed. GFE
already perturbs `y`, so no lift is required. `Lambda` is estimated by the
Bartlett-tapered sample autocovariances of the GFE residuals,
`Lambda_hat[(i,t),(j,s)] = (1 - |t-s|/(L+1)) Gamma_hat_ij(t-s)`, for `j` in the
dependence set of `i`: `i` alone with `L = 0` (`independent`), the selected group
of `i` (`cluster`), or all units (`full`). The taper makes `Lambda_hat` positive
semidefinite, and it is never formed. Unlike PCR and TSK, the GFE statistic in
`"general"` mode uses `Sigma_hat = A_s Lambda_hat A_s'` (`cw_gfe_sigma_from_lambda()`),
so that the statistic, the naive test and the decomposition rest on one
covariance estimate. The score-based Driscoll-Kraay estimate is kept as
`Sigma_hat_score`. The two estimate the same matrix when the errors are
independent of the regressors.

PCR clusters on `y`. The clustering depends on `y` only through `S`, because
`y_i'y_i` cancels in every assignment comparison. The S-space path is lifted to
`y(phi) = y + bdiag_i{X_i (X_i'X_i)^{-1}} (S(phi) - S)`, which satisfies
`X_i'y_i(phi) = S_i(phi)` for every unit, so the existing truncation-set code is
used unchanged.

| file | change |
| --- | --- |
| `variance.R` | `cw_lrv_for_linear_score()` also returns `LRV_score`, the NK x NK long-run covariance of the unit scores `X_it e_it`. It is block diagonal by unit (`independent`), block diagonal by selected cluster (`cluster`), or full (`full`). `LRV`, and hence `Sigma_hat` and the Wald statistic, are computed exactly as before. `estimate_group_variance_pcr_dk()` returns `Lambda_hat = T * LRV_score`. `estimate_group_variance_tsk_dk()` returns `Upsilon_hat = Qbar^{-1} LRV_score Qbar^{-1} / T`. New `cw_pcr_ols_Lambda()` gives the `Lambda` implied by `variance_method = "ols"`. |
| `decomposition.R` | `compute_phi_decomposition_pcr(..., Lambda_hat = NULL)` and `compute_phi_decomposition_tsk(..., Upsilon_hat = NULL)` use the general construction when the matrix is supplied, and the original code otherwise. New helpers: `cw_general_direction()`, `cw_lift_S_to_y()`, `cw_rel_discrepancy()`. The output records `metric` and `Omega_discrepancy`, the relative gap between `C Lambda C'` and `R Sigma_hat R'`. |
| `pcr_test.R`, `tsk_test.R` | New argument `decomposition = c("general", "homoskedastic")`, default `"general"`. The output records `decomposition_metric`. |
| `variance.R` (GFE) | New `estimate_error_covariance_gfe()` (residual autocovariances by dependence block) and `cw_gfe_Lambda_times()` (returns `Lambda_hat %*% B`). |
| `decomposition.R` (GFE) | `compute_phi_decomposition_gfe_exact(..., Lambda_times = NULL)` uses the general construction when supplied. New `cw_gfe_sigma_from_lambda()`. |
| `gfe_test.R` | New argument `decomposition = c("general", "homoskedastic")`, default `"general"`. For `variance_method` `cluster`, `independent`, `full`, `dk` and `dk_full`, `Lambda_hat` comes from `estimate_error_covariance_gfe()` with the same dependence and bandwidth. For `ols`, `Lambda_hat = sigma2_hat I`, which reproduces the original test. Returns `Sigma_hat_score` and `decomposition_metric`. |
| `confidence_sets.R` | `cw_selective_test_given_fit()` passes `Lambda_hat` / `Upsilon_hat` / `Lambda_times` through. |

## Coverage

* **PCR:** `variance_method` `cluster`, `independent`, `full`, `dk`, `dk_full`
  and `ols` use the general decomposition. `dk_old` keeps the original one,
  because it provides no `Lambda`.
* **TSK:** `cluster`, `independent`, `full`, `dk` and `dk_full` use the general
  decomposition. `mg` keeps the original one.
* **GFE:** `cluster`, `independent`, `full`, `dk`, `dk_full` and `ols` use the
  general decomposition. `dk_old` keeps the original one.

With `variance_method = "cluster"`, `Lambda_hat` is block diagonal by the
*selected* clusters, so it depends on the selection. Theorem 1' takes `Lambda`
as given, and the memo (Section 2.4, item 1) states the asymptotics for a
partition-free `Lambda_hat`. `independent` and `full` are partition-free.

## Checks (algebra only, no simulations)

`check_general_covariance.R` (run from the project root) uses one simulated
panel (N = 24, T = 40, K = 2, heteroskedastic errors):

* With `Lambda = sigma^2 X'X` (PCR) and `Upsilon = sigma^2 I_N (x) Sigma_metric^{-1}`
  (TSK), the new `v` and `w` equal the original ones to 1e-15 (memo,
  Proposition 3(a)-(b)).
* For `independent`, `cluster` and `full`, `C Lambda_hat C'` equals
  `R Sigma_hat R'` to 1e-15, and the statistic is unchanged.
* `C Lambda - C Lambda C' Omega^{-1} C Lambda = 0` to 1e-16, i.e. `eta` is
  independent of `U_Lambda`.
* The lift satisfies `X_i'v_y,i = v_S,i` to 1e-15, and `w + sqrt(W) v = y`.
* GFE (N = 12, T = 15, AR(1) heteroskedastic errors):
  - With `ols`, the general and original tests give the same `v`, statistic and
    p-value to 1e-15.
  - For `independent`, `cluster` and `full`, `cw_gfe_Lambda_times()` matches an
    explicitly built `Lambda_hat` to 1e-15. That matrix is symmetric and
    positive semidefinite, `eta` is uncorrelated with `U_Lambda`, and
    `w + sqrt(W) v = y`.

The memo's item (5) (Lemma B.4 at a general `Lambda_0`) is a proof step and is
not addressed by the code.

## Confidence sets for one linear restriction (`confidence_sets.R`)

`cw_hybrid_ci(estimator, Y, X, G, R, r0, fitted, Sigma_hat, ...)` returns:

* `method = "hybrid"` (default): McCloskey's (2024) hybrid set with error
  `gamma(theta) = gamma_bar * min(1, |theta - r0| / delta)`. The defaults are
  `gamma_bar = alpha/10` and `delta = z_{1-alpha/2} * se`, with a Scheffe
  projection over all partitions (`df_proj` = NK for PCR and TSK, NT for GFE).
  - At `theta = r0` the test is the paper's selective test, so `r0` is excluded
    iff the reported selective p-value is <= alpha.
  - Coverage is >= 1 - alpha at every `theta`.
  - Length is <= `2 delta + 2 kappa_{gamma_bar} se`, so expected length is
    finite.
  - A sharper sup-over-partitions critical value can be passed as
    `projection_quantile = function(gamma)`.
* `method = "selective"`: the selective set by full test inversion, i.e. the
  valid counterpart of `cw_selective_ci_fixed_trunc()`, which is kept unchanged.

`cw_ci_sets()` returns both sets from one computation. `cw_ci_sets_from_test(estimator, res, Y, X, G, R, rvec)`
reuses the output of `perform_*_test()`: the fit, the decomposition, the `+v`
truncation set and the p-value. Only the `-v` half-line is then added, and the
truncated chi_1 tails are evaluated in closed form. At N = 120 and T = 20 or 50,
both sets together take 0.06-0.2 s per estimator, against 0.1-0.7 s for one
selective test. `cw_ci_set_contains()` treats a removed `r0` correctly.

Both methods use the truncation set of the whole line through `y` (both
half-lines, `v` and `-v`). Its restriction to the half-line at
`r0` reproduces the p-value of `cw_selective_test_given_fit()` exactly. The set
is returned as a union of intervals; when the selective test rejects at `r0`,
the point `r0` is removed from it. `check_hybrid_ci.R` runs one example per
estimator: PCR, TSK and GFE all give the same p-value at `r0` and agree with it.
