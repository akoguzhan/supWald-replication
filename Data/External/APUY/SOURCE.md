# APUY comparator: PanelKmeansInference 0.2.2

Copied on 19 October 2026 from
`Nextcloud/Codes for Papers/EPA with Unknown Clusters/R/PanelKmeansInference`
(R sources, NAMESPACE, DESCRIPTION, README and `inst/cpp/walk.cpp`; the `man/`
pages are not needed by the wrapper and are not copied). The files are
unmodified.

The selective tests use `metric = "xi"` by default: the decomposition is taken
in the metric of the estimated long-run covariance `Xi_hat` (OS/EWC estimator,
full NP x NP, cross-sectional dependence allowed), i.e.
`u = X - Xi_hat L Sigma^{-1} L'X`, `v = Xi_hat L Sigma^{-1/2} dir`, so the
procedure allows general covariance matrices.

`R/selective_apuy.R` sources these files into a private environment and points
the package's C++ routine (`.get_cpp_walk`) to `inst/cpp/walk.cpp` here, since
`system.file()` does not resolve for sourced code. Without Rcpp or a compiler
the package falls back to its R implementation, which gives the same p-values.
