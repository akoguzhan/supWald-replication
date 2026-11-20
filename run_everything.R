# ==============================================================================
# Reproduces every number, table and figure of the paper.
#   Rscript run_everything.R
# 1. Table 1 (pivotal critical values)            Critical Values/
# 2. Simulations of Section 6                      Simulation/run_all.R
# 3. Tables 2-8 and Figures 1-3 of Section 6       Simulation/make_paper_output.R
# 4. Empirical applications of Section 7           Application/run_all.R
# 5. Copies the application figures to Paper/Figures.
# Results go to Critical Values/Results, Simulation/Results, Application/Results
# and Paper/{Tables,Figures}. Compile Paper/main_sup_wald.tex afterwards.
# ==============================================================================
if (!requireNamespace("here", quietly = TRUE)) install.packages("here", repos = "https://cloud.r-project.org")
source(here::here("Critical Values", "table1_pivotal_critical_values.R"), local = new.env())
source(here::here("Simulation", "run_all.R"), local = new.env())
source(here::here("Simulation", "make_paper_output.R"), local = new.env())
source(here::here("Application", "run_all.R"), local = new.env())

app_figures <- c(
  file.path("Cars", "cars_pca.pdf"),
  file.path("FF_Industries", "ff_industry_beta_pca.pdf"),
  file.path("OECD_Macro", "oecd_macro_pca.pdf")
)
dir.create(here::here("Paper", "Figures"), recursive = TRUE, showWarnings = FALSE)
for (f in app_figures) {
  file.copy(here::here("Application", "Results", f), here::here("Paper", "Figures", basename(f)), overwrite = TRUE)
}
message("Done. Compile Paper/main_sup_wald.tex (pdflatex, bibtex, pdflatex x2).")
