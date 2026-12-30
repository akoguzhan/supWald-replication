# ==============================================================================
# Reproduces every number, table and figure of the paper.
#   Rscript run_everything.R
# Set SUPWALD_MODE=pilot for a reduced pilot run (default: paper).
# 1. Table S.1 (pivotal critical values) and the    Critical Values/
#    Edgeworth constants of the corrected tests
# 2. Simulations of Sections 6 and S.4             Simulation/run_all.R
# 3. Tables 1-2 and S.2-S.10, Figures 1, S.1, S.2  Simulation/make_paper_output.R
# 4. Applications of Sections 7 and S.5            Application/run_all.R
# 5. Copies the application figures to Paper/Figures.
# Results go to Critical Values/Results, Simulation/Results, Application/Results
# and Paper/{Tables,Figures}. Compile the paper afterwards
# (README.md, step 6).
# ==============================================================================
if (!requireNamespace("here", quietly = TRUE)) install.packages("here", repos = "https://cloud.r-project.org")
source(here::here("Critical Values", "table1_pivotal_critical_values.R"), local = new.env())
source(here::here("Critical Values", "edgeworth_constants.R"), local = new.env())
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
