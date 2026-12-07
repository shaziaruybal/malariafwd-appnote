## run_all.R -- regenerate every table, number and figure of the supplementary material, in order.
## Run from the repo root, after setup.R:
##
##   Rscript setup.R      # once: installs malariafwd v0.1.0 into lib/ and checks SLiM and tskit
##   Rscript run_all.R
##
## From scratch this takes about 2.5 hours on the machine in results/environment.tsv, almost all of it
## the benchmarks (04_benchmarks.R). Every script caches its runs under runs/, so a second call takes
## minutes and changes no result. Each script stops if a number it regenerates differs from the one the
## supplement prints. See README.md for which script makes which item.

steps <- c("scripts/01_table_s1.R",           # Table S1
           "scripts/02_validation.R",         # Table S2, Figure S1's numbers
           "scripts/03_representative_run.R", # Note S3.1, Figure S2, Figure S6A's numbers
           "scripts/04_benchmarks.R",         # Table S3, Figures S3-S5's numbers
           "scripts/05_calibration.R",        # Figure S6B's numbers
           "scripts/06_figures.R")            # Figures S1 and S3-S6
for (s in steps) {
  message("\n==== ", s, " ====")
  t0 <- Sys.time()
  st <- system2(file.path(R.home("bin"), "Rscript"), s)
  if (st != 0L) stop(s, " failed (exit status ", st, ")", call. = FALSE)
  message(sprintf("==== %s: %.1f min", s, as.numeric(Sys.time() - t0, units = "mins")))
}
