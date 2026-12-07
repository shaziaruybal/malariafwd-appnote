## 05_calibration.R -- the calibration of nu (the package's calibrate_nu.R), for the relapse fractions
## with and without masked relapses that Figure S6B plots (Supplementary Note S3.4).
##
##   Rscript scripts/05_calibration.R           # about 6 min with 4 workers (MFW_WORKERS); a second call reads the cache
##
## Runs the installed v0.1.0's system.file("validation", "calibrate_nu.R") unchanged, in its own R
## process: each nu in 2-12 runs 400 hosts and 800 mosquitoes for 5 years at BITING_RATE 0.08, with
## 20 founder hosts carrying 10 lineages, for seeds 1-3 (30 runs); the first 2 years are burn-in.
## It must pass its own check (the shipped nu = 3 inside all four targets). Figure S6B reads its
## nu = 3 runs: the relapse fraction of acquisitions counting every relapse, and with the masked
## relapses (into a patent clone of their own lineage) left out of numerator and denominator.
##
## Writes results/calibrate_nu.tsv (each nu: means over the seeds), results/calibrate_nu_runs.tsv
## (each run) and results/calibrate_nu_targets.tsv, as calibrate_nu.R writes them.
## Caches: the runs and tables under runs/05_calibration/ (calibrate_nu.R empties its directory when
## it starts, so the cache is the whole directory: delete it to rerun).

source("scripts/_common.R")
mfw_attach()
suppressPackageStartupMessages(library(data.table))
OUT <- file.path(RUNS_DIR, "05_calibration")
CAL <- file.path(OUT, "calibrate")                     # calibrate_nu.R's MALARIAFWD_CALIBRATE_OUT
LOG <- file.path(OUT, "calibrate_nu.log")
WORKERS <- as.integer(Sys.getenv("MFW_WORKERS", "4"))
TABLES <- c("calibrate_nu.tsv", "calibrate_nu_runs.tsv", "calibrate_nu_targets.tsv")
model_md5 <- unname(tools::md5sum(slim_model()))

done <- file.path(OUT, "DONE")
if (!file.exists(done) || readLines(done)[1] != model_md5 || !all(file.exists(file.path(CAL, TABLES)))) {
  if (WORKERS > 1L) mfw_check_workers(WORKERS)
  dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
  message(format(Sys.time(), "%H:%M:%S  "), "running calibrate_nu.R with ", WORKERS, " worker(s)")
  code <- 'source("scripts/_common.R"); mfw_attach(); source(system.file("validation", "calibrate_nu.R", package = "malariafwd", lib.loc = MFW_LIB))'
  st <- system2(file.path(R.home("bin"), "Rscript"), c("-e", shQuote(code)), stdout = LOG, stderr = LOG,
                env = c(paste0("MALARIAFWD_CALIBRATE_OUT=", CAL), paste0("MALARIAFWD_WORKERS=", WORKERS)))
  if (st != 0L) stop("calibrate_nu.R exited with status ", st, "; see ", LOG, call. = FALSE)
  writeLines(c(model_md5, format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")), done)
} else message("calibrate_nu.R: from ", sub(paste0(MFW_REPO, "/"), "", CAL, fixed = TRUE))
if (!any(grepl("[0-9]+ passed, 0 failed", readLines(LOG)))) stop("calibrate_nu.R did not pass; see ", LOG, call. = FALSE)
for (t in TABLES) file.copy(file.path(CAL, t), file.path(RESULTS_DIR, t), overwrite = TRUE)
message("wrote results/", paste(TABLES, collapse = ", results/"))

## the figures S3.4 and Figure S6B quote (63% and 37%), and the model description's section 13 row
m <- fread(file.path(RESULTS_DIR, "calibrate_nu.tsv"))[nu == 3]
runs <- fread(file.path(RESULTS_DIR, "calibrate_nu_runs.tsv"))[nu == 3]
if (round(m$relapse_frac, 2) != 0.63 || round(m$relapse_frac_unmasked, 2) != 0.37)
  stop(sprintf("nu = 3 gives relapse fractions %.3f and %.3f, not the 0.63 and 0.37 quoted",
               m$relapse_frac, m$relapse_frac_unmasked), call. = FALSE)
print(m[, .(nu, prevalence, relapses_per_py, relapses_per_py_unmasked, molfob_per_py, molfob_per_py_unmasked,
            moi_median, relapse_frac, relapse_frac_unmasked, eir_per_py, in_all, in_all_unmasked)])
print(runs[, .(seed, relapse_frac, relapse_frac_unmasked, masked_share)])
