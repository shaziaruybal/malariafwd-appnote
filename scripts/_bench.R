## _bench.R -- what scripts/04_benchmarks.R (the supplement's benchmark) and extras/scripts/01_bench_extras.R
## share: the settings (and their smoke-test miniatures), the helpers that read a run's costs, SLiM
## measured through scripts/_slim_rusage.sh, a discarded warm-up run, and the IBD probe. Sourced by
## both, from the repo root; 04_benchmarks.R's header says what each part measures and how.

source("scripts/_common.R")
mfw_attach()
suppressPackageStartupMessages(library(data.table))
t_start <- Sys.time()

SMOKE <- identical(Sys.getenv("BENCH_SMOKE"), "1")
if (!SMOKE) {
  HOSTS <- c(100L, 200L, 400L, 800L); DAYS <- c(365L, 1095L, 1825L); SEEDS <- 1:3
  REF_HOSTS <- 400L; REF_DAYS <- 1825L                   # the cell parts B, C and E use
  LONG_DAYS <- 365L * c(10L, 25L, 50L); LONG_SEEDS <- 1:3
  LONG_LEVELS <- c(moderate = 0.08, low = 0.07, high = 0.10)      # BITING_RATE; run in this order
  SWEEP_RATES <- c(0.06, 0.065, 0.07, 0.075); SWEEP_DAYS <- 3650L  # how the low level was chosen
  IBD_N <- c(50L, 100L, 200L, 400L, 800L, 1600L, 3200L)
  PAR_WORKERS <- c(1L, 2L, 4L, 8L); PAR_SEEDS <- 1:8
  REP_SCALE <- list(); REP_SEEDS <- 1:10; REP_IBD_N <- 400L
  OUT <- file.path(RUNS_DIR, "04_benchmarks"); RES <- RESULTS_DIR
} else {
  HOSTS <- c(20L, 40L); DAYS <- c(60L, 120L); SEEDS <- 1:2
  REF_HOSTS <- 40L; REF_DAYS <- 120L
  LONG_DAYS <- c(180L, 240L); LONG_SEEDS <- 1:2
  LONG_LEVELS <- c(moderate = 0.08, low = 0.07, high = 0.10)
  SWEEP_RATES <- c(0.065, 0.07); SWEEP_DAYS <- 120L
  IBD_N <- c(5L, 10L)
  PAR_WORKERS <- c(1L, 2L); PAR_SEEDS <- 1:2
  REP_SCALE <- list(N_HOSTS = 40L, N_MOSQ = 80L, SIM_DAYS = 120L, N_FOUNDER_HOSTS = 10L); REP_SEEDS <- 1:2; REP_IBD_N <- 10L
  OUT <- file.path(RUNS_DIR, "04_benchmarks_smoke"); RES <- file.path(OUT, "results")
}
## the calibration setting (A2, A3, E): inst/validation/calibrate_nu.R's
CAL <- list(BITING_RATE = 0.08, N_FOUNDER_HOSTS = 20L, N_FOUNDER_LINEAGES = 10L, NU_HYPNOZOITE_BATCH = 3)
## the representative run (R): dev/make-doc-figures.R's `base`, smaller in a smoke run
REP <- utils::modifyList(list(N_HOSTS = 200L, N_MOSQ = 400L, SIM_DAYS = 1095L, BITING_RATE = 0.08,
                              N_FOUNDER_HOSTS = 40L, N_FOUNDER_LINEAGES = 10L, NU_HYPNOZOITE_BATCH = 3), REP_SCALE)
SAMPLE_SEED <- 1L                                         # which genomes parts B and R sample
EXTRAP <- c(N_HOSTS = 4000, N_MOSQ = 8000, SIM_DAYS = 3650)   # part D's extrapolation
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
dir.create(RES, recursive = TRUE, showWarnings = FALSE)

cell_name   <- function(h, d) sprintf("h%03d_d%04d", h, d)
cell_params <- function(h, d, ...) vivax_params(N_HOSTS = h, N_MOSQ = 2L * h, SIM_DAYS = d, ...)
REF <- cell_name(REF_HOSTS, REF_DAYS)
MiB <- 2^20
say <- function(...) message(format(Sys.time(), "%H:%M:%S  "), ...)
write_res <- function(x, name) {
  f <- file.path(RES, name); fwrite(x, f, sep = "\t"); say("wrote ", sub(paste0(MFW_REPO, "/"), "", f, fixed = TRUE))
  invisible(x)
}
md5 <- function(f) unname(tools::md5sum(f))
## median, min and max over seeds of each of `cols`, by `by`
over_seeds <- function(d, cols, by)
  d[, unlist(lapply(.SD, function(x) list(median = median(x), min = min(x), max = max(x))), recursive = FALSE),
    by = by, .SDcols = cols]

## One run's costs, from its own files: DONE (time, versions, the size of every file) and rusage.txt.
run_costs <- function(dir) {
  done <- mfw_read_done(dir)
  f <- done[startsWith(names(done), "file:")]
  size <- stats::setNames(as.numeric(f), sub("^file:", "", names(f)))
  ru <- mfw_rusage(file.path(dir, "rusage.txt"))
  data.table(elapsed_s = as.numeric(done[["elapsed_s"]]), slim_max_rss_bytes = ru$max_rss,
             slim_peak_footprint_bytes = ru$peak_footprint, slim_real_s = ru$real_s, slim_user_s = ru$user_s,
             slim_sys_s = ru$sys_s, slim_instructions = ru$instructions, slim_cycles = ru$cycles,
             trees_bytes = size[["plasmo.trees"]],
             state_bytes = size[["state.tsv"]], events_bytes = size[["events.tsv"]],
             run_bytes = sum(size[setdiff(names(size), "rusage.txt")]),   # the run's own files
             finished = done[["finished"]], slim_version = done[["slim_version"]],
             malariafwd_version = done[["malariafwd_version"]], model_md5 = done[["model_md5"]])
}
## Where SLiM's wall clock went: the kernel's share of its CPU time, and the share of the wall clock
## it spent off the CPU (waiting for the kernel, the disk or a core).
cpu_shares <- function(d)
  invisible(d[, `:=`(slim_sys_frac = slim_sys_s / (slim_user_s + slim_sys_s),
                     slim_offcpu_frac = 1 - (slim_user_s + slim_sys_s) / slim_real_s)][])
## What the run carried, to read its costs by: clone onsets, and patent prevalence over its second half.
run_load <- function(dir) {
  run <- load_run(dir); d <- as.integer(run$params$SIM_DAYS)
  data.table(n_clone_onsets = nrow(classify_cases(run)),
             prevalence_2nd_half = summarise_run(run, from = d %/% 2L + 1L, to = d)$prevalence_frac)
}

## ---- SLiM, measured -----------------------------------------------------------------------------
## the binary malariafwd would use: MALARIAFWD_SLIM if set, otherwise slim on the PATH
real_slim <- unname(Sys.which(Sys.getenv("MALARIAFWD_REAL_SLIM", unset = Sys.getenv("MALARIAFWD_SLIM", unset = "slim"))))
if (!nzchar(real_slim) || basename(real_slim) == "_slim_rusage.sh") stop("SLiM not found on PATH.", call. = FALSE)
Sys.setenv(MALARIAFWD_REAL_SLIM = real_slim,
           MALARIAFWD_SLIM = file.path(MFW_REPO, "scripts", "_slim_rusage.sh"))
cs <- check_setup(python = FALSE)
if (!isTRUE(cs$ok[cs$component == "SLiM"])) stop("scripts/_slim_rusage.sh does not reach SLiM.", call. = FALSE)

env_f <- file.path(OUT, "environment.tsv")      # the machine that made the runs, written once
if (!file.exists(env_f)) fwrite(rbind(mfw_machine(), mfw_software()), env_f, sep = "\t")

say("warm-up run (discarded)")
invisible(suppressMessages(run_sim(cell_params(HOSTS[1], 30L), seed = 1L, outdir = tempfile("mfw_warmup"))))

## ---- the IBD probe: one fresh R process per call, under /usr/bin/time -------------------------
## scripts/_ibd_probe.R times ibd_pairs() over n genomes of a run; n = 0 is the baseline. Each
## probe's row and rusage are kept in runs/04_benchmarks/ibd/ and reused.
ibd_dir <- file.path(OUT, "ibd")
dir.create(ibd_dir, showWarnings = FALSE)
rscript <- file.path(R.home("bin"), "Rscript")
probe_files <- function(run_dir, n) {
  key <- sprintf("%s_n%04d", basename(run_dir), n)
  c(row = file.path(ibd_dir, paste0(key, ".tsv")), rusage = file.path(ibd_dir, paste0(key, ".rusage")))
}
probe <- function(run_dir, n, keep = TRUE) {
  pf <- probe_files(run_dir, n)
  if (!keep || !all(file.exists(pf))) {
    tmp <- tempfile(c("row-", "rusage-"), tmpdir = ibd_dir)
    r <- processx::run("/usr/bin/time", c(mfw_time_flag(), "-o", tmp[2], rscript, file.path("scripts", "_ibd_probe.R"),
                                          run_dir, n, SAMPLE_SEED, tmp[1]),
                       wd = MFW_REPO, error_on_status = FALSE)
    if (r$status != 0L) { unlink(tmp); stop("IBD probe (", basename(run_dir), ", ", n, " genomes) failed:\n",
                                            r$stdout, r$stderr, call. = FALSE) }
    if (!keep) { unlink(tmp); return(invisible(NULL)) }
    file.rename(tmp, pf)
  }
  ru <- mfw_rusage(pf[["rusage"]])
  cbind(fread(pf[["row"]]), process_max_rss_bytes = ru$max_rss, process_peak_footprint_bytes = ru$peak_footprint)
}
