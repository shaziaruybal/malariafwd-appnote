## DRAFT for the next malariafwd release (calibrate_nu.R measured once the epidemic has settled).
## Not part of the paper repo's pipeline: smoke-tested here, never run in full. Paths assume the paper repo.
##
## calibrate_nu_settled.R -- nu against the four calibration targets, measured once the epidemic has
## settled (see extras/README.md, "Calibration window"; MODEL_DESCRIPTION section 13).
##
## inst/validation/calibrate_nu.R runs each nu for 5 years and measures years 3-5. At its setting the
## epidemic is still rising then. In 04_benchmarks.R's long runs at nu = 3 (part A3, the moderate level)
## prevalence levels off only in years 6-9, and against years 11-25 of the same seeds, years 3-5 give
## 2.44 rather than 3.57 relapses per person-year and 2.95 rather than 5.73 molFOB (medians over
## seeds 1-3); the relapse fraction and the median MOI do not move. So this script runs
## calibrate_nu.R's setting for 20 years and measures the targets in two windows of each run:
##   years 3-5    calibrate_nu.R's window. A seed's early years do not depend on SIM_DAYS (in
##                04_benchmarks.R, 10- and 50-year runs agree year by year), so these must reproduce the
##                table in MODEL_DESCRIPTION section 13; the script checks that they do.
##   years 11-20  the settled epidemic: the numbers the paper reports.
## That the epidemic has settled by year 11 is checked, not assumed: for each nu, prevalence,
## relapses per person-year and molFOB in years 11-15 against years 16-20, seed by seed. A measure
## whose seeds all move the same way by more than 10% is flagged as drifting.
##
## The setting is calibrate_nu.R's: 400 hosts, 800 mosquitoes, BITING_RATE 0.08, 20 founder hosts
## carrying 10 lineages, the other parameters at their defaults; nu = 2, 2.5, 3, 3.5, 4, 4.5, 5, 6,
## 8, 12; seeds 1-3. The targets are read both ways: every relapse counted, and
## masked relapses (into a patent clone of their own lineage) left out. As in calibrate_nu.R, a run
## that dies out counts with no infection after its extinction, and the median MOI and the relapse
## fraction, which need cases, come from the runs that have them.
##
## Statistics: median and range over seeds. Inside the targets is judged on the mean over seeds,
## calibrate_nu.R's rule (so that years 3-5 can be checked against section 13), and on each seed.
##
## Runs go to runs/extras/calibration_settled/, 4 at a time (a seed's output does not depend on the worker count:
## extras/scripts/01_bench_extras.R part E). run_grid() skips the runs it holds, so a second call only re-summarises.
## Writes results/calibration_*.tsv:
##   calibration_runs.tsv        each run in each window (the two above and the settled one's halves)
##   calibration_summary.tsv     each nu in each window: mean, median, min and max over seeds, verdicts
##   calibration_settled.tsv     each nu: years 11-15 against years 16-20
##   calibration_prevalence.tsv  each run's prevalence by year
##   calibration_section13.tsv   years 3-5 against MODEL_DESCRIPTION section 13's table
##   calibration_targets.tsv, calibration_environment.tsv
##
## CAL_SMOKE=1 runs nu 3 and 12, seed 1, for 400 days, into runs/extras/calibration_settled_smoke/, to check the
## script end to end in a minute.

source("scripts/_common.R")
mfw_attach()
suppressPackageStartupMessages(library(data.table))
t_start <- Sys.time()

SMOKE <- identical(Sys.getenv("CAL_SMOKE"), "1")
if (!SMOKE) {
  NU <- c(2, 2.5, 3, 3.5, 4, 4.5, 5, 6, 8, 12); SEEDS <- 1:3   # calibrate_nu.R's
  SIM_DAYS <- 7300L; WORKERS <- 4L                              # 20 years; the M5's 4 performance cores
  EARLY <- c(731L, 1825L); SETTLED <- c(3651L, 7300L)           # first and last day, both included
  OUT <- file.path(RUNS_DIR, "extras", "calibration_settled"); RES <- RESULTS_DIR
} else {
  NU <- c(3, 12); SEEDS <- 1L; SIM_DAYS <- 400L; WORKERS <- 2L
  EARLY <- c(101L, 200L); SETTLED <- c(201L, 400L)
  OUT <- file.path(RUNS_DIR, "extras", "calibration_settled_smoke"); RES <- file.path(OUT, "results")
}
DRIFT_TOL <- 0.10                    # a move between the settled window's halves that counts as drift
## the calibration targets, as calibrate_nu.R and MODEL_DESCRIPTION section 13 give them
TARGETS <- data.table(metric = c("relapses_per_py", "molfob_per_py", "moi_median", "relapse_frac"),
                      label = c("relapses per person-year", "molFOB", "median MOI", "relapse fraction"),
                      lo = c(0.4, 1, 1, 0.45), hi = c(4.5, 15, 2, 0.9))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
dir.create(RES, recursive = TRUE, showWarnings = FALSE)

say <- function(...) message(format(Sys.time(), "%H:%M:%S  "), ...)
write_res <- function(x, name) {
  f <- file.path(RES, name); fwrite(x, f, sep = "\t"); say("wrote ", sub(paste0(MFW_REPO, "/"), "", f, fixed = TRUE))
  invisible(x)
}
## a window's name: "years a-b" when it is whole years, otherwise "days a-b"
win_name <- function(w) if (w[1] %% 365L == 1L && w[2] %% 365L == 0L)
  sprintf("years %d-%d", w[1] %/% 365L + 1L, w[2] %/% 365L) else sprintf("days %d-%d", w[1], w[2])
half <- SETTLED[1] - 1L + (SETTLED[2] - SETTLED[1] + 1L) %/% 2L
WINDOWS <- list(EARLY, SETTLED, c(SETTLED[1], half), c(half + 1L, SETTLED[2]))
names(WINDOWS) <- vapply(WINDOWS, win_name, "")
W_EARLY <- names(WINDOWS)[1]; W_SETTLED <- names(WINDOWS)[2]; W_H1 <- names(WINDOWS)[3]; W_H2 <- names(WINDOWS)[4]

## ---- the runs ----------------------------------------------------------------------------------
sets <- stats::setNames(lapply(NU, function(nu)
  vivax_params(N_HOSTS = 400L, N_MOSQ = 800L, SIM_DAYS = SIM_DAYS, BITING_RATE = 0.08,
               N_FOUNDER_HOSTS = 20L, N_FOUNDER_LINEAGES = 10L, NU_HYPNOZOITE_BATCH = nu)), paste0("nu", NU))
env_f <- file.path(OUT, "environment.tsv")      # the machine that made the runs, written once
if (!file.exists(env_f)) fwrite(rbind(mfw_machine(), mfw_software()), env_f, sep = "\t")
mfw_check_workers(WORKERS)
say("runs: nu ", paste(NU, collapse = ", "), " x seeds ", paste(range(SEEDS), collapse = "-"), ", ",
    SIM_DAYS, " days, ", WORKERS, " at a time")
g <- run_grid(sets, seeds = SEEDS, outdir_base = OUT, workers = WORKERS)
if (!all(g$ok)) stop("runs failed:\n", paste(g$set[!g$ok], g$error[!g$ok], collapse = "\n"), call. = FALSE)
g[, `:=`(nu = NU[match(set, names(sets))],
         elapsed_s = vapply(outdir, function(d) as.numeric(mfw_read_done(d)[["elapsed_s"]]), 0))]
if (any(g$never_started)) stop("runs that never started: ", paste(g$outdir[g$never_started], collapse = ", "), call. = FALSE)

## ---- each run in each window -------------------------------------------------------------------
VALS <- c("prevalence", "relapses_per_py", "relapses_per_py_unmasked", "molfob_per_py", "molfob_per_py_unmasked",
          "moi_median", "relapse_frac", "relapse_frac_unmasked", "masked_share", "eir_per_py")
## calibrate_nu.R's measures of one window (both readings unless `unmasked = FALSE`)
measure <- function(run, w, unmasked = TRUE) {
  a <- summarise_run(run, from = w[1], to = w[2])
  u <- if (unmasked) summarise_run(run, from = w[1], to = w[2], exclude_masked = TRUE)
  um <- function(col) if (unmasked) u[[col]] else NA_real_
  data.table(prevalence = a$prevalence_frac,
             relapses_per_py = a$relapses_per_py_at_risk, relapses_per_py_unmasked = um("relapses_per_py_at_risk"),
             molfob_per_py = a$molfob_clones_per_py, molfob_per_py_unmasked = um("molfob_clones_per_py"),
             moi_median = a$coi_median,
             relapse_frac = a$relapse_frac_acquisitions, relapse_frac_unmasked = um("relapse_frac_acquisitions"),
             masked_share = if (a$n_relapse > 0) a$n_relapse_masked / a$n_relapse else NA_real_,
             eir_per_py = a$eir_per_py)
}
say("summarising ", nrow(g), " runs in windows ", paste(names(WINDOWS), collapse = ", "))
per_run <- rbindlist(lapply(seq_len(nrow(g)), function(i) {
  run <- load_run(g$outdir[i])
  rbindlist(lapply(names(WINDOWS), function(w)
    cbind(g[i, .(nu, seed, extinct_tick, elapsed_s)], window = w,
          measure(run, WINDOWS[[w]], unmasked = w %in% c(W_EARLY, W_SETTLED)))))
}))
write_res(per_run, "calibration_runs.tsv")
write_res(rbindlist(lapply(seq_len(nrow(g)), function(i) cbind(g[i, .(nu, seed)], mfw_yearly_prevalence(g$outdir[i])))),
          "calibration_prevalence.tsv")
write_res(TARGETS, "calibration_targets.tsv")
invisible(file.copy(env_f, file.path(RES, "calibration_environment.tsv"), overwrite = TRUE))

## ---- each nu: over seeds, and against the targets ----------------------------------------------
inside <- function(x, m) !is.na(x) & x >= TARGETS[metric == m, lo] & x <= TARGETS[metric == m, hi]
in_all <- function(d, sfx = "") inside(d[[paste0("relapses_per_py", sfx)]], "relapses_per_py") &
  inside(d[[paste0("molfob_per_py", sfx)]], "molfob_per_py") & inside(d$moi_median, "moi_median") &
  inside(d[[paste0("relapse_frac", sfx)]], "relapse_frac")
main <- per_run[window %in% c(W_EARLY, W_SETTLED)]
main[, `:=`(in_all = in_all(main), in_all_unmasked = in_all(main, "_unmasked"))]
counts <- main[, .(seeds = .N, extinct = sum(!is.na(extinct_tick)), in_all_every_seed = all(in_all),
                   in_all_unmasked_every_seed = all(in_all_unmasked)), by = .(nu, window)]
mean_or_na <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
means <- main[, lapply(.SD, mean_or_na), by = .(nu, window), .SDcols = VALS]
means[, `:=`(in_all_mean = in_all(means), in_all_unmasked_mean = in_all(means, "_unmasked"))]
setnames(means, VALS, paste0(VALS, ".mean"))
spread <- main[, unlist(lapply(.SD, function(x) {
  x <- x[!is.na(x)]
  if (length(x)) list(median = median(x), min = min(x), max = max(x)) else list(median = NA_real_, min = NA_real_, max = NA_real_)
}), recursive = FALSE), by = .(nu, window), .SDcols = VALS]
summ <- counts[means, on = .(nu, window)][spread, on = .(nu, window)]
setcolorder(summ, c("nu", "window", "seeds", "extinct", "in_all_mean", "in_all_every_seed",
                    "in_all_unmasked_mean", "in_all_unmasked_every_seed"))
summ[, window := factor(window, c(W_EARLY, W_SETTLED))]
setorder(summ, window, nu)
write_res(summ, "calibration_summary.tsv")

## ---- has the epidemic settled? the settled window's halves, seed by seed -----------------------
DRIFT <- c("prevalence", "relapses_per_py", "molfob_per_py")
h <- melt(per_run[window %in% c(W_H1, W_H2)], id.vars = c("nu", "seed", "window"), measure.vars = DRIFT,
          variable.name = "measure", variable.factor = FALSE)
h <- dcast(h, nu + seed + measure ~ window, value.var = "value")
setnames(h, c(W_H1, W_H2), c("first", "second"))
h[, change := fifelse(first == 0 & second == 0, 0, second / first - 1)]    # a run extinct in both: no change
settled <- h[, .(first_half = W_H1, second_half = W_H2, first.median = median(first), second.median = median(second),
                 change.median = median(change), change.min = min(change), change.max = max(change),
                 drifting = !anyNA(change) && (all(change > DRIFT_TOL) || all(change < -DRIFT_TOL))),
             by = .(nu, measure)]
write_res(settled, "calibration_settled.tsv")

## ---- years 3-5 against the table published in MODEL_DESCRIPTION section 13 ---------------------
## the table between its BEGIN/END markers: nu | prevalence | relapses all / unmasked | molFOB all /
## unmasked | median MOI | relapse fraction all / unmasked | EIR | bites with more than one genotype
published <- function() {
  l <- readLines(file.path(MFW_UPSTREAM, "MODEL_DESCRIPTION.md"), encoding = "UTF-8", warn = FALSE)
  l <- l[grep("BEGIN calibration table", l):grep("END calibration table", l)]
  rows <- grep("^\\| *\\**[0-9]", l, value = TRUE)
  tab <- rbindlist(lapply(strsplit(rows, "|", fixed = TRUE), function(x) {
    x <- trimws(gsub("*", "", x[-1], fixed = TRUE))
    two <- function(s) as.numeric(strsplit(s, " / ", fixed = TRUE)[[1]])
    data.table(nu = as.numeric(x[1]), prevalence = as.numeric(x[2]),
               relapses_per_py = two(x[3])[1], relapses_per_py_unmasked = two(x[3])[2],
               molfob_per_py = two(x[4])[1], molfob_per_py_unmasked = two(x[4])[2], moi_median = as.numeric(x[5]),
               relapse_frac = two(x[6])[1], relapse_frac_unmasked = two(x[6])[2], eir_per_py = as.numeric(x[7]))
  }))
  verdict <- regmatches(l, regexpr("counting every relapse: [^=]*= [0-9., ]+", l))
  list(tab = tab, in_all = as.numeric(strsplit(sub("[. ]+$", "", sub(".*= ", "", verdict)), ", ")[[1]]))
}
reproduced <- NA
if (!SMOKE) {
  pub <- published()
  pv <- melt(pub$tab, id.vars = "nu", variable.name = "measure", value.name = "published", variable.factor = FALSE)
  ov <- melt(summ[window == W_EARLY, c("nu", paste0(names(pub$tab)[-1], ".mean")), with = FALSE], id.vars = "nu",
             variable.name = "measure", value.name = "here", variable.factor = FALSE)
  ov[, measure := sub("\\.mean$", "", measure)]
  chk <- merge(pv, ov, by = c("nu", "measure"), all = TRUE)
  chk[, agrees := !is.na(here) & !is.na(published) & abs(here - published) <= 0.005 + 1e-9]   # to its 2 decimals
  here_in <- summ[window == W_EARLY & in_all_mean == TRUE, nu]
  chk <- rbind(chk, data.table(nu = NA_real_, measure = "nu inside all four (every relapse)",
                               published = NA_real_, here = NA_real_, agrees = setequal(here_in, pub$in_all)))
  write_res(chk, "calibration_section13.tsv")
  reproduced <- all(chk$agrees)
}

## ---- report ------------------------------------------------------------------------------------
f2 <- function(m, lo, hi) sprintf("%.2f (%.2f-%.2f)", m, lo, hi)
show <- summ[, .(nu, window, died_out = extinct, prevalence = sprintf("%.2f", prevalence.median),
                 `relapses/py` = f2(relapses_per_py.median, relapses_per_py.min, relapses_per_py.max),
                 molFOB = f2(molfob_per_py.median, molfob_per_py.min, molfob_per_py.max),
                 MOI = sprintf("%g", moi_median.median),
                 `relapse frac` = f2(relapse_frac.median, relapse_frac.min, relapse_frac.max),
                 `relapse frac unmasked` = sprintf("%.2f", relapse_frac_unmasked.median),
                 `in all 4: mean` = in_all_mean, `every seed` = in_all_every_seed,
                 `unmasked: mean` = in_all_unmasked_mean)]
cat("\nMedians (range) over seeds; targets:",
    paste(sprintf("%s %g-%g", TARGETS$label, TARGETS$lo, TARGETS$hi), collapse = ", "), "\n")
print(show, row.names = FALSE)
cat("\nThe settled window's halves (", W_H1, " -> ", W_H2, "), change in the median over seeds; * = every seed moved\n",
    "the same way by more than ", 100 * DRIFT_TOL, "%:\n", sep = "")
print(dcast(settled[, .(nu, measure, v = sprintf("%+.0f%%%s", 100 * change.median, fifelse(drifting, "*", "")))],
            nu ~ measure, value.var = "v"), row.names = FALSE)
drifting_nu <- settled[drifting == TRUE, unique(nu)]
if (length(drifting_nu))
  warning("still drifting after ", W_SETTLED, " starts, nu = ", paste(drifting_nu, collapse = ", "),
          ": see calibration_settled.tsv.", call. = FALSE)
say("done in ", round(as.numeric(Sys.time() - t_start, units = "mins"), 1), " min")
if (isFALSE(reproduced))
  stop(W_EARLY, " do not reproduce MODEL_DESCRIPTION section 13: see results/calibration_section13.tsv.", call. = FALSE)
