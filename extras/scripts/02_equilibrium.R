## extras/scripts/02_equilibrium.R (not in the supplement; run from the repo root) -- the package's derived metrics once the epidemic has settled, at three
## transmission levels, from 04_benchmarks.R's 50-year runs (part A3). No new simulation.
##
## The runs: 400 hosts, 800 mosquitoes, the calibration setting (20 founder hosts carrying 10
## lineages, nu = 3) at BITING_RATE 0.07 (low), 0.08 (moderate, the calibration setting itself) and
## 0.10 (high), 50 years, seeds 1-3. A 10- or 25-year run is the first years of the 50-year run of
## its seed (04_benchmarks.R: they agree year by year), so the 50-year runs hold everything.
##
## The window is years 21-50 (days 7301-18250), one for every level. By 5-year blocks of prevalence,
## high has settled by year 6 and moderate by year 11; low is slowest, one seed at 0.04-0.08 until
## year 20 before it joins the others at ~0.2. Settled is checked, not assumed, two ways:
##   drift  prevalence, relapses per person-year, molFOB and mean COI in years 21-35 against years
##          36-50, seed by seed; a measure whose seeds all move the same way by more than 10% is
##          flagged.
##   Rc     rc_by_origin() over the cases that began in the window, up to 2 years before the end
##          (followup = 730, as relapses take months to years); at a self-sustaining steady state it
##          sits near 1 (?rc_by_origin).
##
## The metrics are summarise_run()'s (METRICS.md), every relapse counted and, for the relapse
## columns, also with masked relapses (into a patent clone of their own lineage) left out; and Rc,
## pooled over origins (summed secondary cases over summed cases) and by origin. Beside them, the
## four calibration targets of MODEL_DESCRIPTION section 13, seed by seed: at the moderate level
## this is the setting nu = 3 was fitted at, measured after the rise rather than during it.
##
## Statistics: median and range over seeds, never mean +/- SD.
## Writes extras/results/equilibrium_runs.tsv (each run, wide), equilibrium_summary.tsv (each level and
## metric) and equilibrium_drift.tsv.

source("scripts/_common.R")
mfw_attach()
RESULTS_DIR <- file.path(MFW_REPO, "extras", "results")      # an extra: not in the supplement
suppressPackageStartupMessages(library(data.table))
t_start <- Sys.time()

LEVELS <- c(low = 0.07, moderate = 0.08, high = 0.10)       # 04_benchmarks.R's LONG_LEVELS
RUN_DAYS <- 18250L                                          # the 50-year runs
WINDOW <- c(7301L, 18250L)                                  # years 21-50, both days included
HALVES <- list(c(7301L, 12775L), c(12776L, 18250L))         # years 21-35 and 36-50
FOLLOWUP <- 730L                                            # Rc: cases up to 2 years before the end
DRIFT_TOL <- 0.10
LONG_DIR <- file.path(RUNS_DIR, "04_benchmarks", "long")
## the calibration targets, as calibrate_nu.R and MODEL_DESCRIPTION section 13 give them
TARGETS <- data.table(metric = c("relapses_per_py_at_risk", "molfob_clones_per_py", "coi_median", "relapse_frac_acquisitions"),
                      lo = c(0.4, 1, 1, 0.45), hi = c(4.5, 15, 2, 0.9))
say <- function(...) message(format(Sys.time(), "%H:%M:%S  "), ...)
write_res <- function(x, name) {
  f <- file.path(RESULTS_DIR, name); fwrite(x, f, sep = "\t"); say("wrote ", sub(paste0(MFW_REPO, "/"), "", f, fixed = TRUE))
  invisible(x)
}

## ---- the runs --------------------------------------------------------------------------------
if (!dir.exists(LONG_DIR)) stop("no ", LONG_DIR, ": run scripts/04_benchmarks.R first.", call. = FALSE)
g <- load_grid(LONG_DIR, params = "all")[SIM_DAYS == RUN_DAYS & round(BITING_RATE, 4) %in% LEVELS]
g[, level := factor(names(LEVELS)[match(round(BITING_RATE, 4), LEVELS)], names(LEVELS))]
if (nrow(g) != 9L || !all(g$ok)) stop("expected 9 finished 50-year runs in ", LONG_DIR, ", found ", sum(g$ok), ".", call. = FALSE)
if (any(!is.na(g$extinct_tick))) stop("a 50-year run died out: ", paste(g$set[!is.na(g$extinct_tick)], collapse = ", "), call. = FALSE)
setorder(g, level, seed)

## ---- each run --------------------------------------------------------------------------------
## summarise_run()'s columns kept, and those read again with masked relapses left out
KEEP <- c("prevalence_frac", "coi_mean", "coi_median", "polyclonal_frac", "hypnozoites_per_host", "eir_per_py",
          "foi_per_py", "molfob_clones_per_py", "molfob_episodes_per_py", "relapses_per_py_at_risk",
          "relapse_frac_episodes", "relapse_frac_acquisitions", "imported_frac")
UNMASKED <- c("relapses_per_py_at_risk", "molfob_clones_per_py", "relapse_frac_acquisitions")
DRIFT <- c("prevalence_frac", "relapses_per_py_at_risk", "molfob_clones_per_py", "coi_mean")
say("summarising ", nrow(g), " runs over days ", WINDOW[1], "-", WINDOW[2])
per <- rbindlist(lapply(seq_len(nrow(g)), function(i) {
  run <- load_run(g$outdir[i])
  a <- summarise_run(run, from = WINDOW[1], to = WINDOW[2])
  u <- summarise_run(run, from = WINDOW[1], to = WINDOW[2], exclude_masked = TRUE)
  h <- lapply(HALVES, function(w) summarise_run(run, from = w[1], to = w[2])[, DRIFT, with = FALSE])
  rc <- rc_by_origin(run, from = WINDOW[1], followup = FOLLOWUP)
  rc_of <- function(o) rc[origin == o, Rc]
  cbind(g[i, .(level, BITING_RATE, seed)], a[, KEEP, with = FALSE],
        setnames(u[, UNMASKED, with = FALSE], paste0(UNMASKED, "_unmasked")),
        masked_share = if (a$n_relapse > 0) a$n_relapse_masked / a$n_relapse else NA_real_,
        Rc = sum(rc$n_secondary) / sum(rc$n_cases), Rc_local_reinfection = rc_of("local reinfection"),
        Rc_relapse = rc_of("relapse"), rc_cases = sum(rc$n_cases),
        setnames(h[[1]], paste0(DRIFT, "_first_half")), setnames(h[[2]], paste0(DRIFT, "_second_half")))
}))
write_res(per, "equilibrium_runs.tsv")

## ---- each level: over seeds, and the calibration targets --------------------------------------
METRICS <- c(KEEP, paste0(UNMASKED, "_unmasked"), "masked_share", "Rc", "Rc_local_reinfection", "Rc_relapse")
lg <- melt(per, id.vars = c("level", "seed"), measure.vars = METRICS, variable.name = "metric", variable.factor = FALSE)
lg[, target := sub("_unmasked$", "", metric)]
lg[TARGETS, on = .(target = metric), `:=`(lo = i.lo, hi = i.hi)]
summ <- lg[, .(median = median(value, na.rm = TRUE), min = min(value, na.rm = TRUE), max = max(value, na.rm = TRUE),
               target_lo = lo[1], target_hi = hi[1],
               seeds_inside = if (is.na(lo[1])) NA_integer_ else sum(value >= lo & value <= hi, na.rm = TRUE)),
           by = .(level, metric)]
summ[, metric := factor(metric, METRICS)]; setorder(summ, metric, level)
write_res(summ, "equilibrium_summary.tsv")

## ---- has it settled? ---------------------------------------------------------------------------
dr <- rbindlist(lapply(DRIFT, function(m) per[, .(level, seed, metric = m, first = get(paste0(m, "_first_half")),
                                                   second = get(paste0(m, "_second_half")))]))
dr[, change := second / first - 1]
drift <- dr[, .(change.median = median(change), change.min = min(change), change.max = max(change),
                drifting = all(change > DRIFT_TOL) || all(change < -DRIFT_TOL)), by = .(level, metric)]
write_res(drift, "equilibrium_drift.tsv")

## ---- report ------------------------------------------------------------------------------------
fmt <- function(m, lo, hi) if (is.na(m)) "NA" else sprintf(if (abs(m) >= 10) "%.1f (%.1f-%.1f)" else "%.2f (%.2f-%.2f)", m, lo, hi)
show <- summ[, .(v = paste0(fmt(median, min, max), fifelse(is.na(seeds_inside), "", sprintf(" [%d/3]", seeds_inside)))),
             by = .(metric, level)]
cat("\nYears 21-50, median (range) over seeds 1-3; [k/3] = seeds inside the calibration target\n")
print(dcast(show, metric ~ level, value.var = "v"), row.names = FALSE)
cat("\nYears 21-35 -> 36-50, median change over seeds (* = every seed moved the same way by more than ",
    100 * DRIFT_TOL, "%):\n", sep = "")
print(dcast(drift[, .(level, metric, v = sprintf("%+.1f%%%s", 100 * change.median, fifelse(drifting, "*", "")))],
            metric ~ level, value.var = "v"), row.names = FALSE)
if (any(drift$drifting))
  warning("still drifting in years 21-50: ", paste(drift[drifting == TRUE, paste(level, metric)], collapse = ", "), call. = FALSE)
say("done in ", round(as.numeric(Sys.time() - t_start, units = "mins"), 1), " min")
