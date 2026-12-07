## 01_bench_extras.R -- the parts of the benchmark the supplement does not use, kept runnable: run
## it from the repo root after scripts/04_benchmarks.R, whose grid runs it reads. It shares
## scripts/_bench.R (settings, helpers, SLiM measured, the IBD probe) and writes extras/results/.
##
##   A2. The calibration setting (BITING_RATE 0.08, 20 founder hosts / 10 lineages, nu = 3), 400
##      hosts x 5 years, seeds 1-3, beside the grid's default-setting cell.
##   B. ibd_pairs() over 50 to 3,200 genomes (1,225 to 5.1 million pairs) sampled from the clone
##      onsets of each seed of the default-setting 400-host 5-year cell, each call in a fresh R
##      process under /usr/bin/time; n = 0 is the baseline, and one probe is run first and discarded.
##   D. state.tsv growth: bytes per entity-day (hosts + mosquitoes, every day), over the grid, and
##      extrapolated to 4,000 hosts, 8,000 mosquitoes and 10 years.
##   E. Parallel. Seeds 1-8 of the 400-host 5-year cell at workers 1, 2, 4 and 8, at the default
##      setting and at the calibration setting: wall clock and speedup, and each run's CPU time
##      against its wall clock. Also a determinism check: a seed must give the same events.tsv,
##      state.tsv and tree-sequence tables whatever the worker count. On the M5 laptop the speedup
##      is ~2x at 8 workers: the model appends each event to events.tsv with its own file open and
##      close, and those appends do not scale across processes.
##
## BENCH_SMOKE=1 runs the miniature, as for 04_benchmarks.R.

source("scripts/_bench.R")
SUPP_RES <- RES                                           # where 04_benchmarks.R wrote the grid's table
if (!SMOKE) RES <- file.path(MFW_REPO, "extras", "results")
dir.create(RES, recursive = TRUE, showWarnings = FALSE)

## the grid's 400-host 5-year runs, made by 04_benchmarks.R
if (!dir.exists(file.path(OUT, "grid")) || !file.exists(file.path(SUPP_RES, "bench_grid_runs.tsv")))
  stop("run scripts/04_benchmarks.R first: this script reads its grid.", call. = FALSE)
g <- load_grid(file.path(OUT, "grid"))[set == REF & ok == TRUE]
if (nrow(g) != length(SEEDS)) stop("04_benchmarks.R's ", REF, " runs are not all there.", call. = FALSE)
runs_a <- fread(file.path(SUPP_RES, "bench_grid_runs.tsv"))

## ---- A2. the calibration setting, for reference --------------------------------------------------
say("A2. calibration setting: ", REF, " at BITING_RATE 0.08, 20 founder hosts / 10 lineages")
gcal <- run_grid(list(calibrated = do.call(cell_params, c(list(REF_HOSTS, REF_DAYS), CAL))), seeds = SEEDS,
                 outdir_base = file.path(OUT, "calibrated"))
if (!all(gcal$ok)) stop("calibration-setting cells failed: ", gcal$error[!gcal$ok][1], call. = FALSE)
ref_pair <- rbind(g[set == REF, .(setting = "default", seed, outdir, extinct_tick)],
                  gcal[, .(setting = "calibrated", seed, outdir, extinct_tick)])
runs_cal <- rbindlist(lapply(seq_len(nrow(ref_pair)), function(i)
  cbind(ref_pair[i, .(setting, seed, extinct_tick)], run_costs(ref_pair$outdir[i]), run_load(ref_pair$outdir[i]))))
if (any(!is.na(runs_cal[setting == "calibrated"]$extinct_tick)))
  warning("calibration-setting runs went extinct: their runtime is not the cost of that setting.", call. = FALSE)
write_res(runs_cal[, !c("finished")], "bench_calibrated_runs.tsv")
runs_cal[, `:=`(slim_rss_mib = slim_max_rss_bytes / MiB, trees_mib = trees_bytes / MiB, run_mib = run_bytes / MiB)]
cpu_shares(runs_cal)
sum_cal <- over_seeds(runs_cal, c("elapsed_s", "slim_rss_mib", "trees_mib", "run_mib", "slim_sys_frac",
                                  "slim_offcpu_frac", "n_clone_onsets", "prevalence_2nd_half"), by = "setting")
sum_cal[, `:=`(cell = REF, BITING_RATE = fifelse(setting == "calibrated", CAL$BITING_RATE, vivax_params()$BITING_RATE))]
write_res(sum_cal, "bench_calibrated_summary.tsv")

## ---- B. the IBD step, one fresh process per call ------------------------------------------------
say("B. IBD: ibd_pairs() over ", paste(IBD_N, collapse = ", "), " genomes from each seed of ", REF)
ref_runs <- g[set == REF][order(seed)]
todo <- CJ(k = seq_len(nrow(ref_runs)), n = c(0L, IBD_N))
if (!all(file.exists(unlist(Map(probe_files, ref_runs$outdir[todo$k], todo$n))))) {
  say("B. warm-up probe (discarded)")
  probe(ref_runs$outdir[1], IBD_N[1], keep = FALSE)
}
runs_b <- rbindlist(lapply(seq_len(nrow(todo)), function(i) {
  say("B. seed ", ref_runs$seed[todo$k[i]], ", ", todo$n[i], " genomes")
  cbind(seed = ref_runs$seed[todo$k[i]], probe(ref_runs$outdir[todo$k[i]], todo$n[i]))
}))
runs_b[, baseline_rss_bytes := process_max_rss_bytes[n_genomes == 0L], by = seed]
runs_b[, ibd_added_rss_bytes := process_max_rss_bytes - baseline_rss_bytes]
write_res(runs_b, "bench_ibd_probes.tsv")
runs_b[, `:=`(process_rss_mib = process_max_rss_bytes / MiB, ibd_added_rss_mib = ibd_added_rss_bytes / MiB)]
sum_b <- over_seeds(runs_b[n_genomes > 0L], c("ibd_s", "process_rss_mib", "ibd_added_rss_mib", "python_start_s"),
                    by = c("n_genomes", "n_pairs"))
sum_b[, `:=`(baseline_rss_mib.median = runs_b[n_genomes == 0L, median(process_rss_mib)], cell = REF,
             trees_mib.median = median(runs_b$trees_bytes) / MiB)]
write_res(sum_b, "bench_ibd_summary.tsv")

## ---- D. state.tsv growth ------------------------------------------------------------------------
say("D. state.tsv growth")
runs_a[, entity_days := (N_HOSTS + N_MOSQ) * SIM_DAYS]
bped <- runs_a[is.na(extinct_tick), state_bytes / entity_days]
ed <- (EXTRAP[["N_HOSTS"]] + EXTRAP[["N_MOSQ"]]) * EXTRAP[["SIM_DAYS"]]
sum_d <- data.table(runs = length(bped), bytes_per_entity_day.median = median(bped), bytes_per_entity_day.min = min(bped),
                    bytes_per_entity_day.max = max(bped), extrap_N_HOSTS = EXTRAP[["N_HOSTS"]],
                    extrap_N_MOSQ = EXTRAP[["N_MOSQ"]], extrap_SIM_DAYS = EXTRAP[["SIM_DAYS"]], extrap_entity_days = ed,
                    extrap_state_gib.median = median(bped) * ed / 2^30, extrap_state_gib.min = min(bped) * ed / 2^30,
                    extrap_state_gib.max = max(bped) * ed / 2^30)
write_res(sum_d, "bench_state_growth.tsv")

## ---- E. parallel --------------------------------------------------------------------------------
## Each setting's 8 seeds, under parallel/ (default) and parallel_calibrated/, one directory per
## worker count.
PAR <- list(default    = list(set = stats::setNames(list(cell_params(REF_HOSTS, REF_DAYS)), REF),
                              dir = file.path(OUT, "parallel")),
            calibrated = list(set = list(calibrated = do.call(cell_params, c(list(REF_HOSTS, REF_DAYS), CAL))),
                              dir = file.path(OUT, "parallel_calibrated")))
walls <- list(); runs_e <- list()
for (s in names(PAR)) for (k in PAR_WORKERS) {
  if (k == PAR_WORKERS[1])
    say("E. parallel, ", s, " setting: ", REF, ", seeds ", paste(range(PAR_SEEDS), collapse = "-"), " at workers ",
        paste(PAR_WORKERS, collapse = ", "))
  par_set <- PAR[[s]]$set
  d <- file.path(PAR[[s]]$dir, sprintf("w%d", k))
  wall_f <- file.path(d, "wall_clock.tsv")
  t0 <- Sys.time()
  gp <- run_grid(par_set, seeds = PAR_SEEDS, outdir_base = d, workers = k)
  wall <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  if (!all(gp$ok)) stop("parallel cells failed (", k, " workers): ", gp$error[!gp$ok][1], call. = FALSE)
  if (all(gp$skipped)) {
    if (!file.exists(wall_f)) stop(d, " holds its runs but no wall_clock.tsv: delete it to time it again.", call. = FALSE)
  } else if (any(gp$skipped)) {
    stop(d, " already held some of its runs, so this call's wall clock is not the batch's: delete it to time it ",
         "again.", call. = FALSE)
  } else fwrite(data.table(workers = k, runs = nrow(gp), wall_s = wall), wall_f, sep = "\t")
  say("E. ", s, ", ", k, " worker(s): ", round(fread(wall_f)$wall_s), " s")
  cst <- cpu_shares(rbindlist(lapply(gp$outdir, run_costs)))
  runs_e[[length(runs_e) + 1L]] <- cbind(setting = s, workers = k, seed = gp$seed, cst, outdir = gp$outdir)
  ## the batch's span by the runs' own clocks: first start (finished - elapsed_s) to last finish
  fin <- as.POSIXct(cst$finished, format = "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  walls[[length(walls) + 1L]] <- data.table(
    setting = s, workers = k, runs = nrow(gp), wall_s = fread(wall_f)$wall_s,
    span_by_done_s = as.numeric(difftime(max(fin), min(fin - cst$elapsed_s), units = "secs")),
    run_elapsed_s.median = median(cst$elapsed_s), run_elapsed_s.min = min(cst$elapsed_s),
    run_elapsed_s.max = max(cst$elapsed_s),
    run_user_s.median = median(cst$slim_user_s), run_sys_s.median = median(cst$slim_sys_s),
    run_offcpu_frac.median = median(cst$slim_offcpu_frac),
    run_instructions_g.median = median(cst$slim_instructions) / 1e9, run_cycles_g.median = median(cst$slim_cycles) / 1e9,
    slim_rss_mib.median = median(cst$slim_max_rss_bytes) / MiB, slim_rss_mib.max = max(cst$slim_max_rss_bytes) / MiB)
}
runs_e <- rbindlist(runs_e)
sum_e <- rbindlist(walls)
sum_e[, `:=`(speedup = wall_s[workers == 1L] / wall_s, cell = REF), by = setting]
sum_e[, efficiency := speedup / workers]
## the memory the runs going at once need together
sum_e[, concurrent_slim_rss_mib := pmin(workers, runs) * slim_rss_mib.max]
write_res(runs_e[, !c("finished", "outdir")], "bench_parallel_runs.tsv")
write_res(sum_e, "bench_parallel_summary.tsv")

## the same seed of a setting, the same outputs, whatever the worker count
det <- rbind(g[set == REF, .(setting = "default", source = "sequential", seed, outdir)],
             gcal[, .(setting = "calibrated", source = "sequential", seed, outdir)],
             runs_e[, .(setting, source = sprintf("parallel_w%d", workers), seed, outdir)])
det[, `:=`(events_md5 = md5(file.path(outdir, "events.tsv")), state_md5 = md5(file.path(outdir, "state.tsv")),
           trees_md5 = md5(file.path(outdir, "plasmo.trees")))]
## plasmo.trees carries SLiM's provenance record, with its wall-clock timestamp, so its bytes differ
## between two runs of one seed; its tables are compared without it, by tskit
if (!tskit_available()) stop("the determinism check needs tskit; see malariafwd::check_setup()", call. = FALSE)
tskit <- reticulate::import("tskit")
tables <- function(dir) tskit$load(file.path(dir, "plasmo.trees"))$dump_tables()
det[, trees_tables_same := { ref <- tables(outdir[1])
                             vapply(outdir, function(o) ref$equals(tables(o), ignore_provenance = TRUE), logical(1)) },
    by = .(setting, seed)]
det_sum <- det[, .(sources = .N, events_identical = uniqueN(events_md5) == 1L,
                   state_identical = uniqueN(state_md5) == 1L, trees_bytes_identical = uniqueN(trees_md5) == 1L,
                   trees_identical_but_provenance = all(trees_tables_same)), by = .(setting, seed)]
write_res(det_sum, "bench_determinism.tsv")

## ---- the versions every run recorded ----------------------------------------------------------
vcols <- c("slim_version", "malariafwd_version", "model_md5")
v <- unique(rbindlist(lapply(list(runs_cal, runs_e), function(d) d[, ..vcols])))
if (nrow(v) != 1L) warning("the runs were made by more than one SLiM, malariafwd or model.", call. = FALSE)

say("done in ", round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 1), " min")
print(sum_cal[, .(setting, BITING_RATE, elapsed_s.median, elapsed_s.min, elapsed_s.max, slim_rss_mib.median, run_mib.median,
                  slim_sys_frac.median, slim_offcpu_frac.median, prevalence_2nd_half.median)])
print(sum_b[, .(n_genomes, n_pairs, ibd_s.median, process_rss_mib.median, ibd_added_rss_mib.median)])
print(sum_d)
print(sum_e[, .(setting, workers, wall_s, speedup, efficiency, run_elapsed_s.median, run_user_s.median,
                run_sys_s.median, run_offcpu_frac.median, concurrent_slim_rss_mib)])
print(det_sum)
