## 04_benchmarks.R -- cost and scaling: Table S3 and Figures S3-S5 of the
## supplement. Every part runs SLiM one run at a time, so that no run competes for a core.
##
##   A. Grid (Figure S3). N_HOSTS 100, 200, 400, 800 (N_MOSQ = 2 x N_HOSTS) x SIM_DAYS 365, 1095,
##      1825, seeds 1-3, every other parameter at its default -- RECOMB_RATE included, on purpose.
##      Runtime is DONE's elapsed_s. At default transmission with N_MOSQ = 2 x N_HOSTS
##      the setting is hyperendemic (second-half prevalence ~0.75), so it sustains at every scale.
##   A3. Long runs at three transmission levels (Figure S4): 400 hosts at 10, 25 and 50 years, seeds
##      1-3 -- the cost at the extremes of run length, where the full history the tree sequence
##      keeps grows every year. The levels change BITING_RATE alone, on the calibration setting
##      (20 founder hosts / 10 lineages, nu = 3; inst/validation/calibrate_nu.R): moderate 0.08 (the
##      calibration setting itself), high 0.10 (the package default's rate) and low 0.07, the lowest
##      rate of a 10-year sweep (0.06, 0.065, 0.07, 0.075) that no seed lost. The sweep is part A3
##      too. Runs that die out are reported and kept out of the cost medians. Every run's
##      prevalence by year is written out, for how long each level takes to settle.
##   C. RETAIN_FULL_HISTORY = FALSE (Figure S5) on the 400-host 5-year cell, seeds 1-3: the disk,
##      memory and time it saves, and its cost -- the share of clone onsets whose genome the tree
##      sequence still holds, which is all that IBD and genotype queries can reach.
##   R. The representative run of the package's documentation (Table S3; the gold diamonds of
##      Figure S3): the configuration behind its representative-run article and README figure
##      (dev/make-doc-figures.R): 200 hosts, 400 mosquitoes, 3 years,
##      BITING_RATE 0.08, 40 founder hosts / 10 lineages, nu = 3, seeds 1-10. Its costs, and
##      ibd_pairs() over every pair of each run's clone onsets (and over 400 of them), each call in
##      a fresh R process under /usr/bin/time, so that its peak memory is R + Python's for that
##      call; a probe that does everything but ibd_pairs() is the baseline, and one probe is run
##      first and discarded. The runs must give the article's numbers
##      (man/figures/representative-run.tsv at the tag), so they are its runs.
##
## The calibrated reference cell, IBD time against the number of genomes, state.tsv growth and
## parallel runs are not in the supplement: extras/scripts/01_bench_extras.R, after this script.
##
## Memory and CPU. SLiM runs as a child process (processx), invisible to R's memory tools.
## MALARIAFWD_SLIM points run_grid() at scripts/_slim_rusage.sh, which runs the real SLiM under
## /usr/bin/time and leaves rusage.txt in the run's directory, where DONE lists it with the run's
## other files. The binary, arguments and model are the run's own; only the measurement is added.
## rusage.txt also gives SLiM's CPU time in the process (user) and in the kernel (sys): the model
## appends each event to events.tsv as it happens, one file open and close per event, and the
## kernel's share is the cost of that.
##
## Statistics: median and range over seeds (runtimes are skewed), never mean +/- SD. Sizes are
## written in MiB (2^20 bytes); the *_runs.tsv tables keep bytes, and 90_supplement.R reports MB.
##
## Caching. Every run is under runs/04_benchmarks/, and run_grid() skips a cell that already holds its
## run, so a second call only re-summarises. The IBD probes keep their rows in runs/04_benchmarks/ibd/.
## Delete a directory to redo that part. Committed: results/bench_*.tsv (no absolute paths in them).
##
## BENCH_SMOKE=1 runs a miniature of every part into runs/04_benchmarks_smoke/, tables included, to
## check the script end to end in a minute or two.

source("scripts/_bench.R")

## ---- A. the grid, one run at a time ---------------------------------------------------------------
say("A. grid: ", length(HOSTS) * length(DAYS), " cells x ", length(SEEDS), " seeds, one run at a time")
cells <- CJ(N_HOSTS = HOSTS, SIM_DAYS = DAYS)
cells[, set := cell_name(N_HOSTS, SIM_DAYS)]
future::plan(future::sequential)
g <- run_grid(stats::setNames(Map(cell_params, cells$N_HOSTS, cells$SIM_DAYS), cells$set), seeds = SEEDS,
              outdir_base = file.path(OUT, "grid"))
if (!all(g$ok)) stop("grid cells failed:\n", paste(g$set[!g$ok], g$error[!g$ok], collapse = "\n"), call. = FALSE)

say("A. reading the grid's runs")
runs_a <- rbindlist(lapply(seq_len(nrow(g)), function(i)
  cbind(g[i, .(set, seed, N_HOSTS, N_MOSQ, SIM_DAYS, extinct_tick)], run_costs(g$outdir[i]), run_load(g$outdir[i]))))
if (any(!is.na(runs_a$extinct_tick)))
  warning("cells that went extinct, whose runtime is not the cost of their scale: ",
          paste(runs_a[!is.na(extinct_tick), sprintf("%s seed %d (tick %d)", set, seed, extinct_tick)], collapse = ", "),
          call. = FALSE)
write_res(runs_a[, !c("finished")], "bench_grid_runs.tsv")
runs_a[, `:=`(slim_rss_mib = slim_max_rss_bytes / MiB, trees_mib = trees_bytes / MiB,
              state_mib = state_bytes / MiB, events_mib = events_bytes / MiB, run_mib = run_bytes / MiB)]
cpu_shares(runs_a)
sum_a <- over_seeds(runs_a, c("elapsed_s", "slim_rss_mib", "trees_mib", "state_mib", "events_mib", "run_mib",
                              "slim_sys_frac", "slim_offcpu_frac", "n_clone_onsets", "prevalence_2nd_half"),
                    by = c("set", "N_HOSTS", "N_MOSQ", "SIM_DAYS"))
sum_a <- merge(sum_a, runs_a[, .(seeds = .N, extinct = sum(!is.na(extinct_tick))), by = set], by = "set")
write_res(sum_a, "bench_grid_summary.tsv")

## ---- A3. long runs at three transmission levels, one at a time -----------------------------------
## The calibration setting at BITING_RATE b: set names b<1000 b>_h400_d<days>. Every run, sweep and
## long, lives in runs/04_benchmarks/long/; run_grid() skips the ones it holds, so an interrupted call
## loses only the run it was in.
level_params <- function(b, d) do.call(cell_params, c(list(REF_HOSTS, d), utils::modifyList(CAL, list(BITING_RATE = b))))
level_name   <- function(b, d) sprintf("b%03d_%s", round(1000 * b), cell_name(REF_HOSTS, d))
## prevalence in each whole year of a run (0 after it died out): mfw_yearly_prevalence(), _common.R
run_yearly <- mfw_yearly_prevalence
long_dir <- file.path(OUT, "long")
read_long <- function(gl, level) rbindlist(lapply(seq_len(nrow(gl)), function(i)
  cbind(gl[i, .(set, seed, BITING_RATE, SIM_DAYS, extinct_tick)], level = level[i], run_costs(gl$outdir[i]),
        run_load(gl$outdir[i]))))
yearly <- function(gl) rbindlist(lapply(seq_len(nrow(gl)), function(i) {
  y <- run_yearly(gl$outdir[i])
  if (nrow(y)) cbind(gl[i, .(set, seed, BITING_RATE, SIM_DAYS)], y)       # runs of a year or more
}))

## the sweep that chose the low level: which rates every seed sustains for 10 years
say("A3. biting-rate sweep: ", paste(SWEEP_RATES, collapse = ", "), " at ", SWEEP_DAYS %/% 365L, " years, seeds ",
    paste(range(LONG_SEEDS), collapse = "-"))
sweep_sets <- stats::setNames(lapply(SWEEP_RATES, level_params, d = SWEEP_DAYS), level_name(SWEEP_RATES, SWEEP_DAYS))
gsw <- run_grid(sweep_sets, seeds = LONG_SEEDS, outdir_base = long_dir)
if (!all(gsw$ok)) stop("sweep runs failed: ", gsw$error[!gsw$ok][1], call. = FALSE)
gsw[, `:=`(BITING_RATE = SWEEP_RATES[match(set, names(sweep_sets))], SIM_DAYS = SWEEP_DAYS)]
runs_sw <- read_long(gsw, rep("sweep", nrow(gsw)))
sum_sw <- runs_sw[, .(seeds = .N, extinct = sum(!is.na(extinct_tick)),
                      first_extinct_day = if (all(is.na(extinct_tick))) NA_integer_ else min(extinct_tick, na.rm = TRUE),
                      prevalence_2nd_half.median = median(prevalence_2nd_half), prevalence_2nd_half.min = min(prevalence_2nd_half),
                      prevalence_2nd_half.max = max(prevalence_2nd_half), n_clone_onsets.median = median(n_clone_onsets)),
                  by = .(BITING_RATE, SIM_DAYS)]
write_res(sum_sw, "bench_long_sweep.tsv")
if (sum_sw[BITING_RATE == LONG_LEVELS[["low"]], extinct] > 0L)
  warning("the low level (BITING_RATE ", LONG_LEVELS[["low"]], ") lost a seed in the sweep.", call. = FALSE)

## the long runs: by level in LONG_LEVELS' order, each 10 -> 25 -> 50 years
long_grid <- CJ(level = names(LONG_LEVELS), SIM_DAYS = LONG_DAYS, sorted = FALSE)
long_grid[, `:=`(BITING_RATE = LONG_LEVELS[level], set = level_name(LONG_LEVELS[level], SIM_DAYS))]
say("A3. long runs: ", REF_HOSTS, " hosts at ", paste(round(LONG_DAYS / 365, 1), collapse = ", "), " years, BITING_RATE ",
    paste(sprintf("%s %s", LONG_LEVELS, names(LONG_LEVELS)), collapse = ", "), "; seeds ",
    paste(range(LONG_SEEDS), collapse = "-"), ", one run at a time")
glong <- run_grid(stats::setNames(Map(level_params, long_grid$BITING_RATE, long_grid$SIM_DAYS), long_grid$set),
                  seeds = LONG_SEEDS, outdir_base = long_dir)
if (!all(glong$ok)) stop("long runs failed:\n", paste(glong$set[!glong$ok], glong$error[!glong$ok], collapse = "\n"),
                         call. = FALSE)
glong[, `:=`(BITING_RATE = long_grid$BITING_RATE[match(set, long_grid$set)],
             SIM_DAYS = long_grid$SIM_DAYS[match(set, long_grid$set)])]
runs_long <- read_long(glong, long_grid$level[match(glong$set, long_grid$set)])
if (any(!is.na(runs_long$extinct_tick)))
  warning("long runs that died out, left out of the cost medians: ",
          paste(runs_long[!is.na(extinct_tick), sprintf("%s seed %d (day %d)", set, seed, extinct_tick)], collapse = ", "),
          call. = FALSE)
write_res(runs_long[, !c("finished")], "bench_long_runs.tsv")
write_res(rbind(cbind(part = "sweep", yearly(gsw)), cbind(part = "long", yearly(glong))), "bench_long_prevalence.tsv")
runs_long[, `:=`(slim_rss_mib = slim_max_rss_bytes / MiB, trees_mib = trees_bytes / MiB, state_mib = state_bytes / MiB,
                 events_mib = events_bytes / MiB, run_mib = run_bytes / MiB, years = SIM_DAYS / 365)]
cpu_shares(runs_long)
sum_long <- over_seeds(runs_long[is.na(extinct_tick)],
                       c("elapsed_s", "slim_rss_mib", "trees_mib", "state_mib", "events_mib", "run_mib", "slim_sys_frac",
                         "n_clone_onsets", "prevalence_2nd_half"),
                       by = c("level", "BITING_RATE", "SIM_DAYS", "years"))
sum_long <- merge(runs_long[, .(seeds = .N, extinct = sum(!is.na(extinct_tick))), by = .(level, BITING_RATE, SIM_DAYS)],
                  sum_long, by = c("level", "BITING_RATE", "SIM_DAYS"), all.x = TRUE)
sum_long[, N_HOSTS := REF_HOSTS]
write_res(sum_long, "bench_long_summary.tsv")

## ---- C. RETAIN_FULL_HISTORY = FALSE -------------------------------------------------------------
say("C. RETAIN_FULL_HISTORY = FALSE: ", REF, ", seeds ", paste(range(SEEDS), collapse = "-"))
gr <- run_grid(list(retain_false = cell_params(REF_HOSTS, REF_DAYS, RETAIN_FULL_HISTORY = FALSE)), seeds = SEEDS,
               outdir_base = file.path(OUT, "retain"))
if (!all(gr$ok)) stop("RETAIN_FULL_HISTORY = FALSE cells failed: ", gr$error[!gr$ok][1], call. = FALSE)

## The share of clone onsets whose genome the tree sequence holds. ibd_pairs() lists the ids it does
## not hold in `missing`; each genome is paired with itself, so no pair is computed, only the look-up.
held <- function(dir) {
  run <- load_run(dir); d <- as.integer(run$params$SIM_DAYS)
  cs <- unique(classify_cases(run)[, .(pedigree_id, tick)], by = "pedigree_id")
  x <- tryCatch(suppressWarnings(ibd_pairs(run, pairs = data.frame(a = cs$pedigree_id, b = cs$pedigree_id))),
                error = function(e) if (grepl("none of the", conditionMessage(e))) NULL else stop(e))
  cs[, held := if (is.null(x)) FALSE else !pedigree_id %in% x$missing]
  data.table(onsets = nrow(cs), onsets_held_frac = mean(cs$held),
             onsets_last_91d = sum(cs$tick > d - 91L), onsets_last_91d_held_frac = cs[tick > d - 91L, mean(held)])
}
arms <- rbind(g[set == REF, .(arm = "full_history", seed, outdir)],
              gr[, .(arm = "retain_false", seed, outdir)])
runs_c <- rbindlist(lapply(seq_len(nrow(arms)), function(i)
  cbind(arms[i, .(arm, seed)], run_costs(arms$outdir[i]), held(arms$outdir[i]),
        events_md5 = md5(file.path(arms$outdir[i], "events.tsv")))))
runs_c[, events_same_as_full_history := events_md5 == events_md5[arm == "full_history"], by = seed]
write_res(runs_c[, !c("finished")], "bench_retain_runs.tsv")
runs_c[, `:=`(slim_rss_mib = slim_max_rss_bytes / MiB, trees_mib = trees_bytes / MiB, run_mib = run_bytes / MiB)]
sum_c <- over_seeds(runs_c, c("elapsed_s", "slim_rss_mib", "trees_mib", "run_mib", "onsets_held_frac",
                              "onsets_last_91d_held_frac"), by = "arm")
sum_c <- merge(sum_c, runs_c[, .(seeds = .N, events_identical_to_full_history = all(events_same_as_full_history)),
                             by = arm], by = "arm")
write_res(sum_c, "bench_retain_summary.tsv")

## ---- R. the representative run of the package's documentation ---------------------------------
say("R. representative run: ", paste(names(REP), unlist(REP), sep = " = ", collapse = ", "), "; seeds ",
    paste(range(REP_SEEDS), collapse = "-"), ", one run at a time")
grr <- run_grid(list(representative = do.call(vivax_params, REP)), seeds = REP_SEEDS,
                outdir_base = file.path(OUT, "representative"))
if (!all(grr$ok)) stop("representative runs failed: ", grr$error[!grr$ok][1], call. = FALSE)
if (any(!is.na(grr$extinct_tick))) warning("representative runs went extinct.", call. = FALSE)
## the article's numbers: dev/make-doc-figures.R's summarise_run() columns, mean / min / max over the
## seeds and seed 1, against man/figures/representative-run.tsv at the tag
art_f <- file.path(MFW_UPSTREAM, "man", "figures", "representative-run.tsv")
if (!SMOKE) {
  if (!file.exists(art_f)) stop("no ", art_f, ": the article's numbers to check the runs against.", call. = FALSE)
  ART <- c(prevalence = "prevalence_frac", coi_mean = "coi_mean", polyclonal = "polyclonal_frac",
           hypnozoites_per_host = "hypnozoites_per_host", relapse_frac = "relapse_frac_acquisitions",
           relapses_per_py = "relapses_per_py_at_risk", molfob_per_py = "molfob_clones_per_py", foi_per_py = "foi_per_py")
  ours <- rbindlist(lapply(seq_len(nrow(grr)), function(i)
    cbind(seed = grr$seed[i], setnames(summarise_run(load_run(grr$outdir[i]))[, ART, with = FALSE], names(ART)))))
  ours <- melt(ours, id.vars = "seed", variable.name = "metric", variable.factor = FALSE)[
    , .(mean = mean(value), min = min(value), max = max(value), seed1 = value[seed == 1L]), by = metric]
  art_chk <- ours[fread(art_f), on = "metric", nomatch = NULL]
  bad <- art_chk[pmax(abs(mean - i.mean), abs(min - i.min), abs(max - i.max), abs(seed1 - i.seed1)) > 1e-9, metric]
  if (nrow(art_chk) != length(ART) || length(bad))
    stop("the representative runs do not give the article's numbers: ", paste(bad, collapse = ", "), call. = FALSE)
  say("R. the runs give the article's numbers (", nrow(art_chk), " metrics: mean, min, max and seed 1)")
}
runs_r <- rbindlist(lapply(seq_len(nrow(grr)), function(i)
  cbind(grr[i, .(set, seed, extinct_tick)], run_costs(grr$outdir[i]), run_load(grr$outdir[i]))))
write_res(runs_r[, !c("finished")], "bench_representative_runs.tsv")
runs_r[, `:=`(slim_rss_mib = slim_max_rss_bytes / MiB, trees_mib = trees_bytes / MiB, state_mib = state_bytes / MiB,
              events_mib = events_bytes / MiB, run_mib = run_bytes / MiB)]
cpu_shares(runs_r)
sum_r <- over_seeds(runs_r, c("elapsed_s", "slim_rss_mib", "trees_mib", "state_mib", "events_mib", "run_mib",
                              "slim_sys_frac", "slim_offcpu_frac", "n_clone_onsets", "prevalence_2nd_half"), by = "set")
sum_r[, `:=`(seeds = nrow(runs_r), extinct = sum(!is.na(runs_r$extinct_tick)))]
write_res(sum_r, "bench_representative_summary.tsv")
## IBD: every pair of each run's clone onsets, and REP_IBD_N of them; n = 0 is the baseline (probe() in scripts/_bench.R)
if (!all(file.exists(probe_files(grr$outdir[1], 0L)))) {
  say("R. warm-up probe (discarded)")
  probe(grr$outdir[1], min(REP_IBD_N, runs_r$n_clone_onsets[1]), keep = FALSE)
}
ibd_r <- rbindlist(lapply(seq_len(nrow(grr)), function(i) {
  b <- probe(grr$outdir[i], 0L)
  ns <- unique(c(min(REP_IBD_N, b$n_onsets), b$n_onsets))
  say("R. IBD, seed ", grr$seed[i], ": ", paste(ns, collapse = " and "), " genomes")
  cbind(seed = grr$seed[i], rbind(b, rbindlist(lapply(ns, function(n) probe(grr$outdir[i], n)))))
}))
ibd_r[, baseline_rss_bytes := process_max_rss_bytes[n_genomes == 0L], by = seed]
ibd_r[, ibd_added_rss_bytes := process_max_rss_bytes - baseline_rss_bytes]
ibd_r[, sample := fifelse(n_genomes == 0L, "baseline", fifelse(n_genomes == n_onsets, "every clone onset",
                                                              paste(n_genomes, "clone onsets")))]
write_res(ibd_r, "bench_representative_ibd_probes.tsv")
ibd_r[, `:=`(process_rss_mib = process_max_rss_bytes / MiB, ibd_added_rss_mib = ibd_added_rss_bytes / MiB)]
sum_ri <- over_seeds(ibd_r[n_genomes > 0L][, c("n_genomes", "n_pairs") := lapply(.SD, as.numeric), .SDcols = c("n_genomes", "n_pairs")],
                     c("n_genomes", "n_pairs", "ibd_s", "process_rss_mib", "ibd_added_rss_mib"), by = "sample")
sum_ri[, `:=`(baseline_rss_mib.median = ibd_r[n_genomes == 0L, median(process_rss_mib)], seeds = nrow(grr))]
write_res(sum_ri, "bench_representative_ibd_summary.tsv")

## ---- the environment, and the versions every run recorded -------------------------------------
vcols <- c("slim_version", "malariafwd_version", "model_md5")
v <- unique(rbindlist(lapply(list(runs_a, runs_long, runs_c, runs_r), function(d) d[, ..vcols])))
if (nrow(v) != 1L) warning("the runs were made by more than one SLiM, malariafwd or model: see environment.tsv.",
                           call. = FALSE)
fin_all <- sort(c(runs_a$finished, runs_long$finished, runs_c$finished, runs_r$finished))
env <- rbind(fread(env_f),
             data.table(item = c("runs_slim_version", "runs_malariafwd_version", "runs_model_md5", "runs_first_finished",
                                 "runs_last_finished"),
                        value = c(paste(unique(v$slim_version), collapse = ","), paste(unique(v$malariafwd_version), collapse = ","),
                                  paste(unique(v$model_md5), collapse = ","), fin_all[1], fin_all[length(fin_all)])))
write_res(env, "environment.tsv")

say("done in ", round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 1), " min")
print(sum_a[, .(set, seeds, extinct, elapsed_s.median, elapsed_s.min, elapsed_s.max, slim_rss_mib.median, run_mib.median,
                slim_sys_frac.median, slim_offcpu_frac.median, prevalence_2nd_half.median)])
print(sum_long[, .(level, BITING_RATE, years, seeds, extinct, elapsed_s.median, elapsed_s.min, elapsed_s.max, slim_rss_mib.median,
                   slim_rss_mib.max, run_mib.median, prevalence_2nd_half.median)])
print(sum_c[, .(arm, elapsed_s.median, slim_rss_mib.median, trees_mib.median, onsets_held_frac.median,
                onsets_last_91d_held_frac.median, events_identical_to_full_history)])
print(sum_r[, .(set, seeds, elapsed_s.median, elapsed_s.min, elapsed_s.max, slim_rss_mib.median, trees_mib.median)])
print(sum_ri[, .(sample, n_genomes.median, n_pairs.median, ibd_s.median, ibd_s.min, ibd_s.max, process_rss_mib.median)])
