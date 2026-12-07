## extras/scripts/03_ibd_recency.R (not in the supplement; run from the repo root) -- IBD between hosts and within hosts, of any age and recent, at three
## transmission levels, from 04_benchmarks.R's 50-year runs (part A3; the runs 02_equilibrium.R reads).
## No new simulation.
##
## Why recent: the runs start from 20 founder hosts carrying 10 lineages, with no mutation and no
## imports, so IBD of any age between two genomes measures how long ago the population was founded,
## and how small it is, as much as it measures transmission: between hosts it keeps rising for 50
## years at moderate and high transmission and reaches 1 within 5-15 years at low. Recent IBD counts
## only the segments whose common ancestor is at most a cutoff older than the older genome of the
## pair (the `depth` of ibd_pairs(segments = TRUE)): what was shared through recent transmission.
##
## The cutoffs are 1, 2 and 4 generations, a generation being the mean days from a case to the cases
## it gave (transmission_links(): by bite, "direct", and by relapse, "liver") over years 21-50,
## median over the runs, rounded to 10 days. Recent is usually read as 3-4 transmission generations;
## with relapses, one generation is ~5 months.
##
## Between hosts: each year, up to N_BETWEEN cases (clone onsets of any origin, as a clinic would
## sample them) drawn at random, and every pair of them in two different hosts.
## Within host: each recurrence paired with the clone(s) of the host's previous episode
## (recurrences(prior = "previous")), by class: a relapse of the same lineage as the earlier clone (a
## clonal or selfed copy of it), a relapse of another lineage, a reinfection (a bite), a
## recrudescence. Each year, up to N_WITHIN pairs of each class, the first N_WITHIN_ALL_AGE of them
## also for IBD of any age, which costs ~1 ms for every pair among the genomes passed on the
## high-transmission tree; recent IBD costs almost nothing. The share of the classes among all
## recurrences is counted too.
##
## How: tskit through extras/scripts/_ibd_recent.py (see there why not ibd_pairs() itself: hours here).
## On every run, CHECK_PAIRS pairs that share a genome go through ibd_pairs(min_span = 0,
## segments = TRUE) as well, and both measures must agree.
##
## Each run's pairs are cached in runs/02_ibd/ (gitignored); delete a file to recompute that run.
## Statistics: means per run, per year and over years 21-50; median and range over seeds.
## Writes extras/results/generation_interval.tsv, ibd_yearly.tsv (run, year, group, measure),
## ibd_equilibrium.tsv (level, group, measure: years 21-50), ibd_drift.tsv (years 21-35 against
## 36-50) and recurrence_classes.tsv (run, year, class).

source("scripts/_common.R")
mfw_attach()
RESULTS_DIR <- file.path(MFW_REPO, "extras", "results")      # an extra: not in the supplement
suppressPackageStartupMessages(library(data.table))
t_start <- Sys.time()

LEVELS <- c(low = 0.07, moderate = 0.08, high = 0.10)       # 04_benchmarks.R's LONG_LEVELS
RUN_DAYS <- 18250L                                          # the 50-year runs
WINDOW <- c(7301L, 18250L)                                  # years 21-50, as in 02_equilibrium.R
HALVES <- list(c(21L, 35L), c(36L, 50L))                    # years
GENERATIONS <- c(1, 2, 4)                                   # cutoffs, in generations
N_BETWEEN <- 60L                                            # cases a year: 1770 pairs
N_WITHIN <- 100L                                            # pairs a year and class, recent IBD
N_WITHIN_ALL_AGE <- 10L                                     # ... of them also of any age
CHECK_PAIRS <- 20L
RELATED <- 0.5                                              # the share of pairs with IBD >= this
CLASSES <- c("relapse, same lineage", "relapse, other lineage", "reinfection", "recrudescence")
LONG_DIR <- file.path(RUNS_DIR, "04_benchmarks", "long")
CACHE_DIR <- file.path(RUNS_DIR, "extras", "ibd_recency")
say <- function(...) message(format(Sys.time(), "%H:%M:%S  "), ...)
write_res <- function(x, name) {
  f <- file.path(RESULTS_DIR, name); fwrite(x, f, sep = "\t"); say("wrote ", sub(paste0(MFW_REPO, "/"), "", f, fixed = TRUE))
  invisible(x)
}
year_of <- function(tick) (tick - 1L) %/% 365L + 1L

## ---- the runs --------------------------------------------------------------------------------
if (!dir.exists(LONG_DIR)) stop("no ", LONG_DIR, ": run scripts/04_benchmarks.R first.", call. = FALSE)
g <- load_grid(LONG_DIR, params = "all")[SIM_DAYS == RUN_DAYS & round(BITING_RATE, 4) %in% LEVELS]
g[, level := factor(names(LEVELS)[match(round(BITING_RATE, 4), LEVELS)], names(LEVELS))]
if (nrow(g) != 9L || !all(g$ok)) stop("expected 9 finished 50-year runs in ", LONG_DIR, ", found ", sum(g$ok), ".", call. = FALSE)
if (any(!is.na(g$extinct_tick))) stop("a 50-year run died out: ", paste(g$set[!is.na(g$extinct_tick)], collapse = ", "), call. = FALSE)
setorder(g, level, seed)
reticulate::py_require(c("tskit>=1.0", "numpy"))             # what malariafwd declares (R/python.R)
if (!tskit_available()) stop("Python with tskit is needed: see setup.R.", call. = FALSE)
py <- reticulate::import_from_path("_ibd_recent", path = file.path(MFW_REPO, "extras", "scripts"), convert = TRUE)
dir.create(CACHE_DIR, showWarnings = FALSE, recursive = TRUE)

## ---- each run's events: the generation interval, the pairs, the recurrence classes --------------
## weighted quantile: a link's weight is the share of its target case it stands for
wq <- function(x, w, p) { o <- order(x); x[o][which(cumsum(w[o]) / sum(w) >= p)[1]] }
say("reading the events of ", nrow(g), " runs")
ev_out <- lapply(seq_len(nrow(g)), function(i) {
  ev <- load_events(g$outdir[i])
  lk <- transmission_links(ev)[target_tick >= WINDOW[1] & target_tick <= WINDOW[2]][, gi := target_tick - source_tick]
  gi <- rbind(lk[, .(kind = "all", share = 1, median = wq(gi, weight, 0.5), mean = weighted.mean(gi, weight))],
              lk[, .(share = sum(weight) / lk[, sum(weight)], median = wq(gi, weight, 0.5), mean = weighted.mean(gi, weight)), by = kind])
  set.seed(g$seed[i])
  cs <- classify_cases(ev)[tick >= 1L & tick <= RUN_DAYS][, year := year_of(tick)]
  bs <- cs[, .SD[sample.int(.N, min(.N, N_BETWEEN))], by = year]
  bp <- bs[, { p <- CJ(i = seq_len(.N), j = seq_len(.N))[i < j]
               .(a = pedigree_id[p$i], b = pedigree_id[p$j], other_host = human_id[p$i] != human_id[p$j]) }, by = year][other_host == TRUE]
  bp[, `:=`(group = "between hosts", all_age = TRUE, days_since = NA_integer_, other_host = NULL)]
  rc <- recurrences(ev, prior = "previous")[tick <= RUN_DAYS][, year := year_of(tick)]
  rc[, group := fcase(origin == "relapse" & lineage_id == prior_lineage_id, CLASSES[1], origin == "relapse", CLASSES[2],
                      origin == "recrudescence", CLASSES[4], default = CLASSES[3])]
  wp <- rc[, .SD[sample.int(.N, min(.N, N_WITHIN))], by = .(year, group)]
  wp[, all_age := seq_len(.N) <= N_WITHIN_ALL_AGE, by = .(year, group)]
  wp <- wp[, .(year, a = prior_pedigree_id, b = pedigree_id, group, all_age, days_since = as.integer(days_since))]
  list(gi = cbind(g[i, .(level, seed)], gi), pairs = rbind(bp, wp, use.names = TRUE),
       classes = cbind(g[i, .(level, seed)], rc[, .N, keyby = .(year, class = group)]))
})
gi <- rbindlist(lapply(ev_out, `[[`, "gi"))
write_res(gi, "generation_interval.tsv")
GEN_DAYS <- round(median(gi[kind == "all", mean]), -1)
CUTOFFS <- GEN_DAYS * GENERATIONS
MEASURES <- c("any age", sprintf("recent, %g generation%s (%g d)", GENERATIONS, ifelse(GENERATIONS == 1, "", "s"), CUTOFFS))
say(sprintf("generation interval: mean %.0f days (median over runs; runs %.0f-%.0f) -> cutoffs %s days", median(gi[kind == "all", mean]),
            min(gi[kind == "all", mean]), max(gi[kind == "all", mean]), paste(CUTOFFS, collapse = ", ")))
write_res(rbindlist(lapply(ev_out, `[[`, "classes")), "recurrence_classes.tsv")

## ---- each run's IBD (cached) -----------------------------------------------------------------
SETTINGS <- list(N_BETWEEN = N_BETWEEN, N_WITHIN = N_WITHIN, N_WITHIN_ALL_AGE = N_WITHIN_ALL_AGE, CUTOFFS = CUTOFFS)
ibd_run <- function(i) {
  cache <- file.path(CACHE_DIR, paste0(basename(g$outdir[i]), ".rds"))
  if (file.exists(cache)) { x <- readRDS(cache); if (identical(x$settings, SETTINGS)) return(x$pairs) }
  t0 <- Sys.time()
  p <- copy(ev_out[[i]]$pairs)
  tf <- trees_path(load_run(g$outdir[i]))
  r <- py$pair_ibd(tf, p$a, p$b, p$year, p$year * 10L + (p$group != "between hosts"), p$all_age, CUTOFFS, TRUE)
  if (length(r$missing)) stop(length(r$missing), " sampled genomes are not in ", tf, call. = FALSE)
  rec <- matrix(r$recent, ncol = length(CUTOFFS))
  p[, ibd_any := r$ibd]
  for (k in seq_along(CUTOFFS)) set(p, j = paste0("ibd_", CUTOFFS[k]), value = rec[, k])
  ## against ibd_pairs(): the between-host pairs of year 40 with its lowest genome, one tskit pass
  u <- p[group == "between hosts" & year == 40L, min(a, b)]
  st <- p[group == "between hosts" & year == 40L & (a == u | b == u)][seq_len(min(.N, CHECK_PAIRS))][, `:=`(a = pmin(a, b), b = pmax(a, b))]
  x <- ibd_pairs(g$outdir[i], pairs = st[, .(a, b)], min_span = 0, segments = TRUE)
  chk <- x$pairs[st, on = .(a, b)]
  for (k in seq_along(CUTOFFS))
    chk[x$segments[depth <= CUTOFFS[k], .(s = sum(length) / x$sequence_length), by = .(a, b)], on = .(a, b), (paste0("pkg_", CUTOFFS[k])) := i.s]
  diff <- c(chk[, abs(fcoalesce(ibd, 0) - ibd_any)],
            unlist(lapply(CUTOFFS, function(k) abs(fcoalesce(chk[[paste0("pkg_", k)]], 0) - chk[[paste0("ibd_", k)]]))))
  if (nrow(chk) < 2L || anyNA(diff) || max(diff) > 1e-9)
    stop("IBD from _ibd_recent.py differs from ibd_pairs() on ", basename(g$outdir[i]), " (max ", signif(max(diff), 3), ")", call. = FALSE)
  saveRDS(list(settings = SETTINGS, pairs = p), cache)
  say(sprintf("  %s seed %d: %d pairs in %.1f min; %d checked against ibd_pairs()", g$level[i], g$seed[i], nrow(p),
              as.numeric(Sys.time() - t0, units = "mins"), nrow(chk)))
  p
}
say("IBD of ", nrow(g), " runs (cached in ", sub(paste0(MFW_REPO, "/"), "", CACHE_DIR, fixed = TRUE), ")")
pr <- rbindlist(lapply(seq_len(nrow(g)), function(i) cbind(g[i, .(level, seed)], ibd_run(i))))

## ---- summaries -------------------------------------------------------------------------------
pl <- melt(pr, id.vars = c("level", "seed", "year", "group", "a", "b", "all_age", "days_since"),
           measure.vars = c("ibd_any", paste0("ibd_", CUTOFFS)), variable.name = "measure", variable.factor = FALSE)[!is.na(value)]
pl[, measure := factor(MEASURES[match(measure, c("ibd_any", paste0("ibd_", CUTOFFS)))], MEASURES)]
pl[, group := factor(group, c("between hosts", CLASSES))]
stat <- function(v) list(pairs = length(v), mean = mean(v), related = mean(v >= RELATED))
yearly <- pl[, stat(value), keyby = .(level, seed, year, group, measure)]
write_res(yearly, "ibd_yearly.tsv")

## years 21-50: per run over the window, then median and range over seeds
win <- pl[year >= year_of(WINDOW[1]) & year <= year_of(WINDOW[2]), stat(value), keyby = .(level, seed, group, measure)]
eq <- win[, .(seeds = .N, pairs = sum(pairs), mean = median(mean), mean_min = min(mean), mean_max = max(mean),
              related = median(related), related_min = min(related), related_max = max(related)), keyby = .(level, group, measure)]
write_res(eq, "ibd_equilibrium.tsv")

## settled? years 21-35 against 36-50, seed by seed, between hosts
hv <- rbindlist(lapply(seq_along(HALVES), function(h)
  pl[group == "between hosts" & year >= HALVES[[h]][1] & year <= HALVES[[h]][2], .(half = h, mean = mean(value)), by = .(level, seed, measure)]))
dr <- dcast(hv, level + seed + measure ~ half, value.var = "mean")[, change := `2` / `1` - 1]
drift <- dr[, .(first = median(`1`), second = median(`2`), change.median = median(change), change.min = min(change),
                change.max = max(change), drifting = all(change > 0.1) || all(change < -0.1)), keyby = .(level, measure)]
write_res(drift, "ibd_drift.tsv")

## ---- report ------------------------------------------------------------------------------------
f3 <- function(m, lo, hi) sprintf("%.3f (%.3f-%.3f)", m, lo, hi)
cat(sprintf("\nGeneration interval %g days; years 21-50, median (range) over seeds of each run's mean IBD\n", GEN_DAYS))
show <- eq[, .(v = f3(mean, mean_min, mean_max)), by = .(group, measure, level)]
print(dcast(show, group + measure ~ level, value.var = "v"), row.names = FALSE)
cat(sprintf("\nShare of pairs with IBD >= %g, median (range) over seeds\n", RELATED))
print(dcast(eq[, .(v = f3(related, related_min, related_max)), by = .(group, measure, level)], group + measure ~ level, value.var = "v"),
      row.names = FALSE)
cat("\nBetween hosts, mean IBD, years 21-35 -> 36-50, median change over seeds (* = every seed moved the same way by >10%):\n")
print(dcast(drift[, .(level, measure, v = sprintf("%.3f -> %.3f (%+.0f%%)%s", first, second, 100 * change.median, fifelse(drifting, "*", "")))],
            measure ~ level, value.var = "v"), row.names = FALSE)
say("done in ", round(as.numeric(Sys.time() - t_start, units = "mins"), 1), " min")
