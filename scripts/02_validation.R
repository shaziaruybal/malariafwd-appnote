## 02_validation.R -- Table S2 and the numbers Figure S1 plots (Supplementary Note S2), regenerated
## from the pinned v0.1.0 build rather than copied from the package's VALIDATION.md.
##
##   Rscript scripts/02_validation.R            # about 2 min; a second call reads the cache
##
## 1. The three reservoir and clearance checks of tests/testthat/test-run.R, at the test's own
##    settings and seeds, with their counts kept (the test asserts them but prints nothing) and the
##    test's own tolerance asserted here:
##      activation without latency   120 hosts, 240 mosquitoes, biting 0.12, 365 days, seed 2
##      activation after two stages  300 imports on day 2, no founders, 10 mosquitoes biting at 1e-6,
##                                   K_LATENCY 2, DELTA_LATENCY 1/100, chromosome 1 only, set for
##                                   1,500 days (it ends once every hypnozoite has resolved), seed 3
##      duration of patency          1,000 founder hosts with a lineage each, MEAN_BLOOD_STAGE_DURATION
##                                   2, one mosquito biting at 1e-6, 40 days, seed 6
## 2. The package's validation scripts, each in its own R process from the installed v0.1.0
##    (system.file("validation", ...)). Each exits with status 1 if any of its checks fails; this
##    script stops if one does, and reads Table S2's numbers from what they print:
##      audit_events_and_ibd.R      relapse-to-origin IBD and founder-pair IBD, in three
##                                  configurations (all seed 1)
##      check_parameters.R          NU_HYPNOZOITE_BATCH = 0 gives no relapse
##      audit_arg_junctions.R       segment lengths two products of one oocyst share (seed 7)
##      audit_arg_recombination.R   segment lengths a product shares with its parent (seed 7)
## 3. tests/testthat/test-run.R itself, from upstream/ (the v0.1.0 source), against the installed
##    package: every test must pass.
##
## Writes results/table_s2.tsv (one row per line of Table S2: expected, observed, n, setting) and
## results/validation_checks.tsv (each script's passes and failures).
## Caches: part 1's runs under runs/02_validation/tests/ (run_grid(), keyed by the model), the output
## of each script in part 2 and 3 under runs/02_validation/logs/ (delete a log to rerun its script).

source("scripts/_common.R")
mfw_attach()
suppressPackageStartupMessages(library(data.table))
OUT <- file.path(RUNS_DIR, "02_validation")
LOGS <- file.path(OUT, "logs")
dir.create(LOGS, recursive = TRUE, showWarnings = FALSE)
say <- function(...) message(format(Sys.time(), "%H:%M:%S  "), ...)

## ---- 1. the reservoir and clearance checks of test-run.R ---------------------------------------------
TESTS <- list(
  activation = list(seed = 2L, p = vivax_params(N_HOSTS = 120, N_MOSQ = 240, BITING_RATE = 0.12,
                                                LAMBDA_SPOROZOITES = 2.0, SIM_DAYS = 365)),
  latency = list(seed = 3L, p = vivax_params(N_HOSTS = 300, N_MOSQ = 10, BITING_RATE = 1e-6, SIM_DAYS = 1500,
                                             N_FOUNDER_HOSTS = 0, IMPORT_TICK = 2, N_IMPORTS = 300,
                                             K_LATENCY = 2L, DELTA_LATENCY = 1 / 100, CHROMOSOMES = "1")),
  duration = list(seed = 6L, p = vivax_params(N_HOSTS = 1000, N_FOUNDER_HOSTS = 1000, N_FOUNDER_LINEAGES = 1000,
                                              N_MOSQ = 1, BITING_RATE = 1e-6, MEAN_BLOOD_STAGE_DURATION = 2,
                                              SIM_DAYS = 40)))
say("1. the reservoir and clearance checks of test-run.R")
tdir <- vapply(names(TESTS), function(t) {
  g <- run_grid(stats::setNames(list(TESTS[[t]]$p), t), seeds = TESTS[[t]]$seed,
                outdir_base = file.path(OUT, "tests"))
  if (!all(g$ok)) stop("the ", t, " run failed", call. = FALSE)
  g$outdir
}, "")
resolved <- function(dir) {
  ev <- load_events(dir)
  c(act = ev[event_type == "hypnozoite_activation", sum(n_hypnozoites)],
    died = ev[event_type == "hypnozoite_clearance", sum(n_hypnozoites)])
}
a <- 1 / 170; mu <- 1 / 442; d <- 1 / 100
stage <- d * (1 - mu) / (1 - (1 - mu) * (1 - d))
r1 <- resolved(tdir[["activation"]]); r2 <- resolved(tdir[["latency"]])
ev3 <- load_events(tdir[["duration"]])
dur <- merge(ev3[event_type == "vh_inoculation_seed", .(pedigree_id, t0 = tick)],
             ev3[event_type == "human_clearance", .(pedigree_id, t1 = tick)], by = "pedigree_id")
## the tests' own tolerances (expect_equal()'s is relative)
stopifnot(sum(r1) >= 200, abs(r1[["act"]] / sum(r1) / (a / (a + mu)) - 1) < 0.06,
          sum(r2) > 600, abs(r2[["act"]] / sum(r2) / (stage^2 * a / (a + mu)) - 1) < 0.05 / 0.48,
          nrow(dur) > 900, abs(mean(dur$t1 - dur$t0) - 2) < 0.15)
lat_end <- max(load_state(tdir[["latency"]])$tick)

## ---- 2 and 3. the validation scripts and the tests, each in its own process ---------------------------
## its output, from the cache or a fresh run; stops unless it ended with status 0
run_logged <- function(name, code) {
  log <- file.path(LOGS, paste0(name, ".log"))
  if (!file.exists(log)) {
    say("running ", name)
    t0 <- Sys.time()
    st <- system2(file.path(R.home("bin"), "Rscript"), c("-e", shQuote(code)), stdout = paste0(log, ".part"),
                  stderr = paste0(log, ".part"))
    if (st != 0L) stop(name, " exited with status ", st, "; see ", log, ".part", call. = FALSE)
    cat(sprintf("\n[exit status 0, %.1f min]\n", as.numeric(Sys.time() - t0, units = "mins")),
        file = paste0(log, ".part"), append = TRUE)
    file.rename(paste0(log, ".part"), log)
  } else say(name, ": from ", sub(paste0(MFW_REPO, "/"), "", log, fixed = TRUE))
  readLines(log, warn = FALSE)
}
pre <- 'source("scripts/_common.R"); mfw_attach(); '
SCRIPTS <- c("audit_events_and_ibd.R", "check_parameters.R", "audit_arg_junctions.R", "audit_arg_recombination.R")
say("2. the package's validation scripts")
logs <- stats::setNames(lapply(SCRIPTS, function(s) run_logged(sub("\\.R$", "", s), paste0(pre,
  sprintf('source(system.file("validation", "%s", package = "malariafwd", lib.loc = MFW_LIB))', s)))), SCRIPTS)
say("3. tests/testthat/test-run.R")
logs[["test-run.R"]] <- run_logged("test-run", paste0(pre,
  '.libPaths(c(MFW_LIB, .libPaths())); ',
  'r <- as.data.frame(testthat::test_file(file.path(MFW_UPSTREAM, "tests", "testthat", "test-run.R"), ',
  'package = "malariafwd", load_package = "installed", reporter = "summary")); ',
  'cat(sprintf("\\nTESTS %d tests, %d expectations passed, %d failed, %d skipped, %d errors\\n", nrow(r), ',
  'sum(r$passed), sum(r$failed), sum(r$skipped), sum(r$error))); ',
  'if (sum(r$failed) + sum(r$error) > 0) quit(status = 1)'))

## the numbers each script prints, one pattern each
grab <- function(lines, pattern, n = NA) {
  x <- regmatches(lines, regexec(pattern, lines))
  x <- x[lengths(x) > 0]
  if (!length(x) || (!is.na(n) && length(x) != n))
    stop("expected ", if (is.na(n)) "a" else n, " line(s) matching ", pattern, call. = FALSE)
  t(vapply(x, function(m) m[-1], character(length(x[[1]]) - 1L)))
}
tot <- function(lines) {
  m <- grab(lines, "([0-9]+) passed, ([0-9]+) failed", 1)
  c(passed = as.integer(m[1]), failed = as.integer(m[2]))
}
ev_l <- logs[["audit_events_and_ibd.R"]]
rel <- grab(ev_l, "relapse-to-origin IBD == 1 \\(clonal\\) +min ([0-9.]+) over ([0-9]+) relapses", 3)
fnd <- grab(ev_l, "distinct FOUNDER lineages are unrelated .* max ([0-9.]+) over ([0-9]+) pairs", 3)
cfg <- grab(ev_l, "^=+ +([a-z_]+) +=+$", 3)[, 1]
nu0 <- grab(logs[["check_parameters.R"]], "NU_HYPNOZOITE_BATCH = 0 -> no relapses at all +([0-9]+) relapses", 1)
jn <- grab(logs[["audit_arg_junctions.R"]],
           "^ +mean ([0-9.]+) \\+/- ([0-9.]+) Mb .* \\| expected L/\\(14 \\+ 2rL\\) = ([0-9.]+) Mb", 1)
jn_n <- grab(logs[["audit_arg_junctions.R"]], "\\(([0-9]+) pairs from ([0-9]+) oocysts", 1)
rc <- grab(logs[["audit_arg_recombination.R"]],
           "segments a product, mean ([0-9.]+) Mb \\| closed form [0-9.]+, L/\\(14 \\+ rL\\) = ([0-9.]+) Mb", 1)
rc_n <- grab(logs[["audit_arg_recombination.R"]], "\\(([0-9]+) products, one per oocyst", 1)

## the analytical expectations, from the package's own map (the 14 chromosomes of a full-genome run)
## and default crossover rate (RECOMB_RATE <= 0 means the map rate, 7.4e-7 per bp)
cm <- chrom_map(tdir[["activation"]])
L <- sum(cm$length); n_chr <- nrow(cm)
r <- vivax_params()$RECOMB_RATE; if (r <= 0) r <- 7.4e-7
tab <- rbindlist(list(
  data.table(row = "Activation without latency", expected = a / (a + mu), observed = r1[["act"]] / sum(r1),
             n = sprintf("%d of %d resolved", r1[["act"]], sum(r1)),
             setting = "test-run.R: 120 hosts, 240 mosquitoes, biting 0.12, 365 days, seed 2"),
  data.table(row = "Activation after two stages", expected = stage^2 * a / (a + mu), observed = r2[["act"]] / sum(r2),
             n = sprintf("%d of %d resolved", r2[["act"]], sum(r2)),
             setting = sprintf("test-run.R: 300 imports on day 2, no onward transmission, chromosome 1, K_LATENCY 2, DELTA_LATENCY 1/100; ended on day %d of 1,500, seed 3", lat_end)),
  data.table(row = "No reservoir (nu = 0)", expected = 0, observed = as.numeric(nu0[1]),
             n = "relapses", setting = "check_parameters.R: 80 hosts, 160 mosquitoes, biting 0.10, 400 days, 10 founders, one oocyst and one genotype, seed 1"),
  data.table(row = "Duration of patency (days)", expected = 2, observed = mean(dur$t1 - dur$t0),
             n = sprintf("%d founder clones", nrow(dur)),
             setting = "test-run.R: 1,000 founder hosts, one lineage each, MEAN_BLOOD_STAGE_DURATION 2, 40 days, seed 6"),
  data.table(row = "IBD segment length, same oocyst (Mb)", expected = L / (n_chr + 2 * r * L) / 1e6,
             observed = as.numeric(jn[1]),
             n = sprintf("%s pairs from %s oocysts (+/- %s Mb)", jn_n[1], jn_n[2], jn[2]),
             setting = "audit_arg_junctions.R: 120 hosts, 240 mosquitoes, biting 0.14, 500 days, 20 founders / 12 lineages, seed 7"),
  data.table(row = "IBD segment length, parent and product (Mb)", expected = L / (n_chr + r * L) / 1e6,
             observed = as.numeric(rc[1]), n = sprintf("%s products", rc_n[1]),
             setting = "audit_arg_recombination.R: as audit_arg_junctions.R; tested by a KS test against the map and crossovers per product"),
  data.table(row = "Relapse and its source hypnozoite (genome-wide IBD)", expected = 1,
             observed = min(as.numeric(rel[, 1])), n = sprintf("%s relapses", paste(rel[, 2], collapse = ", ")),
             setting = sprintf("audit_events_and_ibd.R: 80 hosts, 160 mosquitoes, 400 days, 8 founder lineages; configurations %s, all seed 1",
                               paste(cfg, collapse = ", "))),
  data.table(row = "Distinct founder lineages (maximum genome-wide IBD)", expected = 0,
             observed = max(as.numeric(fnd[, 1])), n = sprintf("%s pairs in each audit", paste(unique(fnd[, 2]), collapse = ", ")),
             setting = "audit_events_and_ibd.R, as above")))
## the values Table S2 quotes, to the digits it quotes them
QUOTED <- c(0.722, 0.480, 0, 2.00, 0.49, 0.76, 1, 0)
QUOTED_OBS <- c(0.699, 0.501, 0, 2.02, 0.48, 0.78, 1, 0)
tab[, `:=`(quoted_expected = QUOTED, quoted_observed = QUOTED_OBS)]
dig <- c(3, 3, 0, 2, 2, 2, 3, 3)
tab[, matches_quote := round(expected, dig) == round(QUOTED, dig) & round(observed, dig) == round(QUOTED_OBS, dig)]
if (!all(tab$matches_quote)) {
  print(tab[matches_quote == FALSE])
  stop("Table S2 quotes a number these runs do not give (above)", call. = FALSE)
}
fwrite(tab, file.path(RESULTS_DIR, "table_s2.tsv"), sep = "\t")
say("wrote results/table_s2.tsv")

checks <- rbindlist(lapply(names(logs), function(s) {
  if (s == "test-run.R") {
    m <- grab(logs[[s]], "TESTS ([0-9]+) tests, ([0-9]+) expectations passed, ([0-9]+) failed, ([0-9]+) skipped", 1)
    data.table(script = s, passed = as.integer(m[2]), failed = as.integer(m[3]), skipped = as.integer(m[4]))
  } else data.table(script = s, t(tot(logs[[s]])), skipped = NA_integer_)
}))
checks[, `:=`(malariafwd = MFW_VERSION, commit = MFW_TAG_COMMIT)]
fwrite(checks, file.path(RESULTS_DIR, "validation_checks.tsv"), sep = "\t")
say("wrote results/validation_checks.tsv")
print(tab[, .(row, expected = signif(expected, 3), observed = signif(observed, 3), n)], row.names = FALSE)
print(checks)
