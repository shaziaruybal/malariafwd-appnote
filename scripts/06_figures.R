## 06_figures.R -- the supplement's figures from the results tables. Runs nothing, reads results/*.tsv,
## writes figures/*.png. Figure S2 is drawn by 03_representative_run.R, from the runs.
##
##   fig_s1.png  hypnozoite fate and IBD segment lengths, expected and simulated (results/table_s2.tsv,
##               from 02_validation.R)
##   fig_s3.png  runtime, SLiM peak memory and disk per run with population size and duration, and the
##               representative run (results/bench_grid_summary.tsv, bench_representative_summary.tsv,
##               from 04_benchmarks.R parts A and R)
##   fig_s4.png  the same at 10, 25 and 50 years and three transmission levels
##               (results/bench_long_summary.tsv, from 04_benchmarks.R part A3)
##   fig_s5.png  RETAIN_FULL_HISTORY = FALSE against the full history, each seed (results/bench_retain_runs.tsv,
##               from 04_benchmarks.R part C)
##   fig_s6.png  relapse fractions under detection (A) and with masked relapses left out (B)
##               (results/representative_run_seeds.tsv from 03_representative_run.R; results/calibrate_nu_runs.tsv
##               from 05_calibration.R)
##
## Points are medians over seeds and bars their range, except where a caption says otherwise.

source("scripts/_common.R")
source("scripts/_figstyle.R")
OUTF <- file.path(MFW_REPO, "figures")
save <- function(p, name, w, h) save_fig(p, OUTF, name, w, h)
log2_hosts <- scale_x_continuous(trans = "log2", breaks = c(100, 200, 400, 800))

## ---- Figure S1: verification of hypnozoite fate and recombination ------------------------------------
s2 <- res("table_s2.tsv")
S1 <- c("Activation without latency" = "Activation,\nno latency",
        "Activation after two stages" = "Activation,\ntwo latency stages",
        "IBD segment length, same oocyst (Mb)" = "Two products of\none oocyst",
        "IBD segment length, parent and product (Mb)" = "Product and\nits parent")
f1 <- melt(s2[row %in% names(S1), .(row, expected, observed)], id.vars = "row", variable.name = "what")
f1[, `:=`(panel = ifelse(grepl("^Activation", row), "Activation per resolved hypnozoite (%)",
                         "Mean length per shared segment (Mb)"),
          row = factor(S1[row], S1),
          value = ifelse(grepl("^Activation", row), 100 * value, value),
          what = factor(c(expected = "Analytical expectation", observed = "Simulation")[as.character(what)],
                        c("Analytical expectation", "Simulation")))]
p_s1 <- ggplot(f1, aes(row, value, shape = what, group = what)) +   # side by side, so neither hides the other
  geom_point(size = 2.4, stroke = 0.7, colour = SINGLE, position = position_dodge(width = 0.35)) +
  facet_wrap(~panel, scales = "free", nrow = 1) +
  scale_shape_manual(NULL, values = c(1, 16)) +
  expand_limits(y = 0) + scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = NULL, y = NULL) + theme(panel.grid.major.x = element_blank())
save(p_s1, "fig_s1.png", 6, 2.8)

## ---- Figure S3: scaling with population size and duration (04_benchmarks.R parts A and R) -----------------
M1 <- c(elapsed_s = "Runtime (s)", slim_rss_mb = "SLiM peak memory (MB)", run_mb = "Disk per run (MB)")
g <- long(res("bench_grid_summary.tsv"), names(M1), M1, c("N_HOSTS", "SIM_DAYS"))
g[, years := factor(SIM_DAYS %/% 365L)]
rep <- long(res("bench_representative_summary.tsv"), names(M1), M1, "set")
rep[, N_HOSTS := 200 / 1.12]                                  # beside the 200-host column
for (d in list(g, rep)) d[, measure := factor(measure, M1)]
p_s3 <- ggplot(g, aes(N_HOSTS, med, colour = years)) +
  geom_line(aes(group = years), linewidth = 0.5) +
  geom_linerange(aes(ymin = lo, ymax = hi), linewidth = 0.5) +
  geom_point(size = 1.6) +
  geom_linerange(data = rep, aes(N_HOSTS, ymin = lo, ymax = hi), colour = REP_COL, linewidth = 0.5, inherit.aes = FALSE) +
  geom_point(data = rep, aes(N_HOSTS, med, fill = "representative run, 3 y"), shape = 23, size = 2.2,
             colour = "white", stroke = 0.4, inherit.aes = FALSE) +
  facet_wrap(~measure, scales = "free_y", nrow = 1) +
  log2_hosts + scale_y_log10(labels = scales::label_number(big.mark = ",", drop0trailing = TRUE)) +
  scale_colour_manual("Simulated years", values = YEARS) +
  scale_fill_manual(NULL, values = REP_COL) +
  labs(x = "Hosts (mosquitoes = 2 x hosts)", y = NULL)
save(p_s3, "fig_s3.png", 7, 2.9)

## ---- Figure S4: long runs at three transmission levels (04_benchmarks.R part A3) --------------------------
ls <- res("bench_long_summary.tsv")
rates <- unique(ls[, .(level, BITING_RATE)])
level_lab <- stats::setNames(sprintf("%s (%s)", names(LEVEL), rates$BITING_RATE[match(names(LEVEL), rates$level)]),
                             names(LEVEL))
M5 <- c(elapsed_s = "Runtime (s)", slim_rss_mb = "SLiM peak memory (MB)", run_mb = "Disk per run (MB)")
l5 <- long(ls, names(M5), M5, c("level", "years"))
l5[, `:=`(measure = factor(measure, M5), level = factor(level, names(LEVEL)))]
p_s4 <- ggplot(l5[!is.na(med)], aes(years, med, colour = level)) +
  geom_line(linewidth = 0.5) +
  geom_linerange(aes(ymin = lo, ymax = hi), linewidth = 0.5) +
  geom_point(size = 1.6) +
  facet_wrap(~measure, scales = "free_y", nrow = 1) +
  scale_x_continuous(trans = "log10", breaks = sort(unique(ls$years))) +
  scale_y_log10(labels = scales::label_number(big.mark = ",", drop0trailing = TRUE)) +
  scale_colour_manual("Transmission (biting rate)", values = LEVEL, labels = level_lab, breaks = names(LEVEL)) +
  labs(x = "Simulated years (400 hosts)", y = NULL)
save(p_s4, "fig_s4.png", 7, 2.9)

## ---- Figure S5: RETAIN_FULL_HISTORY (04_benchmarks.R part C) ----------------------------------------------
rt <- res("bench_retain_runs.tsv")
rt[, `:=`(retain = factor(ifelse(arm == "full_history", "TRUE", "FALSE"), c("TRUE", "FALSE")),
          slim_rss_mb = slim_max_rss_bytes / 1e6, trees_mb = trees_bytes / 1e6, run_mb = run_bytes / 1e6,
          held_pct = 100 * onsets_held_frac, held91_pct = 100 * onsets_last_91d_held_frac)]
M4 <- c(elapsed_s = "Runtime (s)", slim_rss_mb = "SLiM peak memory (MB)", trees_mb = "Tree sequence (MB)",
        run_mb = "Disk per run (MB)", held_pct = "Onsets in the tree (%)",
        held91_pct = "Onsets in the tree,\nlast 91 days (%)")
r4 <- melt(rt[, c("retain", "seed", names(M4)), with = FALSE], id.vars = c("retain", "seed"), variable.name = "measure")
r4[, measure := factor(M4[as.character(measure)], M4)]
p_s5 <- ggplot(r4, aes(retain, value)) +
  stat_summary(fun = median, geom = "crossbar", width = 0.45, linewidth = 0.3, colour = "grey30") +
  geom_point(colour = SINGLE, size = 1.6, position = position_jitter(width = 0.08, height = 0, seed = 1)) +
  facet_wrap(~measure, scales = "free_y", nrow = 2) +
  expand_limits(y = 0) + scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = "RETAIN_FULL_HISTORY", y = NULL)
save(p_s5, "fig_s5.png", 6, 3.8)

## ---- Figure S6: how observation changes the estimated contribution of relapses -----------------------
rs <- res("representative_run_seeds.tsv")
cal <- res("calibrate_nu_runs.tsv")[nu == 3]
six <- rbind(
  melt(rs[, .(seed, `All eligible onsets` = relapse_share_true, `Detected onsets` = relapse_share_detected)],
       id.vars = "seed", variable.name = "count")[, panel := "Differential detection"],
  melt(cal[, .(seed, `All acquisitions` = relapse_frac, `Masked relapses\nleft out` = relapse_frac_unmasked)],
       id.vars = "seed", variable.name = "count")[, panel := "Masking"])
s6 <- six[, .(mean = 100 * mean(value), lo = 100 * min(value), hi = 100 * max(value), seeds = .N), by = .(panel, count)]
s6[, count := factor(as.character(count), rev(unique(as.character(count))))]
six_panel <- function(d) ggplot(d, aes(mean, count)) +
  geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 0.5, colour = SINGLE) +
  geom_point(size = 2.2, colour = SINGLE) +
  scale_x_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Relapse fraction (%)", y = NULL) + theme(panel.grid.major.y = element_blank())
save((six_panel(s6[panel == "Differential detection"]) + labs(x = NULL)) / six_panel(s6[panel == "Masking"]) +
       plot_annotation(tag_levels = "A"), "fig_s6.png", 5, 2.8)
fwrite(s6, file.path(RESULTS_DIR, "fig_s6.tsv"), sep = "\t")
message("wrote results/fig_s6.tsv")
print(s6)
