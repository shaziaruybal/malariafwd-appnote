## extras/scripts/05_figures.R (not in the supplement; run from the repo root) -- figures of the
## extras' results. Reads extras/results/*.tsv (and the supplement's results/ where an extra builds on a
## supplement table), runs nothing, and writes extras/figures/*.png:
##
##   parallel_speedup.png    speedup and where each run's wall clock went, by worker count
##                        (01_bench_extras.R part E)
##   ibd_cost.png         ibd_pairs() time and peak memory by number of genomes (part B), and over every
##                        clone onset of each representative run (scripts/04_benchmarks.R part R)
##   long_run_prevalence.png  prevalence by year in each 50-year run, by transmission level
##                        (scripts/04_benchmarks.R part A3)
##   equilibrium_metrics.png derived metrics over years 21-50 of the 50-year runs, per seed, by level
##                        (02_equilibrium.R)
##   ibd_recency.png IBD between hosts by year, and between and within hosts over years 21-50, of
##                        any age and recent (03_ibd_recency.R)
##
## Every point is a median over seeds, its bar the range (or each seed, where shown). Sizes in MB.

source("scripts/_common.R")
source("scripts/_figstyle.R")
RES_DIRS <- c(file.path(MFW_REPO, "extras", "results"), RESULTS_DIR)
OUTF <- file.path(MFW_REPO, "extras", "figures")
save <- function(p, name, w, h) save_fig(p, OUTF, name, w, h)

## ---- fig 2: parallel -----------------------------------------------------------------------------
SET <- c(default = "default setting", calibrated = "calibrated setting")
pe <- res("bench_parallel_summary.tsv")
pe[, setting := factor(SET[setting], SET)]
p2a <- ggplot(pe, aes(workers, speedup, colour = setting)) +
  geom_abline(intercept = 0, slope = 1, colour = REFLINE, linewidth = 0.4) +
  annotate("text", x = 2.4, y = 3.7, label = "ideal", colour = REFLINE, size = 2.8) +
  geom_line(linewidth = 0.5) + geom_point(size = 1.6) +
  scale_x_continuous(trans = "log2", breaks = c(1, 2, 4, 8)) +
  scale_y_continuous(trans = "log2", breaks = c(1, 2, 4, 8), limits = c(1, 8)) +
  scale_colour_manual(NULL, values = stats::setNames(SETTING, SET[names(SETTING)])) +
  labs(x = "Workers", y = "Speedup") +
  theme(legend.position = "inside", legend.position.inside = c(0.02, 0.98), legend.justification = c(0, 1),
        legend.background = element_blank(), legend.key.height = unit(9, "pt"))
## where each run's wall clock went, from SLiM's rusage: medians over the 8 seeds of each part
pr <- res("bench_parallel_runs.tsv")
pr[, waiting := slim_real_s - slim_user_s - slim_sys_s]
PART <- c(slim_user_s = "CPU, in SLiM", slim_sys_s = "CPU, in the kernel", waiting = "waiting, off the CPU")
pb <- melt(pr[, lapply(.SD, median), by = .(setting, workers), .SDcols = names(PART)],
           id.vars = c("setting", "workers"), variable.name = "part", value.name = "s")
pb[, `:=`(part = factor(PART[as.character(part)], rev(PART)), setting = factor(SET[setting], SET))]
p2b <- ggplot(pb, aes(factor(workers), s, fill = part)) +
  geom_col(width = 0.7, colour = "white", linewidth = 0.3) +
  facet_wrap(~setting, nrow = 1) +
  scale_fill_manual(NULL, values = stats::setNames(PART_COL, PART), breaks = unname(PART)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.04))) +
  labs(x = "Workers", y = "Wall clock per run (s)")
save(p2a + p2b + plot_layout(widths = c(1, 2.1)) + plot_annotation(tag_levels = "a"), "parallel_speedup.png", 7, 2.9)

## ---- fig 3: IBD ----------------------------------------------------------------------------------
ib <- res("bench_ibd_summary.tsv")
## each representative run, every pair of its clone onsets (part R)
ri <- res("bench_representative_ibd_probes.tsv")[sample == "every clone onset"][, process_rss_mb := process_max_rss_bytes / 1e6]
REP_LAB <- "representative run, every infection"
GRID_LAB <- "400 hosts, 5 y (default setting), sampled genomes"
log2_genomes <- scale_x_continuous(trans = "log2", breaks = ib$n_genomes)
p3a <- ggplot(ib, aes(n_genomes, ibd_s.median, colour = GRID_LAB)) +
  geom_line(linewidth = 0.5) +
  geom_linerange(aes(ymin = ibd_s.min, ymax = ibd_s.max), linewidth = 0.5) +
  geom_point(size = 1.6) +
  geom_point(data = ri, aes(n_genomes, ibd_s, fill = REP_LAB), inherit.aes = FALSE, shape = 23, size = 2.2, colour = "white", stroke = 0.4) +
  log2_genomes + scale_y_log10(labels = scales::label_number(drop0trailing = TRUE)) +
  scale_colour_manual(NULL, values = SINGLE) + scale_fill_manual(NULL, values = REP_COL) +
  labs(x = "Genomes", y = "ibd_pairs() time (s)")
base <- ib$baseline_rss_mb.median[1]
p3b <- ggplot(ib, aes(n_genomes, process_rss_mb.median, colour = GRID_LAB)) +
  geom_hline(yintercept = base, colour = REFLINE, linewidth = 0.4) +
  annotate("text", x = min(ib$n_genomes), y = base, label = "baseline", colour = REFLINE, size = 2.8,
           hjust = 0, vjust = -0.6) +
  geom_line(linewidth = 0.5) +
  geom_linerange(aes(ymin = process_rss_mb.min, ymax = process_rss_mb.max), linewidth = 0.5) +
  geom_point(size = 1.6) +
  geom_point(data = ri, aes(n_genomes, process_rss_mb, fill = REP_LAB), inherit.aes = FALSE, shape = 23, size = 2.2, colour = "white", stroke = 0.4) +
  log2_genomes + expand_limits(y = 0) + scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  scale_colour_manual(NULL, values = SINGLE) + scale_fill_manual(NULL, values = REP_COL) +
  labs(x = "Genomes", y = "Peak memory, R + Python (MB)")
save(p3a + p3b + plot_layout(guides = "collect") + plot_annotation(tag_levels = "a") & theme(legend.position = "bottom"),
     "ibd_cost.png", 7, 3)

## ---- fig 6: prevalence in the long runs at three transmission levels ------------------------------
ls <- res("bench_long_summary.tsv")
rates <- unique(ls[, .(level, BITING_RATE)])
level_lab <- stats::setNames(sprintf("%s (%s)", names(LEVEL), rates$BITING_RATE[match(names(LEVEL), rates$level)]),
                             names(LEVEL))
level_scale <- scale_colour_manual("Transmission (biting rate)", values = LEVEL, labels = level_lab,
                                   breaks = names(LEVEL))
pv <- res("bench_long_prevalence.tsv")[part == "long"]
pv <- pv[SIM_DAYS == max(SIM_DAYS)]                                 # the 50-year runs
pv[, level := factor(rates$level[match(BITING_RATE, rates$BITING_RATE)], names(LEVEL))]
traj <- function(d) ggplot(d, aes(year - 0.5, prevalence, colour = level, group = interaction(level, seed))) +
  geom_line(linewidth = 0.45) + level_scale +
  scale_y_continuous(limits = c(0, 1), expand = expansion(mult = c(0, 0.02))) + labs(x = "Year", y = "Prevalence")
p6a <- traj(pv[year <= 10]) + scale_x_continuous(breaks = seq(0, 10, 2), expand = expansion(mult = 0.01))
p6b <- traj(pv) + scale_x_continuous(breaks = seq(0, 50, 10), expand = expansion(mult = 0.01))
save(p6a + p6b + plot_layout(widths = c(1, 2), guides = "collect") + plot_annotation(tag_levels = "a") &
       theme(legend.position = "bottom"), "long_run_prevalence.png", 7, 3)

## ---- fig 7: derived metrics once settled, by transmission level (02_equilibrium.R) --------
if (any(file.exists(file.path(RES_DIRS, "equilibrium_runs.tsv")))) {
  eq <- res("equilibrium_runs.tsv")
  M7 <- c(prevalence_frac = "Prevalence", eir_per_py = "EIR\n(per person-year)",
          molfob_clones_per_py = "molFOB\n(per person-year)", relapses_per_py_at_risk = "Relapses\n(per person-year at risk)",
          relapse_frac_acquisitions = "Relapse fraction\n(of acquisitions)", hypnozoites_per_host = "Hypnozoites\nper host",
          coi_mean = "Mean COI", polyclonal_frac = "Polyclonal\nfraction", Rc = "Rc")
  e7 <- melt(eq[, c("level", "BITING_RATE", "seed", names(M7)), with = FALSE], id.vars = c("level", "BITING_RATE", "seed"),
             variable.name = "measure", variable.factor = FALSE)
  e7[, `:=`(measure = factor(M7[measure], M7), level = factor(level, names(LEVEL)))]
  rate_of <- unique(eq[, .(level, BITING_RATE)])
  x_lab <- sprintf("%s\n%s", names(LEVEL), rate_of$BITING_RATE[match(names(LEVEL), rate_of$level)])
  ## rates and fractions from 0; Rc over 0.9-1.1, so that differences of a few thousandths stay small
  zero <- rbind(data.table(measure = factor(setdiff(M7, M7[["Rc"]]), M7), level = factor("low", names(LEVEL)), value = 0),
                data.table(measure = factor(M7[["Rc"]], M7), level = factor("low", names(LEVEL)), value = c(0.9, 1.1)))
  p7 <- ggplot(e7, aes(level, value)) +
    geom_blank(data = zero) +
    geom_hline(data = data.table(measure = factor(M7[["Rc"]], M7), value = 1), aes(yintercept = value),
               colour = REFLINE, linetype = "dashed", linewidth = 0.4) +
    stat_summary(fun = median, geom = "crossbar", width = 0.45, linewidth = 0.3, colour = "grey30") +
    geom_point(aes(colour = level), size = 1.6, position = position_jitter(width = 0.08, height = 0, seed = 1)) +
    facet_wrap(~measure, scales = "free_y", nrow = 3) +
    scale_colour_manual(values = LEVEL, guide = "none") + scale_x_discrete(labels = x_lab) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.08))) +
    labs(x = "Transmission (biting rate)", y = NULL)
  save(p7, "equilibrium_metrics.png", 6, 5.6)
}

## ---- fig 8: IBD of any age and recent, between and within hosts (03_ibd_recency.R) -------
if (any(file.exists(file.path(RES_DIRS, "ibd_yearly.tsv")))) {
  iy <- res("ibd_yearly.tsv")
  rates <- unique(res("bench_long_summary.tsv")[, .(level, BITING_RATE)])
  level_lab <- stats::setNames(sprintf("%s (%s)", names(LEVEL), rates$BITING_RATE[match(names(LEVEL), rates$level)]), names(LEVEL))
  level_scale8 <- scale_colour_manual("Transmission (biting rate)", values = LEVEL, labels = level_lab, breaks = names(LEVEL))
  ## any age, and recent at the longest cutoff ("recent, 4 generations (640 d)")
  m_all <- unique(iy$measure)
  keep <- c("any age", m_all[which.max(as.numeric(sub(".*\\((\\d+) d\\)$", "\\1", replace(m_all, m_all == "any age", "(0 d)"))))])
  lab8 <- c("Any age", sub("^recent, (.*) \\((\\d+) d\\)$", "Recent: ancestor \u2264 \\2 days (\\1)", keep[2]))
  iy <- iy[measure %in% keep][, `:=`(measure = factor(measure, keep, lab8), level = factor(level, names(LEVEL)))]
  p8a <- ggplot(iy[group == "between hosts"], aes(year - 0.5, mean, colour = level, group = interaction(level, seed))) +
    geom_line(linewidth = 0.4) +
    facet_wrap(~measure, nrow = 1) +
    scale_x_continuous(breaks = seq(0, 50, 10), expand = expansion(mult = 0.01)) +
    scale_y_log10(breaks = c(0.01, 0.03, 0.1, 0.3, 1), labels = c("0.01", "0.03", "0.1", "0.3", "1")) +
    level_scale8 + labs(x = "Year", y = "Mean IBD between hosts")
  G8 <- c("between hosts" = "Between\nhosts", reinfection = "Reinfection", "relapse, other lineage" = "Relapse,\nother lineage",
          "relapse, same lineage" = "Relapse,\nsame lineage", recrudescence = "Recrudescence")
  w8 <- iy[year >= 21 & year <= 50 & group %in% names(G8), .(value = sum(mean * pairs) / sum(pairs)), by = .(level, seed, group, measure)]
  w8[, group := factor(G8[group], G8[names(G8) %in% group])]
  ## each level at a fixed offset within its group (a level absent from a group leaves its place empty)
  w8[, x := as.integer(group) + c(-0.25, 0, 0.25)[as.integer(level)]]
  set.seed(1); w8[, xj := x + runif(.N, -0.05, 0.05)]
  m8 <- w8[, .(value = median(value)), by = .(level, group, measure, x)]
  p8b <- ggplot(w8, aes(x, value, colour = level)) +
    geom_segment(data = m8, aes(x = x - 0.1, xend = x + 0.1, yend = value), colour = "grey30", linewidth = 0.6) +
    geom_point(aes(x = xj), size = 1.3, show.legend = FALSE) +
    facet_wrap(~measure, nrow = 1) +
    scale_x_continuous(breaks = seq_along(levels(w8$group)), labels = levels(w8$group), expand = expansion(add = 0.45)) +
    scale_y_continuous(limits = c(0, 1), expand = expansion(mult = c(0.02, 0.04))) +
    level_scale8 + labs(x = NULL, y = "Mean IBD, years 21-50") + theme(panel.grid.major.x = element_blank())
  save(p8a / p8b + plot_layout(guides = "collect") + plot_annotation(tag_levels = "a") & theme(legend.position = "bottom"),
       "ibd_recency.png", 7, 5.6)
}

## ---- fig 9: a genotype relapse rule under genotyping error (04_degradation.R) ----------------------
## Missing calls (up to 20%) move the share called related by a few points at most at 100 loci, so the
## figure shows complete calls. Class colours: gold, lilac, dark grey: CIELAB dE >= 20 between every
## pair under simulated deutan, protan and tritan vision, and >= 3.2:1 on white.
if (any(file.exists(file.path(RES_DIRS, "degradation_summary.tsv")))) {
  dg <- res("degradation_summary.tsv")
  CLS <- c("relapse, same lineage" = "#b8860b", "relapse, other lineage" = "#7a58c8", reinfection = "#4d4d4d")
  dg <- dg[missing == 0][, `:=`(class = factor(class, names(CLS)), error = 100 * error)]
  cls_scale <- scale_colour_manual("True class of the pair", values = CLS)
  x_err <- scale_x_continuous("Genotyping error (%)", breaks = c(0, 1, 2, 5))
  dodge <- position_dodge(width = 0.3)
  p9a <- ggplot(dg, aes(error, ibd_est.median, colour = class)) +
    geom_hline(aes(yintercept = ibd_true.median, colour = class), linewidth = 0.3, linetype = "dotted",
               show.legend = FALSE) +
    geom_line(linewidth = 0.5) + geom_point(size = 1.4) +
    scale_y_continuous("Estimated IBD", limits = c(0, 1)) + x_err + cls_scale
  p9b <- ggplot(dg, aes(error, 100 * called_related.median, colour = class)) +
    geom_linerange(aes(ymin = 100 * called_related.min, ymax = 100 * called_related.max), linewidth = 0.4,
                   position = dodge, show.legend = FALSE) +
    geom_line(linewidth = 0.5, position = dodge) + geom_point(size = 1.4, position = dodge) +
    scale_y_continuous("Called related (%)", limits = c(0, 100)) + x_err + cls_scale
  save(p9a + p9b + plot_layout(guides = "collect") + plot_annotation(tag_levels = "a") &
         theme(legend.position = "bottom"), "degradation.png", 7, 3.2)
}
