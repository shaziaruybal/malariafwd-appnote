## 03_representative_run.R -- the package's representative run (Supplementary Note S3.1): Figure S2, the
## numbers S3.1 quotes, and the per-seed relapse fractions Figure S6A plots (S3.4).
##
##   Rscript scripts/03_representative_run.R        # about 1 min with 4 workers (MFW_WORKERS); a second call reads the cache
##
## The runs and the code are those of dev/make-doc-figures.R at v0.1.0, which made the
## representative-run article's figures and man/figures/representative-run.tsv: 200 hosts, 400
## mosquitoes, 1,095 days, BITING_RATE 0.08, 40 founder hosts carrying 10 lineages, nu = 3, seeds
## 1-10; and again with detection probabilities 0.6 (primary infections and imports) and 0.15
## (relapses). The only changes: the installed v0.1.0 instead of pkgload::load_all() (so run_grid()
## can run in parallel: its workers load the installed package), the runs kept under runs/, and the
## outputs written here. The script stops unless every number reproduces the article's table.
##
## Writes results/representative_run.tsv (each metric: mean, min, max over the ten seeds, and seed 1),
## results/representative_run_seeds.tsv (each seed), and figures/fig_s2.png
## (the article's figure: seed 1).

source("scripts/_common.R")
mfw_attach()
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
OUT <- file.path(RUNS_DIR, "03_representative_run")
FIGS <- file.path(MFW_REPO, "figures")
dir.create(FIGS, recursive = TRUE, showWarnings = FALSE)
SEEDS <- 1:10
FIG_SEED <- 1L
WORKERS <- as.integer(Sys.getenv("MFW_WORKERS", "4"))   # runs at once; each is a few seconds
if (WORKERS > 1L) mfw_check_workers(WORKERS)          # the workers load the pinned build

## ---- the runs (dev/make-doc-figures.R) ----------------------------------------------------------------
base <- list(N_HOSTS = 200L, N_MOSQ = 400L, SIM_DAYS = 1095L, BITING_RATE = 0.08,
             N_FOUNDER_HOSTS = 40L, N_FOUNDER_LINEAGES = 10L, NU_HYPNOZOITE_BATCH = 3)
sets <- list(representative = do.call(vivax_params, base),
             detection = do.call(vivax_params, c(base, list(P_DETECT_PRIMARY = 0.6, P_DETECT_RELAPSE = 0.15))))
g <- run_grid(sets, seeds = SEEDS, outdir_base = OUT, workers = if (WORKERS > 1L) WORKERS)
stopifnot(all(g$ok), all(is.na(g$extinct_tick)))
run_of <- function(set, seed) load_run(g$outdir[g$set == set & g$seed == seed])

## ---- the quoted numbers (dev/make-doc-figures.R, unchanged) ------------------------------------------
second_half <- function(run) c(from = round(run$params$SIM_DAYS * 0.5) + 1, to = run$params$SIM_DAYS)
per_seed <- rbindlist(lapply(SEEDS, function(s) {
  r <- run_of("representative", s)
  m <- summarise_run(r)
  ev <- load_events(r)
  w0 <- second_half(r)
  up <- ev[tick >= w0[["from"]] & tick <= w0[["to"]] &
           event_type %in% c("hv_uptake_recombinant", "hv_uptake_clonal"), .N, by = event_type]
  n_up <- function(t) if (t %in% up$event_type) up[event_type == t, N] else 0L
  d <- run_of("detection", s)
  w <- second_half(d)
  cs <- classify_cases(load_events(d))[tick >= w[["from"]] & tick <= w[["to"]] &
                                       origin %in% c("relapse", "local reinfection")]
  data.table(seed = s,
             prevalence = m$prevalence_frac, coi_mean = m$coi_mean, polyclonal = m$polyclonal_frac,
             hypnozoites_per_host = m$hypnozoites_per_host,
             relapse_frac = m$relapse_frac_acquisitions, relapses_per_py = m$relapses_per_py_at_risk,
             molfob_per_py = m$molfob_clones_per_py, foi_per_py = m$foi_per_py,
             recombinant_uptakes = n_up("hv_uptake_recombinant"), clonal_uptakes = n_up("hv_uptake_clonal"),
             recombinant_frac = n_up("hv_uptake_recombinant") /
               (n_up("hv_uptake_recombinant") + n_up("hv_uptake_clonal")),
             relapse_share_true = cs[, mean(origin == "relapse")],
             relapse_share_detected = cs[detected == 1, mean(origin == "relapse")])
}))
long <- melt(per_seed[, lapply(.SD, as.numeric)], id.vars = "seed", variable.name = "metric")
tab <- long[, .(mean = mean(value), min = min(value), max = max(value),
                seed1 = value[seed == FIG_SEED]), by = metric]

## every number must be the article's
art <- fread(file.path(MFW_UPSTREAM, "man", "figures", "representative-run.tsv"))
cmp <- merge(art, tab, by = "metric", suffixes = c(".article", ".here"))
if (nrow(cmp) != nrow(art) || nrow(cmp) != nrow(tab)) stop("the metrics differ from the article's table", call. = FALSE)
dev <- cmp[, pmax(abs(mean.article - mean.here), abs(min.article - min.here), abs(max.article - max.here),
                  abs(seed1.article - seed1.here))]
if (any(dev > 1e-9)) { print(cmp[dev > 1e-9]); stop("these numbers differ from the article's", call. = FALSE) }
message("every number matches man/figures/representative-run.tsv")
fwrite(tab, file.path(RESULTS_DIR, "representative_run.tsv"), sep = "\t")
fwrite(per_seed, file.path(RESULTS_DIR, "representative_run_seeds.tsv"), sep = "\t")
message("wrote results/representative_run.tsv, results/representative_run_seeds.tsv")
print(tab[, .(metric, mean = signif(mean, 3), min = signif(min, 3), max = signif(max, 3))], row.names = FALSE)

## ---- Figure S2: the representative run (dev/make-doc-figures.R, unchanged) ---------------------------
run <- run_of("representative", FIG_SEED)
ev <- load_events(run)
st <- load_state(run)
## A: the host with the most relapses (the first of them by id)
rel_by_host <- ev[event_type == "hypnozoite_activation", .N, by = human_id][order(-N, human_id)]
host <- rel_by_host$human_id[1]
pA <- plot_host_trajectory(run, host)
pB <- plot_host_state_prevalence(run)
## C: each host ever infected, its peak COI against the relapses it had
peak <- st[, .(peak_coi = max(moi_active)), by = .(human_id = entity_id)][peak_coi >= 1]
peak <- merge(peak, rel_by_host[, .(human_id, relapses = N)], by = "human_id", all.x = TRUE)
peak[is.na(relapses), relapses := 0L]
counts <- peak[, .N, by = peak_coi]
pC <- ggplot(peak, aes(factor(peak_coi), relapses)) +
  geom_boxplot(data = peak[peak_coi %in% counts[N >= 5, peak_coi]], outlier.shape = NA,
               fill = "grey88", colour = "grey30", width = 0.55) +
  geom_point(position = position_jitter(width = 0.15, height = 0, seed = 1), size = 0.8, alpha = 0.45) +
  geom_text(data = counts, aes(factor(peak_coi), Inf, label = paste("n =", N)), vjust = 1.4,
            size = 3, colour = "grey30", inherit.aes = FALSE) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.12))) +
  labs(x = "Peak COI (distinct lineages ever co-active in the host)", y = "Relapses in the host") +
  theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank())
pD <- plot_force_of_infection(run)
pE <- plot_relatedness_ladder(run, style = "bars")
rep_fig <- pA / (pB | pC) / (pD | pE) + plot_annotation(tag_levels = "A") + plot_layout(heights = c(1, 1, 1.15))
f <- file.path(FIGS, "fig_s2.png")
ggsave(f, rep_fig, width = 12, height = 13.5, dpi = 300, bg = "white",
       device = if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png else "png")
message(sprintf("wrote figures/fig_s2.png (seed %d; host %d in panel A)", FIG_SEED, host))
