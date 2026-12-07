## _figstyle.R -- the look every figure shares, sourced by scripts/06_figures.R (the supplement) and
## extras/scripts/05_figures.R. Defines no data, runs nothing.
##
## Sizes are in MB (10^6 bytes), as the paper reports them; the benchmark summary tables keep MiB and
## the *_runs.tsv tables keep bytes.

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })

## Colours, each set checked on the white surface (contrast and CVD separation computed with
## colorspace):
##   LEVEL    transmission, an ordinal pink -> rose -> burgundy ramp. The calibration setting is the
##            moderate level, so it is rose wherever it appears; the default setting (BITING_RATE
##            0.10) is burgundy, the high level's colour.
##   YEARS    simulated years, an ordinal sky-blue ramp.
##   PART_COL CPU in SLiM, CPU in the kernel, waiting: deep sky, gold, lilac.
##   SINGLE   any single-series plot: a lilac dark enough for 3:1 on white.
##   REP_COL  the package's representative run, a dark gold: 3.3:1 on white, and CIELAB dE >= 63 from
##            every YEARS blue under simulated deutan, protan and tritan vision.
LEVEL <- c(low = "#f39bbd", moderate = "#d6457a", high = "#962149")
SETTING <- c(default = LEVEL[["high"]], calibrated = LEVEL[["moderate"]])
YEARS <- c("1" = "#7fbde9", "3" = "#2f86c9", "5" = "#164e86")
PART_COL <- c("#1d6aa8", "#d9a21b", "#b294e6")
SINGLE <- "#7a58c8"
REP_COL <- "#b8860b"
REFLINE <- "grey55"
theme_set(theme_bw(base_size = 9) +
            theme(panel.grid.minor = element_blank(), legend.position = "bottom",
                  legend.margin = margin(0, 0, 0, 0), strip.text = element_text(size = 8.5)))

## a results table from the first of RES_DIRS that holds it, its MiB columns (*_mib*) turned into MB
## (*_mb*)
RES_DIRS <- RESULTS_DIR
res <- function(name) {
  f <- file.path(RES_DIRS, name); f <- f[file.exists(f)]
  if (!length(f)) stop(name, " is in none of ", paste(RES_DIRS, collapse = ", "), call. = FALSE)
  d <- fread(f[1])
  for (j in grep("_mib", names(d), value = TRUE)) set(d, j = j, value = d[[j]] * 2^20 / 1e6)
  setnames(d, sub("_mib", "_mb", names(d), fixed = TRUE))
}
save_fig <- function(p, dir, name, w, h) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  f <- file.path(dir, name); ggsave(f, p, width = w, height = h, dpi = 300)
  message("wrote ", sub(paste0(MFW_REPO, "/"), "", f, fixed = TRUE))
}
## median / min / max columns of `cols` as long rows: measure, med, lo, hi
long <- function(d, cols, labels, keep) rbindlist(Map(function(m, lab)
  cbind(d[, keep, with = FALSE], measure = lab, med = d[[paste0(m, ".median")]], lo = d[[paste0(m, ".min")]],
        hi = d[[paste0(m, ".max")]]), cols, labels))
