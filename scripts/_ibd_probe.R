## _ibd_probe.R -- one timing probe of the IBD step, for 04_benchmarks.R part R (and extras part B). Each is run in a
## fresh R process under /usr/bin/time, so that the process's peak resident memory is R + Python's
## for this one call and nothing before it:
##
##   Rscript scripts/_ibd_probe.R <run_dir> <n_genomes> <sample_seed> <out.tsv>
##
## Starts Python, loads the run, samples n_genomes of its clone onsets with set.seed(sample_seed)
## and times ibd_pairs() over every pair among them. n_genomes = 0 does all of that but the call:
## the baseline.

source("scripts/_common.R")
mfw_attach()
suppressPackageStartupMessages(library(data.table))

a <- commandArgs(trailingOnly = TRUE)
if (length(a) != 4L) stop("usage: Rscript scripts/_ibd_probe.R <run_dir> <n_genomes> <sample_seed> <out.tsv>")
run_dir <- a[1]; n <- as.integer(a[2]); sample_seed <- as.integer(a[3]); out <- a[4]

rss_now <- function() 1024 * as.numeric(system2("ps", c("-o", "rss=", "-p", Sys.getpid()), stdout = TRUE))

python_s <- round(system.time(ok <- tskit_available())[["elapsed"]], 3)
if (!ok) stop("Python with tskit is not available: run setup.R.", call. = FALSE)
run <- load_run(run_dir)
onsets <- sort(unique(classify_cases(run)$pedigree_id))
if (n > length(onsets)) stop("the run has ", length(onsets), " clone onsets, fewer than ", n, ".", call. = FALSE)
set.seed(sample_seed)
ids <- onsets[sample.int(length(onsets), n)]

rss_before <- rss_now()
ibd_s <- NA_real_; n_found <- NA_integer_; n_pairs <- 0L
if (n > 0L) {
  ibd_s <- round(system.time(x <- ibd_pairs(run, ids = ids))[["elapsed"]], 3)
  n_found <- nrow(x$samples); n_pairs <- nrow(x$pairs)
}
fwrite(data.table(n_genomes = n, sample_seed = sample_seed, n_onsets = length(onsets), n_found = n_found,
                  n_pairs = n_pairs, python_start_s = python_s, ibd_s = ibd_s,
                  rss_before_ibd_bytes = rss_before, trees_bytes = file.size(trees_path(run))),
       out, sep = "\t")
