## extras/scripts/04_degradation.R (not in the supplement; run from the repo root) -- how a simple
## genotype-based relapse rule degrades with genotyping error and missing calls, over one truth.
## Not a benchmark of any external method: what painting leaves out (simulate_genotypes()'s own
## section of that name) makes absolute accuracy here an upper bound, so only the decay is the point.
##
##   Rscript extras/scripts/04_degradation.R     # needs scripts/03_representative_run.R's runs; a few minutes
##
## Runs: the representative run (scripts/03_representative_run.R), seeds 1-10, no new simulation.
## Pairs: each recurrence in the second half of a run (day 548 on) with the latest earlier episode of
##   its host (recurrences(prior = "previous")), by true class from the event log: a relapse of the
##   earlier clone's lineage, a relapse of another lineage, or a reinfection.
## Markers: N_LOCI biallelic SNPs spaced evenly along the genome, ALT frequency PLAF among the root
##   genomes, painted by simulate_genotypes() with one seed, so that every error and missingness rate
##   is laid over the same root alleles; each clone is its own sample (a best case: a blood sample
##   would mix every clone in the host).
## Rule: IBD estimated from identity by state over the loci both calls hold, by the method of moments
##   (IBS - e) / (1 - e), e = mean over loci of 1 - 2 PLAF (1 - PLAF), the IBS two unrelated genomes
##   expect; a pair is called "related" (relapse or recrudescence) when the estimate is >= THRESHOLD.
## Grid: genotyping error 0, 0.01, 0.02, 0.05 x missing calls 0, 0.05, 0.10, 0.20.
##
## Writes extras/results/degradation_pairs.tsv (each run, cell and class: pairs, share called related,
## mean estimated and true IBD), degradation_summary.tsv (median and range over the seeds), an example
## VCF of one run's genomes (extras/results/degradation_example.vcf.gz, write_vcf()), and
## extras/figures/degradation.png.

source("scripts/_common.R")
mfw_attach()
suppressPackageStartupMessages(library(data.table))
RESX <- file.path(MFW_REPO, "extras", "results")
REP <- file.path(RUNS_DIR, "03_representative_run")
SEEDS <- 1:10
FROM <- 548L                                    # the second half of a 1,095-day run
N_LOCI <- 100L
PLAF <- 0.5
THRESHOLD <- 0.5
GENO_SEED <- 1L
GRID <- CJ(error = c(0, 0.01, 0.02, 0.05), missing = c(0, 0.05, 0.10, 0.20))
CLASSES <- c("relapse, same lineage", "relapse, other lineage", "reinfection")
if (!tskit_available()) stop("this needs tskit; see malariafwd::check_setup()", call. = FALSE)

## evenly spaced loci along the concatenated genome, as (chromosome, 1-based position)
panel <- function(cm, n) {
  at <- (seq_len(n) - 0.5) / n * sum(cm$length)
  i <- findInterval(at, cm$start, rightmost.closed = TRUE)
  data.frame(chrom = cm$chrom[i], pos = as.integer(floor(at - cm$start[i])) + 1L, plaf = PLAF)
}
## method-of-moments IBD between rows a and b of a calls matrix (clone calls: 0, 1 or NA)
ibd_hat <- function(calls, a, b, plaf) {
  A <- calls[a, , drop = FALSE]; B <- calls[b, , drop = FALSE]
  both <- !is.na(A) & !is.na(B)
  e <- 1 - 2 * plaf * (1 - plaf)
  ibs <- rowSums((A == B) & both, na.rm = TRUE) / rowSums(both)
  ee <- rowSums(both * matrix(e, nrow(A), ncol(A), byrow = TRUE)) / rowSums(both)
  pmin(pmax((ibs - ee) / (1 - ee), 0), 1)
}

out <- rbindlist(lapply(SEEDS, function(s) {
  dir <- file.path(REP, sprintf("representative_seed%d", s))
  if (!dir.exists(dir)) stop("run scripts/03_representative_run.R first: no ", dir, call. = FALSE)
  ev <- load_events(dir)
  rc <- recurrences(ev, prior = "previous", from = FROM)[origin %in% c("relapse", "local reinfection")]
  rc[, class := factor(fcase(origin == "relapse" & lineage_id == prior_lineage_id, CLASSES[1],
                             origin == "relapse", CLASSES[2], default = CLASSES[3]), CLASSES)]
  ## the true IBD of each pair, for reference
  tru <- ibd_pairs(dir, pairs = rc[, .(a = prior_pedigree_id, b = pedigree_id)])
  rc <- recurrences(ev, prior = "previous", from = FROM, ibd = tru)[rc[, .(pedigree_id, prior_pedigree_id, class)],
                                                                       on = c("pedigree_id", "prior_pedigree_id")]
  ids <- unique(c(rc$prior_pedigree_id, rc$pedigree_id))
  loci <- panel(chrom_map(dir), N_LOCI)
  if (s == SEEDS[1]) {
    ex <- simulate_genotypes(dir, ids, loci, error = 0.01, missing = 0.05, seed = GENO_SEED)
    ex$run <- sub(paste0(MFW_REPO, "/"), "", ex$run, fixed = TRUE)   # the header's run path, repo-relative
    write_vcf(ex, file.path(RESX, "degradation_example.vcf.gz"))
  }
  rbindlist(lapply(seq_len(nrow(GRID)), function(k) {
    g <- simulate_genotypes(dir, ids, loci, error = GRID$error[k], missing = GRID$missing[k], seed = GENO_SEED)
    rn <- as.character(rownames(g$calls))
    est <- ibd_hat(g$calls, match(as.character(rc$prior_pedigree_id), rn), match(as.character(rc$pedigree_id), rn),
                   g$loci$plaf)
    rc[, .(pairs = .N, called_related = mean(est[.I] >= THRESHOLD), ibd_est = mean(est[.I]), ibd_true = mean(ibd)),
       by = class][, `:=`(seed = s, error = GRID$error[k], missing = GRID$missing[k])]
  }))
}))
setcolorder(out, c("seed", "error", "missing", "class"))
fwrite(out, file.path(RESX, "degradation_pairs.tsv"), sep = "\t")
sm <- out[, .(seeds = .N, pairs = sum(pairs), called_related.median = median(called_related),
              called_related.min = min(called_related), called_related.max = max(called_related),
              ibd_est.median = median(ibd_est), ibd_true.median = median(ibd_true)),
          by = .(class, error, missing)]
fwrite(sm, file.path(RESX, "degradation_summary.tsv"), sep = "\t")
message("wrote extras/results/degradation_pairs.tsv, degradation_summary.tsv, degradation_example.vcf.gz")
print(sm[missing %in% c(0, 0.2)][order(class, missing, error)], digits = 3)
