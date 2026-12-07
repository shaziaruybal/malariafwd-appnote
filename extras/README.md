# extras

Analyses made while preparing the paper that are **not** in the supplementary material. They are
kept so they can be rerun or picked up later. Nothing in the paper depends on them. Run each from the
repo root, after `setup.R`. Some extras read the supplement's runs or tables, so run
`scripts/04_benchmarks.R` first.

| Script | What it does | Writes |
|---|---|---|
| `scripts/01_bench_extras.R` | Benchmark parts the paper does not report: **A2** default vs calibration setting; **B** `ibd_pairs()` time and memory over 0–3,200 sampled genomes; **D** growth of `state.tsv`; **E** parallel speedup at 1–8 workers, and run determinism. Reads the grid runs of `scripts/04_benchmarks.R`. | `results/bench_calibrated_*`, `bench_ibd_*`, `bench_state_growth`, `bench_parallel_*`, `bench_determinism` |
| `scripts/02_equilibrium.R` | Derived metrics over years 21–50 of the 50-year runs at three transmission levels (from `scripts/04_benchmarks.R` part A3), with Rc and a drift check between halves. | `results/equilibrium_*` |
| `scripts/03_ibd_recency.R` | IBD between and within hosts, of any age and recent (common ancestor within 160, 320 or 640 days), by year in the 50-year runs. Calls tskit directly through `_ibd_recent.py`, because `ibd_pairs()` takes hours on 50-year trees; it is checked against `ibd_pairs()` on every run. | `results/generation_interval`, `ibd_yearly`, `ibd_equilibrium`, `ibd_drift`, `recurrence_classes` |
| `scripts/04_degradation.R` | Degradation curve, not a benchmark. Paints a 100-SNP panel on the representative runs with `simulate_genotypes()`, with genotyping error 0–5% and 0–20% missing calls over one truth. Applies an IBD ≥ 0.5 rule to consecutive within-host episodes and scores it against each pair's true class. Also writes an example VCF with `write_vcf()`. Needs `scripts/03_representative_run.R`'s runs; takes seconds. | `results/degradation_*`, `results/degradation_example.vcf.gz` |
| `scripts/05_figures.R` | Figures of the tables above. | `figures/parallel_speedup`, `ibd_cost`, `long_run_prevalence`, `equilibrium_metrics`, `ibd_recency`, `degradation` |
| `notes/next-release/calibrate_nu_settled.R` | Draft: refit ν once the epidemic has settled, rather than in years 3–5. Intended for the next package release. It has never been run in full. | — |

Findings worth knowing:
- **Parallel speedup.** It is about 2× at 8 workers on the benchmark laptop. The model appends to its event file once per event, so concurrent runs contend for file I/O.
- **Calibration window.** `calibrate_nu.R` measures years 3–5, while the moderate-transmission epidemic is still rising. ν = 3 stays inside all four targets at equilibrium.
- **Degradation.** Genotyping error up to 5% lowers estimated IBD for true clones from 1.00 to 0.81, but never pushes it below the 0.5 threshold. Missing calls change little. The rule's mistakes come from relatedness in the population, not from genotyping noise: about 29% of reinfections are called related (true IBD about 0.29, from only 10 founder lineages), and about 71% of relapses from a different lineage are called unrelated.
- **Recent IBD.** Between-host recent IBD orders the transmission levels, while IBD of any age keeps rising for decades.
