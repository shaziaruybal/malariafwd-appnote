# malariafwd-appnote

Scripts that regenerate the supplementary material of the *Bioinformatics* Application Note on
[malariafwd](https://github.com/shaziaruybal/malariafwd). They cover every table, every quoted number
and every figure in Supplementary Notes S1–S3. Everything runs on **malariafwd v0.1.0** (commit
`e44fa9b`), installed into `lib/`.

## Finding a supplement item

| Supplement item | Made by | Committed output |
|---|---|---|
| Table S1 | `scripts/01_table_s1.R` | `results/table_s1.tsv` |
| Table S2 (Note S2) | `scripts/02_validation.R` | `results/table_s2.tsv`; every check in `results/validation_checks.tsv` |
| Figure S1 | `scripts/02_validation.R`, drawn by `scripts/06_figures.R` | `figures/fig_s1.png` |
| Note S3.1, Figure S2 | `scripts/03_representative_run.R` | `results/representative_run.tsv`, `figures/fig_s2.png` |
| Table S3 (Note S3.2) | `scripts/04_benchmarks.R` | `results/bench_representative_summary.tsv`, `results/bench_representative_ibd_summary.tsv` |
| Figure S3 | `scripts/04_benchmarks.R`, drawn by `scripts/06_figures.R` | `results/bench_grid_summary.tsv`, `figures/fig_s3.png` |
| Figure S4 | `scripts/04_benchmarks.R`, drawn by `scripts/06_figures.R` | `results/bench_long_summary.tsv`, `figures/fig_s4.png` |
| Figure S5 (Note S3.3) | `scripts/04_benchmarks.R`, drawn by `scripts/06_figures.R` | `results/bench_retain_summary.tsv`, `figures/fig_s5.png` |
| Figure S6A (Note S3.4) | `scripts/03_representative_run.R`, drawn by `scripts/06_figures.R` | `results/representative_run_seeds.tsv`, `results/fig_s6.tsv`, `figures/fig_s6.png` |
| Figure S6B (Note S3.4) | `scripts/05_calibration.R`, drawn by `scripts/06_figures.R` | `results/calibrate_nu.tsv`, `results/fig_s6.tsv`, `figures/fig_s6.png` |
| Machine and versions | `scripts/04_benchmarks.R` | `results/environment.tsv` |

Each `*_summary.tsv` has a `*_runs.tsv` beside it with every individual run.

## Requirements

- R ≥ 4.3
- [SLiM](https://messerlab.org/slim/) ≥ 5.2 on the `PATH`
- Python with tskit ≥ 1.0 and numpy, through reticulate (`setup.R` sets this up)

The results in this repository were made on an Apple M5 laptop (10 cores, 32 GB RAM, macOS 26.3)
with R 4.5.2, SLiM 5.2, Python 3.13 and tskit 1.0.4. `results/environment.tsv` lists every
version.

## Running

```sh
Rscript setup.R      # once: installs malariafwd v0.1.0 into lib/, clones the tag into upstream/, checks SLiM and tskit
Rscript run_all.R    # scripts 01-06 in order
```

| Script | What it does | Time from scratch |
|---|---|---|
| `01_table_s1.R` | Reads each parameter's unit and default from the installed package, and checks them against Table S1. | seconds |
| `02_validation.R` | Reruns the checks the package ships: the reservoir and clearance tests of `tests/testthat/test-run.R`, and the scripts in `inst/validation/`. Reads Table S2's numbers from their output; each check must pass. | 2 min |
| `03_representative_run.R` | Reproduces the [representative-run article](https://shaziaruybal.github.io/malariafwd/articles/representative-run.html) with the code of the package's `dev/make-doc-figures.R`, and checks every number against the article's table. | 1 min (4 workers) |
| `04_benchmarks.R` | Times the simulations and the IBD analysis (details below). | about 2 h |
| `05_calibration.R` | Runs the package's `calibrate_nu.R` unchanged. | 6 min (4 workers) |
| `06_figures.R` | Draws Figures S1 and S3–S6 from `results/`. Runs no simulation. | seconds |

Each script can also be run on its own from the repo root, in this order. Every script caches its
simulation runs under `runs/`, so a second call takes minutes and changes no result. Each script
also stops if a number it regenerates differs from the one the supplement prints, or from the
package documentation it reproduces. Scripts 03 and 05 run 4 simulations at a time; set
`MFW_WORKERS` to change that.

About `04_benchmarks.R`:
- SLiM runs one at a time, timed through `/usr/bin/time` (`scripts/_slim_rusage.sh`).
- Each IBD measurement runs in a fresh R process (`scripts/_ibd_probe.R`).
- Sizes are in MB (10^6 bytes) in the figures and the paper. The summary tables keep MiB, and the `*_runs.tsv` tables keep bytes.
- `BENCH_SMOKE=1 Rscript scripts/04_benchmarks.R` runs a seconds-long version that writes under `runs/04_benchmarks_smoke/`.

## Layout

```
setup.R, run_all.R
scripts/            the supplement's scripts, 01-06; files starting with _ are shared helpers
results/            the tables the scripts write (committed)
figures/            the supplement's figures (committed)
extras/             analyses made for the paper but not in the supplement (see extras/README.md)
runs/               raw simulation output, several GB (not committed)
lib/, upstream/     the pinned package and a read-only checkout of its v0.1.0 source (not committed)
```

The SLiM model is never edited. Every setting is reached through `vivax_params()`.
