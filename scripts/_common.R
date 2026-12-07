## _common.R -- sourced first by every script in this repo; run the scripts from the repo root.
##
## Pins the paper to malariafwd v0.1.0 and attaches that build and no other.
##
## Why lib/ goes on .libPaths() and not only into library(lib.loc =): run_grid() hands each cell to
## a future, and a multisession worker loads the malariafwd namespace from its *own* library path,
## which future sets from the parent's .libPaths() (future::multisession(rscript_libs =
## .libPaths())). With lib.loc alone the workers load whatever malariafwd sits in the user library,
## which can be another commit that also calls itself 0.1.0. So lib/ goes first on the path, and
## the build is checked by commit, not by version number, here and in a worker (setup.R).

if (!file.exists("setup.R") || !file.exists(file.path("scripts", "_common.R")))
  stop("run the scripts from the root of the paper repo.", call. = FALSE)

MFW_REPO       <- normalizePath(".")
MFW_LIB        <- file.path(MFW_REPO, "lib")
MFW_UPSTREAM   <- file.path(MFW_REPO, "upstream")
MFW_GITHUB     <- "shaziaruybal/malariafwd"
MFW_TAG        <- "v0.1.0"
MFW_VERSION    <- "0.1.0"
MFW_TAG_COMMIT <- "e44fa9b81a85382131a12cae323f903559a1db7f"   # the commit v0.1.0 points to
RUNS_DIR       <- file.path(MFW_REPO, "runs")
RESULTS_DIR    <- file.path(MFW_REPO, "results")
FIGURES_DIR    <- file.path(MFW_REPO, "figures")

## Stops unless the malariafwd at `path` (a loaded namespace's directory) with DESCRIPTION `desc`
## is the pinned build in lib/.
mfw_check_build <- function(path, desc, where) {
  want <- normalizePath(file.path(MFW_LIB, "malariafwd"), mustWork = FALSE)
  sha <- if (inherits(desc, "packageDescription") && !is.null(desc$RemoteSha)) desc$RemoteSha else "<none recorded>"
  ver <- if (inherits(desc, "packageDescription")) desc$Version else "<none>"
  problems <- c(
    if (!identical(normalizePath(path, mustWork = FALSE), want)) paste0("it is loaded from ", path, ", not ", want),
    if (!identical(ver, MFW_VERSION)) paste0("its version is ", ver),
    if (!identical(sha, MFW_TAG_COMMIT)) paste0("it was built from commit ", sha))
  if (length(problems))
    stop("malariafwd in ", where, " is not the pinned ", MFW_TAG, " build (", MFW_TAG_COMMIT, "): ",
         paste(problems, collapse = "; "), ". Run setup.R, in a fresh R session.", call. = FALSE)
  invisible(TRUE)
}

## Attaches the pinned build from lib/, with lib/ first on the library path.
mfw_attach <- function() {
  if (!dir.exists(file.path(MFW_LIB, "malariafwd")))
    stop("lib/ holds no malariafwd: run setup.R first.", call. = FALSE)
  .libPaths(c(MFW_LIB, .libPaths()))
  suppressPackageStartupMessages(library(malariafwd, lib.loc = MFW_LIB))
  mfw_check_build(getNamespaceInfo(asNamespace("malariafwd"), "path"),
                  utils::packageDescription("malariafwd", lib.loc = MFW_LIB), "this session")
}

## The same check, made inside a multisession worker -- where run_grid()'s cells run.
mfw_check_workers <- function(workers = 2L) {
  old <- future::plan(future::multisession, workers = workers)
  on.exit(future::plan(old), add = TRUE)
  got <- future::value(future::future({
    path <- getNamespaceInfo(asNamespace("malariafwd"), "path")
    list(path = path, desc = utils::packageDescription("malariafwd", lib.loc = dirname(path)))
  }, seed = FALSE))
  mfw_check_build(got$path, got$desc, "a future worker")
}

## ---- run files ------------------------------------------------------------------------------

## A run's DONE file (key<TAB>value rows) as a named character vector.
mfw_read_done <- function(dir) {
  d <- data.table::fread(file.path(dir, "DONE"), sep = "\t", colClasses = "character", header = TRUE)
  stats::setNames(d$value, d$key)
}

## The flag that makes /usr/bin/time report peak memory: -l on macOS (BSD time), -v for GNU time.
mfw_time_flag <- function() if (Sys.info()[["sysname"]] == "Darwin") "-l" else "-v"

## What a /usr/bin/time report says of one process:
##   max_rss, peak_footprint   peak memory in bytes: maximum resident set size, and on macOS also the
##                             peak memory footprint (what Activity Monitor calls Memory);
##   real_s, user_s, sys_s     wall clock, CPU time in the process and CPU time in the kernel for it;
##   instructions, cycles      on Apple silicon (BSD time -l), its instructions retired and CPU cycles.
## What the report does not give is NA: GNU time -v (Linux) has no peak footprint and no counters.
mfw_rusage <- function(file) {
  out <- list(max_rss = NA_real_, peak_footprint = NA_real_, real_s = NA_real_, user_s = NA_real_,
              sys_s = NA_real_, instructions = NA_real_, cycles = NA_real_)
  if (!file.exists(file)) return(out)
  l <- readLines(file, warn = FALSE)
  int <- function(pattern) {           # the whole number on the line `pattern` matches, outside it
    hit <- grep(pattern, l, value = TRUE)
    if (!length(hit)) return(NA_real_)
    as.numeric(gsub("[^0-9]", "", sub(pattern, "", hit[1])))
  }
  dec <- function(pattern) {           # the decimal number `pattern` captures
    hit <- Filter(length, regmatches(l, regexec(pattern, l)))
    if (!length(hit)) NA_real_ else as.numeric(hit[[1]][2])
  }
  if (any(grepl("Maximum resident set size \\(kbytes\\)", l))) {   # GNU time -v, in kB
    out$max_rss <- 1024 * int("^.*Maximum resident set size \\(kbytes\\):")
    out$user_s <- dec("User time \\(seconds\\): *([0-9.]+)")
    out$sys_s <- dec("System time \\(seconds\\): *([0-9.]+)")
    hms <- Filter(length, regmatches(l, regexec("Elapsed \\(wall clock\\) time \\([^)]*\\): *([0-9:.]+)", l)))
    if (length(hms)) {                 # [h:]mm:ss.ss
      p <- rev(as.numeric(strsplit(hms[[1]][2], ":")[[1]]))
      out$real_s <- sum(p * c(1, 60, 3600)[seq_along(p)])
    }
    return(out)
  }
  out$max_rss <- int("maximum resident set size.*$"); out$peak_footprint <- int("peak memory footprint.*$")
  out$real_s <- dec("([0-9.]+) +real"); out$user_s <- dec("([0-9.]+) +user"); out$sys_s <- dec("([0-9.]+) +sys")
  out$instructions <- int("instructions retired.*$"); out$cycles <- int("cycles elapsed.*$")
  out
}

## Prevalence in each whole year of the run in `dir` (year k is days 365(k-1)+1 to 365k): what
## summarise_run(from, to)$prevalence_frac gives for that year -- host-days with a patent clone over
## N_HOSTS x 365, so 0 after the run died out -- from one pass over state.tsv. Calling summarise_run()
## year by year gives the same values (to 1e-15) but rebuilds the run's cases and time at risk on
## every call: 19 min for 04_benchmarks.R's long runs, against half a minute this way.
mfw_yearly_prevalence <- function(dir) {
  run <- load_run(dir); p <- run$params
  d <- as.integer(p$SIM_DAYS); nh <- as.numeric(p$N_HOSTS); ny <- d %/% 365L
  if (!ny) return(data.table::data.table(year = integer(), prevalence = numeric()))
  st <- load_state(run)[tick >= 1L & tick <= ny * 365L, list(year = (tick - 1L) %/% 365L + 1L, inf = moi_active > 0)]
  y <- st[, list(n = sum(inf)), keyby = "year"][data.table::data.table(year = seq_len(ny)), on = "year"]
  y[, list(year, prevalence = data.table::fcoalesce(as.numeric(n), 0) / (nh * 365))]
}

## ---- the machine and the software, for the paper's methods and Table S3 -----------------------

mfw_machine <- function() {
  sysname <- Sys.info()[["sysname"]]
  first <- function(x) if (length(x)) trimws(x[1]) else NA_character_
  if (sysname == "Darwin") {
    sc <- function(k) first(suppressWarnings(tryCatch(system2("sysctl", c("-n", k), stdout = TRUE, stderr = FALSE),
                                                      error = function(e) character())))
    sw <- function(f) first(suppressWarnings(system2("sw_vers", f, stdout = TRUE)))
    v <- c(cpu = sc("machdep.cpu.brand_string"), cores = sc("hw.ncpu"),
           performance_cores = sc("hw.perflevel0.physicalcpu"), efficiency_cores = sc("hw.perflevel1.physicalcpu"),
           ram_gb = sprintf("%.0f", as.numeric(sc("hw.memsize")) / 2^30),
           os = paste(sw("-productName"), sw("-productVersion")))
  } else {
    rd <- function(f) if (file.exists(f)) readLines(f, warn = FALSE) else character()
    cpu <- sub("^.*:\\s*", "", grep("^model name", rd("/proc/cpuinfo"), value = TRUE))
    mem <- as.numeric(gsub("[^0-9]", "", grep("^MemTotal", rd("/proc/meminfo"), value = TRUE)))
    os <- sub('^PRETTY_NAME="?([^"]*)"?$', "\\1", grep("^PRETTY_NAME", rd("/etc/os-release"), value = TRUE))
    v <- c(cpu = first(cpu), cores = as.character(parallel::detectCores()), performance_cores = NA,
           efficiency_cores = NA, ram_gb = if (length(mem)) sprintf("%.0f", mem / 2^20) else NA, os = first(os))
  }
  data.table::data.table(item = names(v), value = unname(v))
}

## Versions of everything a run or an IBD call goes through. Starts Python (via check_setup()).
mfw_software <- function() {
  cs <- as.data.frame(unclass(check_setup()), stringsAsFactors = FALSE)
  cv <- function(comp) { x <- cs$version[cs$component == comp]; if (length(x)) x else NA_character_ }
  pv <- function(p) if (requireNamespace(p, quietly = TRUE)) as.character(utils::packageVersion(p)) else NA_character_
  v <- c(R = paste(R.version$major, R.version$minor, sep = "."), SLiM = cv("SLiM"), Python = cv("Python"),
         tskit = cv("tskit"), numpy = cv("numpy"), reticulate = pv("reticulate"),
         malariafwd = pv("malariafwd"),
         malariafwd_commit = utils::packageDescription("malariafwd", lib.loc = MFW_LIB)$RemoteSha,
         model_md5 = unname(tools::md5sum(slim_model())),
         data.table = pv("data.table"), future = pv("future"), parallelly = pv("parallelly"),
         processx = pv("processx"))
  data.table::data.table(item = names(v), value = unname(v))
}
