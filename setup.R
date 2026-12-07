## setup.R -- run once, from the repo root, in a fresh R session:  Rscript setup.R
##
##   1. clones malariafwd at v0.1.0 into upstream/: a read-only reference checkout, because the
##      dev/ scripts the paper reuses are not installed with the package. Never edit it.
##   2. installs the same tag into lib/.
##   3. checks the build by commit -- in this session and in a future worker, where run_grid()'s
##      cells run -- and that the installed SLiM model is byte-identical to the tag's.
##   4. check_setup(): SLiM >= 5.2 on PATH, Python with tskit >= 1.0 and numpy via reticulate. The
##      first time, reticulate builds its own Python environment (a few hundred MB, needs internet).
##   5. writes results/environment.tsv: the machine and every software version.
##
## A second call checks everything again and changes nothing.

source("scripts/_common.R")

git <- function(...) {
  out <- suppressWarnings(system2("git", c(...), stdout = TRUE, stderr = TRUE))
  if (!is.null(attr(out, "status")) && attr(out, "status") != 0L)
    stop("git ", paste(c(...), collapse = " "), " failed:\n", paste(out, collapse = "\n"), call. = FALSE)
  out
}

## ---- 1. upstream/ ------------------------------------------------------------------------------
if (!dir.exists(MFW_UPSTREAM)) {
  message("cloning ", MFW_GITHUB, "@", MFW_TAG, " into upstream/")
  invisible(git("-c", "advice.detachedHead=false", "clone", "--quiet", "--branch", MFW_TAG, "--depth", "1",
      paste0("https://github.com/", MFW_GITHUB), MFW_UPSTREAM))
}
head <- git("-C", MFW_UPSTREAM, "rev-parse", "HEAD")
if (!identical(head, MFW_TAG_COMMIT))
  stop("upstream/ is at ", head, ", not ", MFW_TAG, " (", MFW_TAG_COMMIT, "). Delete it and run setup.R again.",
       call. = FALSE)
if (length(git("-C", MFW_UPSTREAM, "status", "--porcelain")))
  stop("upstream/ has local changes; it must stay a pristine checkout of ", MFW_TAG, ". ",
       "Delete it and run setup.R again.", call. = FALSE)
message("upstream/ is a clean checkout of ", MFW_TAG, " (", MFW_TAG_COMMIT, ")")

## ---- 2. lib/ -----------------------------------------------------------------------------------
dir.create(MFW_LIB, showWarnings = FALSE)
.libPaths(c(MFW_LIB, .libPaths()))
desc <- suppressWarnings(utils::packageDescription("malariafwd", lib.loc = MFW_LIB))
have <- if (inherits(desc, "packageDescription")) desc$RemoteSha else NULL
if (!identical(have, MFW_TAG_COMMIT)) {
  if (!requireNamespace("remotes", quietly = TRUE)) stop("install.packages(\"remotes\") first.", call. = FALSE)
  message("installing ", MFW_GITHUB, "@", MFW_TAG, " into lib/")
  remotes::install_github(paste0(MFW_GITHUB, "@", MFW_TAG), lib = MFW_LIB, upgrade = "never",
                          force = TRUE, build_vignettes = FALSE, quiet = TRUE)
} else message("lib/ already holds malariafwd ", MFW_TAG)

## ---- 3. the build, by commit, here and in a worker; the model, byte for byte -------------------
mfw_attach()
mfw_check_workers()
model_lib <- unname(tools::md5sum(slim_model()))
model_tag <- unname(tools::md5sum(file.path(MFW_UPSTREAM, "inst", "slim", "malariafwd_vivax.slim")))
if (!identical(model_lib, model_tag))
  stop("the installed model (md5 ", model_lib, ") differs from the tag's (", model_tag, ").", call. = FALSE)
message("malariafwd ", packageVersion("malariafwd"), " from lib/, commit ", MFW_TAG_COMMIT,
        ", in this session and in a worker; model md5 ", model_lib)

## ---- 4. SLiM, Python, tskit ----------------------------------------------------------------------
cs <- check_setup()
print(cs)
needed <- cs$ok %in% FALSE & !cs$component %in% c("ggplot2", "patchwork")
if (any(needed)) stop("check_setup() found a problem with: ", paste(cs$component[needed], collapse = ", "),
                      ". See the advice above.", call. = FALSE)

## ---- 5. results/environment.tsv ----------------------------------------------------------------
dir.create(RESULTS_DIR, showWarnings = FALSE)
env <- rbind(mfw_machine(), mfw_software())
data.table::fwrite(env, file.path(RESULTS_DIR, "environment.tsv"), sep = "\t")
print(env)
message("setup complete")
