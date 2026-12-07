## 01_table_s1.R -- Table S1 (Supplementary Note S1): the selected parameters, their units and their
## defaults, read from the installed v0.1.0 (param_info() and vivax_params()) rather than typed.
##
##   Rscript scripts/01_table_s1.R              # seconds; runs no simulation
##
## The "meaning and units" column is the supplement's own wording; the default is the package's, and
## the script stops if one differs from the default the supplement prints. The package's source column
## is kept for reference: its RECOMB_RATE entry cites Jiang et al. (2011), while the rate itself
## (7.4e-7 per bp, 13.5 kb per cM) is the mean over three crosses of Miles et al. (2016), which the
## supplement cites; the package's citation is corrected in the next release.
##
## Writes results/table_s1.tsv.

source("scripts/_common.R")
mfw_attach()
suppressPackageStartupMessages(library(data.table))

S1 <- data.table(
  name = c("BITING_RATE", "P_TRANS_HV", "P_TRANS_VH", "EIP_DAYS", "MOSQ_LIFESPAN", "LAMBDA_OOCYSTS",
           "LAMBDA_SPOROZOITES", "RECOMB_RATE", "P_PRIMARY", "NU_HYPNOZOITE_BATCH", "ALPHA_ACTIVATE",
           "MU_HYPNOZOITE", "K_LATENCY", "DELTA_LATENCY", "MEAN_BLOOD_STAGE_DURATION", "BLOODCURE_COVERAGE",
           "P_DETECT_PRIMARY", "P_DETECT_RELAPSE"),
  meaning = c("Bite probability per mosquito per day", "Probability of uptake from an infectious host",
              "Probability of transmission from an infectious mosquito", "Extrinsic incubation period in days",
              "Mean adult lifespan in days", "Oocyst count parameter before truncation",
              "Product count parameter before truncation", "Within-chromosome crossover rate per bp",
              "Primary establishment per transmitted lineage, p", "Mean hypnozoite count per successful bite, ν",
              "Activation per eligible hypnozoite per day, f", "Death per hypnozoite per day, μ",
              "Number of latency stages, m", "Progression per latent batch per day, δ",
              "Mean untreated patent duration in days, d", "Treatment probability given detection",
              "Detection of a primary infection or import", "Detection of a relapse"),
  ## as the supplement prints them
  printed = c("0.10", "0.50", "0.50", "10", "10", "2", "2", "−1 (map rate)", "1", "3", "1/170", "1/442",
              "0", "1/100", "60", "0", "1", "1"))

p <- vivax_params()
pi <- as.data.table(param_info())
S1[, default := vapply(name, function(n) p[[n]], numeric(1))]
S1[, default_in_dictionary := pi$default[match(name, pi$name)]]
S1[, package_source := pi$source[match(name, pi$name)]]
## the printed value, as a number ("1/170" -> 1/170; "-1 (map rate)" -> -1)
num <- function(x) vapply(sub(" .*", "", gsub("−", "-", x)), function(s) eval(parse(text = s)), numeric(1))
S1[, printed_ok := abs(num(printed) - default) < 1e-12]
if (!all(S1$printed_ok)) { print(S1[printed_ok == FALSE]); stop("Table S1 prints a default the package does not have", call. = FALSE) }
fwrite(S1[, .(parameter = name, meaning, default = printed, value = default, package_source)],
       file.path(RESULTS_DIR, "table_s1.tsv"), sep = "\t")
message("wrote results/table_s1.tsv: every printed default is the package's")
