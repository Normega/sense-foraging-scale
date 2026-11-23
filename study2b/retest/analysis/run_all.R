# Runs the follow-up's pipeline in order. From the repo root:
#   SFR_MODE=simulated Rscript study2b/retest/analysis/run_all.R   00_simulate first, 99_check_recovery last
#   SFR_MODE=simulated SFR_ARM_EFFECT=0.4 Rscript ...                  the same with a planted arm effect (R5a should fail)
#   SFR_MODE=permuted SFR_DATA=simulated Rscript ...                   the permuted path on simulated data
#   SFR_MODE=permuted Rscript ...                                      the soft launch (real export, answers shuffled)
#   SFR_MODE=real Rscript ...                                          only after the follow-up's registration is filed
# Each run is followed by the interval sensitivity analysis (SFR_IN_WINDOW=1: intervals
# outside 14-21 days left out; steps 01-06, output/<tag>_in_window/), then 09_report.
# SFR_BOOT sets the bootstrap resamples (registered 2,000), SF2B_CORES the workers,
# SFR_FROM=<step> starts part-way, SFR_SKIP_SENSITIVITY=1 skips the sensitivity rerun.

# Set Up ---------
## Load libraries ---------
packages <- c("jsonlite", "data.table", "lavaan", "psych", "irr", "MASS")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
for (thispack in packages) {
  library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE)
}

Sys.setenv(SFR_IN_WINDOW = "0")
source("study2b/retest/analysis/config.R")
if (SFR$mode == "dryrun") stop("SFR_MODE=dryrun runs 01_prepare.R alone (README, \"Dry run\"), not the pipeline")
steps <- c("01_prepare", "02_r1_icc", "03_r2_invariance", "04_r3_replacement", "05_r4_motive", "06_r5_arms")
if (SFR$mode == "simulated") steps <- c("00_simulate", steps)
if (SFR$mode == "permuted" && SFR$data == "simulated" && !file.exists(sfr_path("raw", "simulated_t2.json")))
  stop("no simulated T2: run SFR_MODE=simulated first")
from <- Sys.getenv("SFR_FROM", "")
run <- function(s, window) {
  Sys.setenv(SFR_IN_WINDOW = if (window) "1" else "0")
  source("study2b/retest/analysis/config.R")
  sfr_log("==== ", s)
  t0 <- Sys.time()
  source(sprintf("study2b/retest/analysis/%s.R", s), local = new.env())
  round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2)
}
times <- list()
todo <- if (nzchar(from)) steps[which(steps == from):length(steps)] else steps
for (s in todo) times[[s]] <- run(s, FALSE)
if (Sys.getenv("SFR_SKIP_SENSITIVITY") != "1")
  for (s in setdiff(todo, "00_simulate")) times[[paste0(s, " (in window)")]] <- run(s, TRUE)
times[["09_report"]] <- run("09_report", FALSE)
if (SFR$mode == "simulated") times[["99_check_recovery"]] <- run("99_check_recovery", FALSE)
Sys.setenv(SFR_IN_WINDOW = "0"); source("study2b/retest/analysis/config.R")
fwrite(data.table(step = names(times), minutes = unlist(times), resamples = SFR$boot, cores = SF2B$cores),
       sfr_out(if (nzchar(from)) "run_times_partial.csv" else "run_times.csv"))
sfr_log("done in ", sum(unlist(times)), " minutes; outputs in ", sfr_out(""))
