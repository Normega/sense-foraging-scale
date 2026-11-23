# Sense Foraging Study 2b follow-up (retest): settings shared by every script.
#
# The analysis the follow-up's preregistration specifies (study2b/retest/
# preregistration_draft.md, Section 5; once filed, OSF governs). Every place where the
# text allows more than one reading carries a comment starting "PREREG:" naming the
# reading taken; README.md lists them.
#
# This file sources Study 2b's config.R and sf2b_models.R, so every model setting, rule
# threshold (H1, H8) and helper is 2b's own, then adds the follow-up's.
#
# MODE (SFR_MODE).
#   "simulated"  T1 is Study 2b's own simulated world (study2b/analysis/00_simulate.R
#                and 01_prepare.R, run by 00_simulate.R here into SFR data_dir/sim_t1,
#                never into Study 2b's data folder); T2 is simulated from KNOWN values
#                by 00_simulate.R. 99_check_recovery.R compares.
#   "permuted"   every item's answers shuffled across participants (T1 and T2), before
#                anything structural is computed. Exclusions, attention checks, arm and
#                dates stay real. SFR_DATA says which data are shuffled: "real" (the
#                default: the soft launch) or "simulated" (checking the permuted path).
#   "real"       the answers. Only after the follow-up's preregistration is filed.
#   "dryrun"     01_prepare.R only: reads a STAFF dry-run extract (SFR_EXTRACT=<path>,
#                extract.sql run against the retired dry-run study) to prove the real
#                reader parses platform data. T1 is a small FAKE table built in 01 (never
#                Study 2b's data); staff tests are kept so the join and the exclusions run.
#                SFR_DATA_DIR must be set and must not be under radlab_data (scratch only).
# SFR_EXTRACT (real, permuted, dryrun): the extract to read; default the newest
#   raw/extract_*.json in SFR_DATA_DIR (required in dryrun).
# SFR_ARM_EFFECT (simulated only): the planted arm difference in the 8's second-session
#   observed score, in first-session SDs (default 0). Output tag "simulated_arm<x>".
# SFR_IN_WINDOW=1: the sensitivity analysis (Section 5, "Data exclusion"): participants
#   whose interval is outside 14-21 days are left out. Output tag "<tag>_in_window".
#
# DATA. Participant data never live in the repo. They sit in SFR_DATA_DIR (default
# F:/radlab_data/sf_study2b_retest):
#   raw/             the follow-up's export (real: format not yet known, 01 stops);
#                    simulated_t2.json (00_simulate.R)
#   sim_t1/          Study 2b's simulated world (SF2B_DATA_DIR in simulated runs only)
#   derived/         R objects, per tag
#   output/<tag>/    tables, the decisions JSON and the markdown summary (aggregates only)
# T1 in real mode is Study 2b's prepared object, read through Study 2b's own config.R
# (sf2b_derived("sf2b") under SF2B_DATA_DIR, default F:/radlab_data/sf_study2b).
#
# Run from the repo root:  SFR_MODE=simulated Rscript study2b/retest/analysis/run_all.R

# Set Up ---------
## Load libraries ---------
packages <- c("jsonlite", "data.table", "lavaan", "psych", "irr", "MASS")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
for (thispack in packages) {
  library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE)
}

SFR_ROOT <- "study2b/retest/analysis"
local({
  mode <- Sys.getenv("SFR_MODE", "simulated")
  stopifnot(mode %in% c("simulated", "permuted", "real", "dryrun"))
  data <- if (mode == "permuted") Sys.getenv("SFR_DATA", "real") else if (mode == "simulated") "simulated" else "real"
  stopifnot(data %in% c("simulated", "real"))
  dir <- Sys.getenv("SFR_DATA_DIR", "F:/radlab_data/sf_study2b_retest")
  # Study 2b's config reads these when it is sourced, below.
  if (mode == "dryrun") {
    # Staff dry-run data only, written to scratch; Study 2b's folder is never pointed at.
    if (!nzchar(Sys.getenv("SFR_DATA_DIR"))) stop("SFR_MODE=dryrun needs SFR_DATA_DIR (a scratch folder, never radlab_data)")
    if (grepl("radlab_data", normalizePath(dir, winslash = "/", mustWork = FALSE), ignore.case = TRUE))
      stop("SFR_MODE=dryrun: SFR_DATA_DIR must not be under radlab_data")
    if (!nzchar(Sys.getenv("SFR_EXTRACT"))) stop("SFR_MODE=dryrun needs SFR_EXTRACT=<the dry-run extract's JSON>")
    Sys.setenv(SF2B_MODE = "simulated", SF2B_DATA_DIR = file.path(dir, "no_t1"))
  } else if (data == "simulated") {
    Sys.setenv(SF2B_MODE = "simulated", SF2B_DATA_DIR = file.path(dir, "sim_t1"))
  } else {
    # PREREG: in permuted mode T1 comes from Study 2b's PERMUTED prepared object, so a
    # permuted run never holds real first-session answers in memory; it is shuffled
    # again here, within the follow-up's sample, with the T2 answers.
    Sys.setenv(SF2B_MODE = if (mode == "real") "real" else "permuted")
    if (!nzchar(Sys.getenv("SF2B_DATA_DIR"))) Sys.setenv(SF2B_DATA_DIR = "F:/radlab_data/sf_study2b")
  }
})

source("study2b/analysis/config.R")
source("study2b/analysis/sf2b_models.R")

SFR <- list(
  mode     = Sys.getenv("SFR_MODE", "simulated"),
  data     = if (Sys.getenv("SFR_MODE", "simulated") == "permuted") Sys.getenv("SFR_DATA", "real") else
               if (Sys.getenv("SFR_MODE", "simulated") == "simulated") "simulated" else "real",
  data_dir = Sys.getenv("SFR_DATA_DIR", "F:/radlab_data/sf_study2b_retest"),
  arm_effect = as.numeric(Sys.getenv("SFR_ARM_EFFECT", "0")),
  in_window  = Sys.getenv("SFR_IN_WINDOW", "0") == "1",

  # ---- seeds (recorded) -----------------------------------------------------------------
  seed      = 20261201,   # permutation
  seed_boot = 20261202,   # R1 and R5 bootstraps
  seed_sim  = as.integer(Sys.getenv("SFR_SEED_SIM", "20261203")),   # simulated mode only

  # ---- the follow-up's instruments ----------------------------------------------------------
  # The follow-up's definitions in study2b/materials/ (sf2b-retest-candidates,
  # sf2b-ffmq-observing, sf2b-retest-practice); sfr_check_materials() checks every id,
  # key and check value below against them and stops on a mismatch.
  slug_scale      = "sf2b-scale",                 # unchanged from Study 2b
  slug_candidates = "sf2b-retest-candidates",
  slug_observing  = "sf2b-ffmq-observing",
  slug_change     = "sf2b-retest-practice",
  change_item     = "sfrp_change",            # no / started / stopped / changed_freq
  candidates      = sprintf("sfr_%02d", 1:10),
  cand_reversed   = sprintf("sfr_%02d", 1:9),     # C1-C9 reverse-keyed, C10 forward
  cand_check      = "sfr_attn_disagree",          # correct answer 2 ("Disagree")
  cand_check_value = 2,
  c9 = "sfr_09", c10 = "sfr_10",
  observing       = c("ffmq_01", "ffmq_06", "ffmq_11"),   # FFMQ-15 Observing (sf2-ffmq15.json)
  u4              = "sf2b_07",

  # ---- registered thresholds (Section 5) ----------------------------------------------------
  r1_lower   = .70,                      # R1: the ICC's 95% lower bound
  r3_loading = .40,                      # R3 criterion 2
  r3_pna_max = .05,                      # criterion 3
  r3_top_share = c(.15, .85),            # criterion 4: share answering 5 or 6
  r3_resid   = .15,                      # criteria 5 and 6 (Norm 23 Nov: .10 failed clean candidates ~60% of the time at n = 300)
  r3_tie     = .02,                      # tie-break 2
  r4b_loading = .40,
  r5a_bound  = .20,                      # R5a: +/- 0.20 SD, 90% CI
  interval   = c(14, 21),                # days; outside is flagged, kept
  min_answered = c(sf8 = 7, sf7 = 6, sf10 = 9),
  boot       = as.integer(Sys.getenv("SFR_BOOT", "2000"))
)
stopifnot(SFR$mode %in% c("simulated", "permuted", "real", "dryrun"), is.finite(SFR$arm_effect))
if (SFR$mode != "simulated" && SFR$arm_effect != 0) stop("SFR_ARM_EFFECT is for simulated mode only")
SFR$tag <- switch(SFR$mode,
  simulated = if (SFR$arm_effect != 0) sprintf("simulated_arm%s", format(SFR$arm_effect)) else "simulated",
  permuted  = if (SFR$data == "simulated") "permuted_sim" else "permuted",
  real      = "real",
  dryrun    = "dryrun")
if (SFR$in_window) SFR$tag <- paste0(SFR$tag, "_in_window")
# Safety: a simulated T1 must never be written to, or read from, Study 2b's real folder.
if (SFR$data == "simulated") stopifnot(normalizePath(SF2B$data_dir, mustWork = FALSE) ==
                                         normalizePath(file.path(SFR$data_dir, "sim_t1"), mustWork = FALSE))

sfr_path <- function(...) file.path(SFR$data_dir, ...)
# The extract the real reader reads (01_prepare.R): SFR_EXTRACT, else the newest raw/extract_*.json.
sfr_extract_file <- function() {
  f <- Sys.getenv("SFR_EXTRACT", "")
  if (nzchar(f)) { if (!file.exists(f)) stop("SFR_EXTRACT=", f, ": no such file"); return(f) }
  f <- tail(sort(list.files(sfr_path("raw"), "^extract_.*\\.json$", full.names = TRUE)), 1)
  if (!length(f)) stop("no raw/extract_*.json in ", sfr_path("raw"), ": run extract.sql first (README)")
  f
}
sfr_out <- function(..., tag = SFR$tag) {
  d <- sfr_path("output", tag); dir.create(d, recursive = TRUE, showWarnings = FALSE)
  file.path(d, ...)
}
sfr_derived <- function(name, tag = SFR$tag) {
  dir.create(sfr_path("derived"), recursive = TRUE, showWarnings = FALSE)
  sfr_path("derived", sprintf("%s_%s.rds", name, tag))
}
sfr_log <- function(...) cat(sprintf("[retest %s %s] ", SFR$tag, format(Sys.time(), "%H:%M:%S")), ..., "\n", sep = "")

# Checks the ids above against the follow-up's materials (stops if a file is missing
# only in real mode; simulated and permuted runs note it).
sfr_check_materials <- function() {
  f <- file.path(SF2B$materials, paste0(SFR$slug_candidates, ".json"))
  if (!file.exists(f)) { if (SFR$mode == "real") stop(f, " missing"); sfr_log("NOTE: ", f, " not in the repo; ids unchecked"); return(invisible(FALSE)) }
  d <- fromJSON(f, simplifyVector = FALSE)
  ids <- sf2b_ids(d)
  stopifnot(all(SFR$candidates %in% ids))
  if (!is.null(d$attention_checks)) {
    stopifnot(length(d$attention_checks) == 1)
    if (names(d$attention_checks) != SFR$cand_check || d$attention_checks[[1]] != SFR$cand_check_value)
      stop("the candidates' attention check in ", f, " is ", names(d$attention_checks), " = ", d$attention_checks[[1]],
           "; config.R says ", SFR$cand_check, " = ", SFR$cand_check_value, ": update SFR$cand_check")
  }
  if (!is.null(d$items)) {
    rv <- vapply(Filter(function(i) i$id %in% SFR$candidates, d$items), function(i) isTRUE(i$reverse_keyed), TRUE)
    if (length(rv) == 10) stopifnot(setequal(SFR$candidates[rv], SFR$cand_reversed))
  }
  if (!is.null(d$scoring$reverse_items)) stopifnot(setequal(unlist(d$scoring$reverse_items), SFR$cand_reversed))
  o <- file.path(SF2B$materials, paste0(SFR$slug_observing, ".json"))
  if (file.exists(o)) { od <- fromJSON(o, simplifyVector = FALSE); stopifnot(identical(sf2b_ids(od), SFR$observing)) }
  else if (SFR$mode == "real") stop(o, " missing")
  pr <- file.path(SF2B$materials, paste0(SFR$slug_change, ".json"))
  if (file.exists(pr)) stopifnot(identical(sf2b_ids(fromJSON(pr, simplifyVector = FALSE)), SFR$change_item))
  else if (SFR$mode == "real") stop(pr, " missing")
  invisible(TRUE)
}

source(file.path(SFR_ROOT, "sfr_models.R"))
