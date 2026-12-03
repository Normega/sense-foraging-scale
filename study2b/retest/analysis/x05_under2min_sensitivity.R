# x05: R1 and R5a without the follow-up sessions completed in under 2 minutes.
# EXPLORATORY, NOT REGISTERED.
#
# The retest's OSF deviation note, section 4: "Three completions took under 2 minutes on the
# platform clock (fastest 50 s); all passed both attention checks. As registered, none is
# excluded. An exploratory sensitivity analysis reruns R1 and R5a without completions under
# 2 minutes and is labelled exploratory." Specified 30 November 2026 (manuscript plan, "run
# first"), after the one real-mode run had been seen.
#
#   duration  the platform clock: the retest schedule row's completed_at (server) minus the
#             session's start as 01 defines it (t2_started_at: the earliest step entry, else
#             the earliest submission). Read from the same extract 01 read (P$t2_file), with
#             01's own timestamp parser. Beside it, for the record, the step log's own span
#             (last step exit minus first step entry, both the browser's clock).
#   dropped   analysable participants whose duration is under 120 s (counts and arms only;
#             codes are never written or printed). On this clock the real data give 5 of the
#             296 (fastest 83 s), not the note's 3; the 50 s session is one of the 4 that
#             Study 2b's exclusions already leave out (6 under 120 s over all 300 opened).
#   reruns    on the remaining participants, with the pipeline's own functions: R1 (sfr_icc:
#             ICC(A,1), F-based 95% CI, SEM and SDC as 02; vignette arm, no-vignette arm,
#             pooled) and R5a (sfr_tost: arm coefficient over T1 SD, 90% CI within +/-0.20, as
#             06), for the SFS-8 (registered) and the SFS-7.
#   primary   the same functions on all 296 (must reproduce 02's ICCs and 06's R5a for the
#             8; the run stops otherwise), beside the reduced sample.
# Writes aggregates only:
#   output/real/x05_durations.csv (counts by threshold and arm), x05_under2min_sensitivity.csv,
#   x05_under2min_sensitivity.json (unrounded)
# Run from the repo root:  SFR_MODE=real Rscript study2b/retest/analysis/x05_under2min_sensitivity.R

# Set Up ---------
## Load libraries ---------
packages <- c("jsonlite", "data.table", "lavaan", "psych", "irr", "MASS")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
options(readr.show_col_types = FALSE)
for (thispack in packages) {
  library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE)
}

## Settings ---------
source("study2b/retest/analysis/config.R")
stopifnot(SFR$mode == "real", !SFR$in_window)
T0 <- Sys.time()
P <- readRDS(sfr_derived("prepared")); SC <- P$scores
CUT <- 120   # seconds
# 01's own timestamp parser (01_prepare.R defines it at top level; only that definition is evaluated).
local({
  ex <- parse(file.path(SFR_ROOT, "01_prepare.R"))
  hit <- Filter(function(e) is.call(e) && identical(as.character(e[[1]]), "<-") && identical(as.character(e[[2]]), "ts_parse"), as.list(ex))
  stopifnot(length(hit) == 1)
  eval(hit[[1]], envir = globalenv())
})

## Durations ---------
stopifnot(file.exists(P$t2_file))
x <- fromJSON(P$t2_file, simplifyVector = FALSE)
rows <- if (!is.null(names(x)) && "rows" %in% names(x)) x$rows else x
src <- vapply(rows, function(r) r$source %||% NA_character_, "")
chr <- function(v) if (is.null(v) || is.list(v)) NA_character_ else as.character(v)
SCH <- rbindlist(lapply(rows[src == "schedule"], function(r) data.table(participant = r$participant, schedule_id = r$schedule_id,
  completed_at = ts_parse(list(r$schedule_completed_at)), t2_started_at = ts_parse(list(r$t2_started_at)))))
SCH <- SCH[!is.na(t2_started_at)]                     # opened rows only (01's reading)
stopifnot(!anyDuplicated(SCH$participant))
STP <- rbindlist(lapply(rows[src == "step"], function(r) data.table(schedule_id = r$schedule_id,
  entered = ts_parse(list(r$entered_at)), exited = ts_parse(list(r$exited_at)))))
SPAN <- STP[, .(step_span = as.numeric(difftime(max(exited, na.rm = TRUE), min(entered, na.rm = TRUE), units = "secs"))), by = schedule_id]
SCH <- merge(SCH, SPAN, by = "schedule_id", all.x = TRUE)
# Every opened session, the 4 that Study 2b excluded included (the deviation note's count may
# have been taken over these): counts only.
SCH[, secs_all := as.numeric(difftime(completed_at, t2_started_at, units = "secs"))]
all_opened <- list(n_opened = nrow(SCH), n_under_120 = sum(SCH$secs_all < CUT, na.rm = TRUE),
                   n_under_120_not_analysable = sum(SCH$secs_all < CUT & !SCH$participant %in% P$meta$participant, na.rm = TRUE),
                   fastest_secs = min(SCH$secs_all, na.rm = TRUE))
an <- P$meta[, .(participant, arm, t2_started_01 = t2_started_at)]
DU <- merge(an, SCH, by = "participant", all.x = TRUE, sort = FALSE)
stopifnot(nrow(DU) == nrow(SC), all(!is.na(DU$t2_started_at)),
          max(abs(as.numeric(difftime(DU$t2_started_at, DU$t2_started_01, units = "secs")))) < 1e-3)
DU[, secs := as.numeric(difftime(completed_at, t2_started_at, units = "secs"))]
DU <- DU[match(SC$participant, participant)]
stopifnot(identical(DU$participant, SC$participant))
n_no_completion <- sum(is.na(DU$secs))
fast <- !is.na(DU$secs) & DU$secs < CUT
fast_steps <- !is.na(DU$step_span) & DU$step_span < CUT
dur_tab <- rbind(
  data.table(clock = "platform: completed_at - first step entry", threshold_secs = c(60, 90, 120, 180, 300),
             n = sapply(c(60, 90, 120, 180, 300), function(k) sum(DU$secs < k, na.rm = TRUE)),
             vignettes = sapply(c(60, 90, 120, 180, 300), function(k) sum(DU$secs < k & DU$arm == "vignettes", na.rm = TRUE)),
             no_vignettes = sapply(c(60, 90, 120, 180, 300), function(k) sum(DU$secs < k & DU$arm == "no_vignettes", na.rm = TRUE))),
  data.table(clock = "step log: last exit - first entry (browser)", threshold_secs = c(60, 90, 120, 180, 300),
             n = sapply(c(60, 90, 120, 180, 300), function(k) sum(DU$step_span < k, na.rm = TRUE)),
             vignettes = sapply(c(60, 90, 120, 180, 300), function(k) sum(DU$step_span < k & DU$arm == "vignettes", na.rm = TRUE)),
             no_vignettes = sapply(c(60, 90, 120, 180, 300), function(k) sum(DU$step_span < k & DU$arm == "no_vignettes", na.rm = TRUE))))
fast_summary <- list(n_analysable = nrow(DU), n_without_completion_time = n_no_completion,
  n_under_120 = sum(fast), by_arm = as.list(table(factor(DU$arm[fast], c("vignettes", "no_vignettes")))),
  fastest_secs = min(DU$secs, na.rm = TRUE), fastest_three_secs = sort(DU$secs)[1:3],
  median_secs = median(DU$secs, na.rm = TRUE),
  under_120_by_step_log = sum(fast_steps), agree_with_step_log = sum(fast & fast_steps),
  checks_failed_among_dropped = sum(P$meta$checks_failed[fast]),
  flagged_one_check_among_dropped = sum(P$meta$flag_one_check[fast]),
  all_opened_sessions = all_opened)
sfr_log(sprintf("under %d s: %d (vignettes %d, no vignettes %d); fastest %.0f s; median %.0f s; %d without a completion time",
                CUT, sum(fast), fast_summary$by_arm$vignettes, fast_summary$by_arm$no_vignettes, fast_summary$fastest_secs,
                fast_summary$median_secs, n_no_completion))

## Reruns ---------
FORMS <- c(sf8 = "SFS-8 (registered)", sf7 = "SFS-7")
run <- function(keep, sample_label) {
  S <- SC[keep]
  arms <- list(vignettes = S$arm == "vignettes", no_vignettes = S$arm == "no_vignettes", pooled = rep(TRUE, nrow(S)))
  icc <- rbindlist(lapply(names(FORMS), function(f) rbindlist(lapply(names(arms), function(a) {
    w <- arms[[a]]; r <- sfr_icc(S[[paste0(f, "_t1")]][w], S[[paste0(f, "_t2")]][w])
    data.table(sample = sample_label, analysis = "R1", form = f, arm = a, n = r$n, estimate = r$icc, lower = r$lower, upper = r$upper,
               sem = r$sem, sdc = r$sdc, sd_pooled = r$sd_pooled,
               decision = if (a == "vignettes") (if (isTRUE(r$lower >= SFR$r1_lower)) "holds" else "does not hold") else NA_character_)
  }))))
  r5 <- rbindlist(lapply(names(FORMS), function(f) {
    t <- sfr_tost(S[[paste0(f, "_t2")]], S$arm01, S[[paste0(f, "_t1")]])
    data.table(sample = sample_label, analysis = "R5a", form = f, arm = "both", n = t$n, estimate = t$d, lower = t$ci90[1], upper = t$ci90[2],
               p_tost = t$p_tost, ci95_lower = t$ci95[1], ci95_upper = t$ci95[2], sd_t1 = t$sd_t1, n_vignettes = t$n_arm0, n_no_vignettes = t$n_arm1,
               decision = if (t$equivalent) "equivalent" else "not shown equivalent")
  }))
  rbind(icc, r5, fill = TRUE)
}
RES <- rbind(run(rep(TRUE, nrow(SC)), "all analysable (primary)"), run(!fast, "without completions under 2 minutes"), fill = TRUE)

## Check: the primary sample reproduces 02 and 06 ---------
I02 <- as.data.table(fromJSON(sfr_out("02_r1_decision.json"))$icc_table)
R06 <- fromJSON(sfr_out("06_r5_decision.json"))$R5a
for (f in names(FORMS)) for (a in c("vignettes", "no_vignettes", "pooled")) {
  mine <- RES[sample == "all analysable (primary)" & analysis == "R1" & form == f & arm == a]
  ref <- I02[sample == a & measure == f]
  stopifnot(nrow(ref) == 1, mine$n == ref$n, abs(mine$estimate - ref$icc) < 1e-10, abs(mine$lower - ref$lower) < 1e-10,
            abs(mine$upper - ref$upper) < 1e-10, abs(mine$sem - ref$sem) < 1e-10)
}
m8 <- RES[sample == "all analysable (primary)" & analysis == "R5a" & form == "sf8"]
stopifnot(m8$n == R06$n, abs(m8$estimate - R06$d) < 1e-10, abs(m8$lower - R06$ci90[1]) < 1e-10, abs(m8$upper - R06$ci90[2]) < 1e-10,
          (m8$decision == "equivalent") == isTRUE(R06$holds))
sfr_log("primary sample reproduces 02's ICCs (8 and 7, every arm) and 06's R5a for the 8")

## Decisions ---------
cmp <- merge(RES[sample == "all analysable (primary)", .(analysis, form, arm, primary_estimate = estimate, primary_lower = lower,
                                                          primary_upper = upper, primary_decision = decision)],
             RES[sample != "all analysable (primary)", .(analysis, form, arm, n_reduced = n, reduced_estimate = estimate, reduced_lower = lower,
                                                          reduced_upper = upper, reduced_decision = decision)], by = c("analysis", "form", "arm"), sort = FALSE)
cmp[, decision_changes := !is.na(primary_decision) & primary_decision != reduced_decision]

## Write ---------
num <- function(DT, k = 4) { cols <- names(DT)[vapply(DT, is.double, TRUE)]; DT[, (cols) := lapply(.SD, function(x) round(x, k)), .SDcols = cols]; DT }
fwrite(dur_tab, sfr_out("x05_durations.csv"))
fwrite(num(copy(RES)), sfr_out("x05_under2min_sensitivity.csv"))
write_json(list(
  analysis = "x05: R1 and R5a without follow-up sessions completed in under 2 minutes. EXPLORATORY, NOT REGISTERED (deviation note section 4); specified 30 November 2026 after the real-mode run.",
  clock = "Platform clock: the retest schedule row's completed_at (server) minus 01's t2_started_at (earliest step entry, else earliest submission).",
  under_2_minutes = fast_summary, durations = dur_tab, results = RES, comparison = cmp,
  any_decision_changes = any(cmp$decision_changes),
  minutes = as.numeric(difftime(Sys.time(), T0, units = "mins"))),
  sfr_out("x05_under2min_sensitivity.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null")
print(dur_tab)
print(num(copy(cmp), 3))
sfr_log("x05 done; any decision changes: ", any(cmp$decision_changes))
