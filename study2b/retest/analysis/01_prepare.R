# 01: from the follow-up's export and Study 2b's prepared object to one analysis row per
# returning participant (Section 5, "Data exclusion" and "Missing data"; Section 4, "Indices").
#
#   T1        Study 2b's prepared object, through Study 2b's own config.R:
#             readRDS(sf2b_derived("sf2b")) under SF2B_DATA_DIR (real: Study 2b's folder;
#             simulated: <SFR data_dir>/sim_t1). Its exclusions are Study 2b's: only its
#             analysable participants (A$meta) have T1 rows. Dryrun mode: a small fake
#             table built below (never Study 2b's data).
#   T2        real, permuted, dryrun: extract.sql's JSON, read by sfr_read_real_t2()
#             (SFR_EXTRACT, else the newest raw/extract_*.json); simulated: 00_simulate.R's.
#   excluded  staff tests; participants Study 2b excluded (not in its analysable set);
#             no submitted T2 scale (PREREG: not listed in Section 5, but nothing can be
#             analysed without it; counted in the flow); failing BOTH T2 attention
#             checks (the scale's sf2b_attn_agree = 5 and the candidates' check = 2). A
#             check not reached is not a failure (Study 2b's rule).
#   first     each questionnaire's first complete submission (resubmission_of rows
#             dropped first; a later re-entry never replaces it).
#   flagged   one T2 check failed; interval outside 14-21 days. Flags never exclude,
#             except the interval in the sensitivity run (SFR_IN_WINDOW=1), which leaves
#             those participants out.
#   interval  PREREG: whole calendar days (UTC) between the two sessions' starts, so a
#             session on 6 December after one on 15 November is day 21 (Section 3,
#             "Stopping rule"), inside the window.
# In permuted mode every item's answers (T1 scale, every T1 validity measure, T2 scale,
# candidates with their "Prefer not to answer", T2 Observing) are shuffled across the
# participants who answered that questionnaire, before any score is computed. Arm, dates,
# checks and exclusions stay real.

# Set Up ---------
## Load libraries ---------
packages <- c("jsonlite", "data.table", "lavaan", "psych", "irr", "MASS")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
for (thispack in packages) {
  library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE)
}

source("study2b/retest/analysis/config.R")
sfr_check_materials()

ts_parse <- function(x) {
  x <- unlist(lapply(x, function(v) if (is.null(v)) NA_character_ else v))
  off <- ifelse(grepl("[+-][0-9]{2}(:?[0-9]{2})?$", x), sub(".*([+-][0-9]{2})(:?([0-9]{2}))?$", "\\1\\3", x), "+00")
  base <- sub("[+-][0-9]{2}(:?[0-9]{2})?$", "", sub("Z$", "", sub("T", " ", x)))
  t <- as.POSIXct(base, tz = "UTC", format = "%Y-%m-%d %H:%M:%OS")
  h <- as.numeric(substr(off, 1, 3)); m <- suppressWarnings(as.numeric(substr(off, 4, 5))); m[is.na(m)] <- 0
  t - sign(h) * (abs(h) * 3600 + m * 60)
}
num <- function(v) if (is.null(v) || is.list(v) || is.character(v)) NA_real_ else as.numeric(v)
opt <- function(v) if (is.list(v) && !is.null(v$option_id)) v$option_id else NA_character_   # Study 2b's
chr <- function(v) if (is.null(v) || is.list(v)) NA_character_ else as.character(v)           # Study 2b's

## The T2 export ---------
# THE REAL READER (real, permuted and dryrun modes). Reads extract.sql's JSON (the Supabase
# CLI's {"rows": [...]}, or a bare array; one row per fact, see extract.sql) and returns the
# rows the simulator writes, so everything below runs identically on both:
#   one "session" row per OPENED retest: participant, is_test, arm, t1_started_at,
#     t2_started_at, session_completed (the retest schedule row's completed_at is set),
#     and, for the record, schedule_status, draw_index, assigned_at, t1_start_from;
#   one "questionnaire" row per retest submission: participant, slug, received_at,
#     resubmission_of, responses (with _order and _timing), step_index, completed_at,
#     presentation_format, response_id;
#   the "step" rows, passed through.
# The registered rules are applied below, as for simulated data: flagged resubmissions
# dropped, then each questionnaire's first complete submission by server received_at;
# "Prefer not to answer" (stored by the platform as the string "pna") is missing.
#   opened    PREREG: a retest schedule row is a follow-up session once it was opened (a
#             step entered or a questionnaire submitted: extract.sql's t2_started_at). A row
#             scheduled and never opened is counted in 01_extract.csv, not in the flow.
#   starts    t1_started_at is Study 2b's session start as Study 2b defines it (decision 45:
#             the earliest step entry of its session, enrolled_at when there is none);
#             t2_started_at the retest's earliest step entry (else its earliest submission).
#             Step entries are stamped by the participant's browser, as in Study 2b.
#   arm       participant_assignments' value at node sf2b_retest_vignettes, "vignettes" or
#             "no_vignettes"; anything else stops. A draw is made on reaching the first step
#             of ANY session of a study with the slot (the dry run drew at its stub session),
#             so 01_extract.csv counts draws made before the retest's schedule row existed.
# It stops on anything it cannot place: an unknown source, one code on two enrollments, two
# opened retest schedule rows or two draws for one person, a submission on no opened retest.
sfr_read_real_t2 <- function(file) {
  x <- fromJSON(file, simplifyVector = FALSE)
  rows <- if (!is.null(names(x)) && "rows" %in% names(x)) x$rows else x
  src <- vapply(rows, function(r) r$source %||% NA_character_, "")
  known <- c("enrollment", "schedule", "assignment", "questionnaire", "step")
  if (any(!src %in% known)) stop(basename(file), ": unknown source(s) ", paste(unique(src[!src %in% known]), collapse = ", "))
  tab <- function(s, f, empty) { l <- rows[src == s]; if (length(l)) rbindlist(lapply(l, f)) else empty }
  ENR <- tab("enrollment", function(r) data.table(participant = r$participant, is_test = isTRUE(r$is_test),
               t1_completed = !is.null(r$t1_completed_at), t1_started_at = chr(r$t1_started_at), t1_start_from = chr(r$t1_start_from)),
             data.table(participant = character(), is_test = logical(), t1_completed = logical(), t1_started_at = character(), t1_start_from = character()))
  SCH <- tab("schedule", function(r) data.table(participant = r$participant, schedule_id = r$schedule_id, schedule_status = chr(r$schedule_status),
               schedule_created_at = chr(r$schedule_created_at), completed = !is.null(r$schedule_completed_at), t2_started_at = chr(r$t2_started_at)),
             data.table(participant = character(), schedule_id = character(), schedule_status = character(), schedule_created_at = character(),
                        completed = logical(), t2_started_at = character()))
  ASG <- tab("assignment", function(r) data.table(participant = r$participant, arm = chr(r$arm), draw_index = as.integer(r$draw_index %||% NA_integer_),
               assigned_at = chr(r$assigned_at)),
             data.table(participant = character(), arm = character(), draw_index = integer(), assigned_at = character()))
  if (anyDuplicated(ENR$participant)) stop(basename(file), ": a participant code on more than one enrollment")
  # PREREG: a second retest schedule row that was never opened (no step entered, no submission) is
  # not a follow-up session (the reading above) and is counted, not analysed. Seen once, 29 Nov 2026:
  # two rows created 52 ms apart by one join (a double request to auto-enroll); one opened and
  # completed, the other empty. Two OPENED rows for one person still stop the run.
  if (anyDuplicated(SCH[!is.na(t2_started_at)]$participant))
    stop(basename(file), ": a participant with more than one opened retest schedule row; decide which counts before reading")
  dup_unopened <- SCH[is.na(t2_started_at) & participant %in% SCH[!is.na(t2_started_at)]$participant]
  if (nrow(dup_unopened)) sfr_log(nrow(dup_unopened), " never-opened duplicate retest schedule row(s) beside an opened one: counted, not analysed")
  if (anyDuplicated(ASG$participant)) stop(basename(file), ": a participant with more than one arm draw")
  if (any(!ASG$arm %in% c("vignettes", "no_vignettes")))
    stop(basename(file), ": arm values ", paste(setdiff(unique(ASG$arm), c("vignettes", "no_vignettes")), collapse = ", "))
  if (any(!SCH$participant %in% ENR$participant) || any(!ASG$participant %in% ENR$participant))
    stop(basename(file), ": a schedule row or draw without an enrollment")
  S <- merge(merge(SCH, ENR, by = "participant", sort = FALSE), ASG, by = "participant", all.x = TRUE, sort = FALSE)
  S[, opened := !is.na(t2_started_at)]
  O <- S[opened == TRUE]
  if (any(is.na(O$arm))) sfr_log("WARNING: ", sum(is.na(O$arm)), " opened retest(s) without an arm draw (the platform draws before the first step; check)")
  q <- rows[src == "questionnaire"]
  q_ok <- vapply(q, function(r) r$schedule_id %in% O$schedule_id, TRUE)
  if (!all(q_ok)) stop(basename(file), ": ", sum(!q_ok), " submission(s) on no opened retest schedule row")
  sessions <- lapply(seq_len(nrow(O)), function(k) with(O[k], list(source = "session", participant = participant, is_test = is_test,
    arm = arm, t1_started_at = t1_started_at, t2_started_at = t2_started_at, session_completed = completed,
    schedule_status = schedule_status, draw_index = draw_index, assigned_at = assigned_at, t1_start_from = t1_start_from)))
  quest <- lapply(q, function(r) list(source = "questionnaire", participant = r$participant, slug = r$slug, received_at = r$received_at,
    resubmission_of = r$resubmission_of, responses = r$responses, step_index = r$step_index, completed_at = r$completed_at,
    presentation_format = r$presentation_format, response_id = r$response_id))
  drawn_early <- !is.na(S$assigned_at) & ts_parse(as.list(S$assigned_at)) < ts_parse(as.list(S$schedule_created_at))
  no_sched <- !ENR$participant %in% SCH$participant
  summary <- data.table(
    step = c("enrollments in the extract", "  staff test enrollments", "  first-session start from a step entry (else enrolled_at)",
             "  completed the first session", "retest schedule rows", "  never opened (not follow-up sessions)",
             "  opened: follow-up sessions", "    vignette arm", "    no-vignette arm", "    without an arm draw (should be 0)",
             "    completed", "enrollments with no retest schedule row", "  of whom completed the first session", "arm draws",
             "  of people with no opened retest", "  made before the person's retest schedule row existed", "retest submissions",
             "  flagged resubmissions (resubmission_of set)", "retest step rows"),
    n = c(nrow(ENR), sum(ENR$is_test), sum(ENR$t1_start_from %in% "step"), sum(ENR$t1_completed), nrow(SCH), sum(!S$opened),
          nrow(O), sum(O$arm %in% "vignettes"), sum(O$arm %in% "no_vignettes"), sum(is.na(O$arm)),
          sum(O$completed), sum(no_sched), sum(no_sched & ENR$t1_completed), nrow(ASG),
          sum(!ASG$participant %in% O$participant), sum(drawn_early), length(q),
          sum(vapply(q, function(r) !is.null(r$resubmission_of), TRUE)), sum(src == "step")))
  list(rows = c(sessions, quest, rows[src == "step"]), summary = summary)
}
raw_file <- if (SFR$data == "simulated") {
  sfr_path("raw", if (SFR$arm_effect != 0) sprintf("simulated_t2_arm%s.json", format(SFR$arm_effect)) else "simulated_t2.json")
} else sfr_extract_file()
EXTRACT <- NULL
rows <- if (SFR$data == "simulated") {
  if (!file.exists(raw_file)) stop("no ", raw_file, ": run 00_simulate.R first (SFR_MODE=simulated)")
  fromJSON(raw_file, simplifyVector = FALSE)$rows
} else { EXTRACT <- sfr_read_real_t2(raw_file); EXTRACT$rows }
sfr_log("T2 export: ", basename(raw_file), ", ", length(rows), " rows")
if (!is.null(EXTRACT)) { fwrite(EXTRACT$summary, sfr_out("01_extract.csv")); print(EXTRACT$summary) }

src <- vapply(rows, function(r) r$source %||% NA_character_, "")
SESS <- rbindlist(lapply(rows[src == "session"], function(r) data.table(
  participant = r$participant, is_test = isTRUE(r$is_test), arm = r$arm %||% NA_character_,
  t1_started_at = ts_parse(list(r$t1_started_at)), t2_started_at = ts_parse(list(r$t2_started_at)),
  session_completed = isTRUE(r$session_completed))))
if (!nrow(SESS)) stop("no follow-up sessions in ", basename(raw_file), ": nothing to prepare")
SESS <- SESS[!duplicated(participant)]

## T1: Study 2b's prepared object ---------
if (SFR$mode == "dryrun") {
  # DRY RUN ONLY: a FAKE first session, never Study 2b's data (the dry-run participants are
  # not in it). It holds every follow-up participant in the vignette arm, with random
  # answers (seed SFR$seed), and one code that is not in the follow-up, so the join is
  # exercised both ways: the vignette arm joins; the other arm is reported as "excluded from
  # Study 2b's analyses".
  t1_file <- NA_character_
  D <- sf2b_definitions()
  A1 <- local({
    set.seed(SFR$seed)
    who <- c(SESS[arm %in% "vignettes", participant], "dryrun-t1-only")
    ff <- D$validity$ffmq15$items
    list(mode = "dryrun", defs = D,
      meta = data.table(participant = who, gender = NA_character_, gender2 = NA_character_, practice_group = NA_character_,
                        separation = NA_real_, flagged = FALSE),
      scale_raw = matrix(as.numeric(sample(1:6, length(who) * length(D$items), TRUE)), length(who), dimnames = list(who, D$items)),
      val_items = list(ffmq15 = matrix(as.numeric(sample(1:5, length(who) * length(ff), TRUE)), length(who), dimnames = list(who, ff))))
  })
  sfr_log("DRY RUN: fake T1 of ", nrow(A1$meta), " codes (the vignette arm and one code not in the follow-up); ",
          "staff tests are kept as participants so the join and the exclusions run")
} else {
  t1_file <- sf2b_derived("sf2b")
  if (!file.exists(t1_file)) stop("no Study 2b prepared object at ", t1_file, ": run Study 2b's 01_prepare.R in ", SF2B$mode, " mode first")
  A1 <- readRDS(t1_file); D <- A1$defs
  stopifnot(A1$mode == SF2B$mode)
}

qrows <- rows[src == "questionnaire"]
by_person <- split(qrows, vapply(qrows, function(r) r$participant, ""))
first_complete <- function(rs, slug, need) {
  cand <- Filter(function(r) identical(r$slug, slug) && is.null(r$resubmission_of) && all(need %in% names(r$responses)), rs)
  if (!length(cand)) return(NULL)
  cand[[order(ts_parse(lapply(cand, `[[`, "received_at")))[1]]]
}
SCALE_POS <- D$positions
CAND_NEED <- c(SFR$candidates, SFR$cand_check)
# Every answer read must be a number or "pna" (the practice question: an option); anything
# else, and any response key this script does not read, is counted (aggregates only) in
# 01_unread.csv, which should have no rows.
unread <- list()
note_unread <- function(q, slug, items, numeric = TRUE) {
  r <- q$responses
  if (numeric) for (i in items) { v <- r[[i]]
    if (!is.null(v) && !identical(v, "pna") && !(is.numeric(v) && length(v) == 1))
      unread[[length(unread) + 1L]] <<- data.table(slug = slug, item = i, what = "not a number or pna") }
  for (k in setdiff(grep("^_", names(r), value = TRUE, invert = TRUE), items))
    unread[[length(unread) + 1L]] <<- data.table(slug = slug, item = k, what = "key not read")
}
subs_log <- list()
recs <- lapply(SESS$participant, function(p) {
  rs <- by_person[[p]] %||% list()
  subs_log[[p]] <<- data.table(participant = p, slug = vapply(rs, `[[`, "", "slug"),
                               flagged_resubmission = vapply(rs, function(r) !is.null(r$resubmission_of), TRUE))
  out <- list(participant = p)
  sc <- first_complete(rs, SFR$slug_scale, SCALE_POS)
  cd <- first_complete(rs, SFR$slug_candidates, CAND_NEED)
  ob <- first_complete(rs, SFR$slug_observing, SFR$observing)
  ch <- first_complete(rs, SFR$slug_change, SFR$change_item)
  out$has_t2_scale <- !is.null(sc); out$has_candidates <- !is.null(cd); out$has_observing <- !is.null(ob)
  if (!is.null(sc)) { out$scale <- vapply(D$items, function(i) num(sc$responses[[i]]), 0)
    out$check_agree <- num(sc$responses$sf2b_attn_agree)
    out$scale_pna <- sum(vapply(D$items, function(i) identical(sc$responses[[i]], "pna"), TRUE))
    note_unread(sc, SFR$slug_scale, SCALE_POS) }
  if (!is.null(cd)) { out$cand <- vapply(SFR$candidates, function(i) num(cd$responses[[i]]), 0)
    out$cand_pna <- vapply(SFR$candidates, function(i) identical(cd$responses[[i]], "pna"), TRUE)
    out$check_cand <- num(cd$responses[[SFR$cand_check]])
    # Presented positions (1-11, the check included) from the platform's _order record.
    pos <- cd$responses$`_order`$positions
    out$cand_pos <- vapply(CAND_NEED, function(i) if (is.list(pos)) num(pos[[i]]) else NA_real_, 0)
    out$check_cand_pos <- out$cand_pos[[SFR$cand_check]]
    out$c9_c10_gap <- if (is.list(pos)) abs(num(pos[[SFR$c9]]) - num(pos[[SFR$c10]])) else NA_real_
    note_unread(cd, SFR$slug_candidates, CAND_NEED) }
  if (!is.null(ob)) { out$obs <- vapply(SFR$observing, function(i) num(ob$responses[[i]]), 0)
    note_unread(ob, SFR$slug_observing, SFR$observing) }
  if (!is.null(ch)) { out$practice_change <- opt(ch$responses[[SFR$change_item]])
    note_unread(ch, SFR$slug_change, SFR$change_item, numeric = FALSE) }
  out
})
names(recs) <- SESS$participant
subs_log <- rbindlist(subs_log)
unread <- if (length(unread)) rbindlist(unread)[, .(n = .N), by = .(slug, item, what)] else data.table(slug = character(), item = character(), what = character(), n = integer())
if (nrow(unread)) { sfr_log("WARNING: answers or keys not read (01_unread.csv):"); print(unread) }
scal <- c("has_t2_scale", "has_candidates", "has_observing", "check_agree", "scale_pna", "check_cand", "check_cand_pos", "c9_c10_gap", "practice_change")
M <- rbindlist(lapply(recs, function(r) { x <- r[intersect(scal, names(r))]; x$participant <- r$participant; as.data.table(x) }), fill = TRUE)
for (v in setdiff(scal, names(M))) M[[v]] <- NA
M <- merge(SESS, M, by = "participant", sort = FALSE)

## Exclusions and flags ---------
fails <- function(x, correct) !is.na(x) & x != correct
M[, in_2b := participant %in% A1$meta$participant]
M[, checks_failed := fails(check_agree, SF2B$checks[["sf2b_attn_agree"]]) + fails(check_cand, SFR$cand_check_value)]
M[, interval_days := as.numeric(as.Date(t2_started_at, tz = "UTC") - as.Date(t1_started_at, tz = "UTC"))]
# The dry run's participants are all staff: there, staff tests are kept (reported in
# 01_extract.csv) so that the T1 join and the exclusions below are exercised.
M[, `:=`(excl_test = is_test & SFR$mode != "dryrun")]
M[, `:=`(excl_2b = !excl_test & !in_2b,
         excl_no_scale = !excl_test & in_2b & !has_t2_scale)]
M[, excl_attention := !excl_test & !excl_2b & !excl_no_scale & checks_failed >= 2]
M[, analysable := !excl_test & !excl_2b & !excl_no_scale & !excl_attention]
M[, `:=`(flag_one_check = checks_failed == 1,
         flag_interval = is.na(interval_days) | interval_days < SFR$interval[1] | interval_days > SFR$interval[2])]
flow <- rbindlist(list(
  list("follow-up sessions", nrow(M)),
  list("excluded: staff test", sum(M$excl_test)),
  list("excluded: excluded from Study 2b's analyses", sum(M$excl_2b)),
  list("excluded: no submitted T2 scale", sum(M$excl_no_scale)),
  list("excluded: failed both T2 attention checks", sum(M$excl_attention)),
  list("analysable", sum(M$analysable)),
  list("  vignette arm", sum(M$analysable & M$arm %in% "vignettes")),
  list("  no-vignette arm", sum(M$analysable & M$arm %in% "no_vignettes")),
  list("  submitted the candidates", sum(M$analysable & M$has_candidates)),
  list("  flagged: one T2 check failed (kept)", sum(M$analysable & M$flag_one_check)),
  list("  flagged: interval outside 14-21 days (kept)", sum(M$analysable & M$flag_interval)),
  list("  C9 and C10 fewer than 4 positions apart (should be 0)", sum(M$analysable & !is.na(M$c9_c10_gap) & M$c9_c10_gap < 4))))
setnames(flow, c("step", "n"))
if (SFR$in_window) {
  flow <- rbind(flow, data.table(step = "SENSITIVITY: left out, interval outside 14-21 days", n = sum(M$analysable & M$flag_interval)))
  M[flag_interval == TRUE, analysable := FALSE]
  flow <- rbind(flow, data.table(step = "analysable in the sensitivity analysis", n = sum(M$analysable)))
}

## Matrices (analysable participants) ---------
A <- M[analysable == TRUE]
ids <- A$participant
mat <- function(field, cols) {
  X <- matrix(NA_real_, length(ids), length(cols), dimnames = list(ids, cols))
  for (p in ids) { v <- recs[[p]][[field]]; if (!is.null(v)) X[p, ] <- v[cols] }
  X
}
X2 <- mat("scale", D$items); C2 <- mat("cand", SFR$candidates); O2 <- mat("obs", SFR$observing)
CP <- matrix(FALSE, length(ids), 10, dimnames = list(ids, SFR$candidates))
for (p in ids) if (!is.null(recs[[p]]$cand_pna)) CP[p, ] <- recs[[p]]$cand_pna
CPOS <- mat("cand_pos", CAND_NEED)   # presented positions (design, not answers: never permuted)
has_cand <- A$has_candidates
X1 <- A1$scale_raw[ids, D$items, drop = FALSE]
V1 <- lapply(A1$val_items, function(X) { Y <- matrix(NA_real_, length(ids), ncol(X), dimnames = list(ids, colnames(X)))
  hit <- intersect(ids, rownames(X)); Y[hit, ] <- X[hit, ]; Y })
T1META <- A1$meta[match(ids, participant), .(participant, gender, gender2, practice_group, separation, flagged_t1 = flagged)]

if (SFR$mode == "permuted") {
  set.seed(SFR$seed)
  answered <- function(X) rowSums(!is.na(X)) > 0
  perm <- function(X, has = answered(X)) { for (j in seq_len(ncol(X))) X[has, j] <- X[has, j][sample.int(sum(has))]; X }
  X1 <- perm(X1); X2 <- perm(X2); O2 <- perm(O2)
  for (k in names(V1)) V1[[k]] <- perm(V1[[k]])
  for (j in seq_len(10)) { o <- sample.int(sum(has_cand)); C2[has_cand, j] <- C2[has_cand, j][o]; CP[has_cand, j] <- CP[has_cand, j][o] }
  sfr_log("every item's answers permuted across the participants who answered it (structure destroyed by design)")
}

## Observed scores (Section 4) ---------
O1 <- V1$ffmq15[, SFR$observing, drop = FALSE]
# PREREG: FFMQ Observing is the mean of its three items (Section 4) with Study 2b's 80%
# rule for validity scales, which for three items means all three answered.
SC <- data.table(participant = ids, arm = A$arm, arm01 = as.integer(A$arm == "no_vignettes"),
  sf8_t1 = sf2b_score(X1, D$sf8, D$reversed, need = SFR$min_answered[["sf8"]]),
  sf8_t2 = sf2b_score(X2, D$sf8, D$reversed, need = SFR$min_answered[["sf8"]]),
  sf7_t1 = sf2b_score(X1, setdiff(D$sf8, SFR$u4), D$reversed, need = SFR$min_answered[["sf7"]]),
  sf7_t2 = sf2b_score(X2, setdiff(D$sf8, SFR$u4), D$reversed, need = SFR$min_answered[["sf7"]]),
  sf10_t1 = sf2b_score(X1, D$sf10, D$reversed, need = SFR$min_answered[["sf10"]]),
  sf10_t2 = sf2b_score(X2, D$sf10, D$reversed, need = SFR$min_answered[["sf10"]]),
  obs_t1 = sf2b_score(O1, SFR$observing, range = c(1, 5)),
  obs_t2 = sf2b_score(O2, SFR$observing, range = c(1, 5)),
  interval_days = A$interval_days, flag_interval = A$flag_interval, practice_change = A$practice_change)

prep <- list(mode = SFR$mode, data = SFR$data, tag = SFR$tag, t2_file = raw_file, t1_file = t1_file, defs = D,
             meta = A, meta_all = M, t1_meta = T1META, scale_t1 = X1, scale_t2 = X2, cand = C2, cand_pna = CP,
             has_cand = setNames(has_cand, ids), cand_positions = CPOS, obs_t1 = O1, obs_t2 = O2, val_t1 = V1, scores = SC, flow = flow,
             submissions = subs_log, extract_summary = EXTRACT$summary, unread = unread)
saveRDS(prep, sfr_derived("prepared"))
fwrite(flow, sfr_out("01_flow.csv"))
fwrite(unread, sfr_out("01_unread.csv"))
fwrite(subs_log[, .(submissions = .N, flagged_resubmissions = sum(flagged_resubmission),
                    participants_with_repeat = sum(table(participant[!flagged_resubmission]) > 1)), by = slug], sfr_out("01_submissions.csv"))
fwrite(A[, .(n = .N, interval_min = min(interval_days), interval_median = median(interval_days), interval_max = max(interval_days),
             outside_14_21 = sum(flag_interval)), by = arm], sfr_out("01_intervals.csv"))
print(flow)
