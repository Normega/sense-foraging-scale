# 01: from the follow-up's export and Study 2b's prepared object to one analysis row per
# returning participant (Section 5, "Data exclusion" and "Missing data"; Section 4, "Indices").
#
#   T1        Study 2b's prepared object, through Study 2b's own config.R:
#             readRDS(sf2b_derived("sf2b")) under SF2B_DATA_DIR (real: Study 2b's folder;
#             simulated: <SFR data_dir>/sim_t1). Its exclusions are Study 2b's: only its
#             analysable participants (A$meta) have T1 rows.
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

## The T2 export ---------
# REAL-DATA READER: A STUB. The follow-up's export format is not known yet (the session
# lives in the Study 2b study on the platform; its extract query is still to be
# written). When it is, replace this function with a reader that returns the same list
# of rows the simulator writes: one "session" row per participant (participant, is_test,
# arm, t1_started_at, t2_started_at, session_completed) and one "questionnaire" row per
# submission (participant, slug, received_at, resubmission_of, responses).
sfr_read_real_t2 <- function() {
  stop("01_prepare.R: the real T2 reader is a stub. The follow-up's export format is not known yet; ",
       "write the reader (see the comment above sfr_read_real_t2) before running in ", SFR$mode, " mode on real data.")
}
raw_file <- if (SFR$data == "simulated") {
  sfr_path("raw", if (SFR$arm_effect != 0) sprintf("simulated_t2_arm%s.json", format(SFR$arm_effect)) else "simulated_t2.json")
} else NA_character_
rows <- if (SFR$data == "simulated") {
  if (!file.exists(raw_file)) stop("no ", raw_file, ": run 00_simulate.R first (SFR_MODE=simulated)")
  fromJSON(raw_file, simplifyVector = FALSE)$rows
} else sfr_read_real_t2()
sfr_log("T2 export: ", if (is.na(raw_file)) "real" else basename(raw_file), ", ", length(rows), " rows")

## T1: Study 2b's prepared object ---------
t1_file <- sf2b_derived("sf2b")
if (!file.exists(t1_file)) stop("no Study 2b prepared object at ", t1_file, ": run Study 2b's 01_prepare.R in ", SF2B$mode, " mode first")
A1 <- readRDS(t1_file); D <- A1$defs
stopifnot(A1$mode == SF2B$mode)

ts_parse <- function(x) {
  x <- unlist(lapply(x, function(v) if (is.null(v)) NA_character_ else v))
  off <- ifelse(grepl("[+-][0-9]{2}(:?[0-9]{2})?$", x), sub(".*([+-][0-9]{2})(:?([0-9]{2}))?$", "\\1\\3", x), "+00")
  base <- sub("[+-][0-9]{2}(:?[0-9]{2})?$", "", sub("Z$", "", sub("T", " ", x)))
  t <- as.POSIXct(base, tz = "UTC", format = "%Y-%m-%d %H:%M:%OS")
  h <- as.numeric(substr(off, 1, 3)); m <- suppressWarnings(as.numeric(substr(off, 4, 5))); m[is.na(m)] <- 0
  t - sign(h) * (abs(h) * 3600 + m * 60)
}
num <- function(v) if (is.null(v) || is.list(v) || is.character(v)) NA_real_ else as.numeric(v)
src <- vapply(rows, function(r) r$source %||% NA_character_, "")
SESS <- rbindlist(lapply(rows[src == "session"], function(r) data.table(
  participant = r$participant, is_test = isTRUE(r$is_test), arm = r$arm %||% NA_character_,
  t1_started_at = ts_parse(list(r$t1_started_at)), t2_started_at = ts_parse(list(r$t2_started_at)),
  session_completed = isTRUE(r$session_completed))))
SESS <- SESS[!duplicated(participant)]
qrows <- rows[src == "questionnaire"]
by_person <- split(qrows, vapply(qrows, function(r) r$participant, ""))
first_complete <- function(rs, slug, need) {
  cand <- Filter(function(r) identical(r$slug, slug) && is.null(r$resubmission_of) && all(need %in% names(r$responses)), rs)
  if (!length(cand)) return(NULL)
  cand[[order(ts_parse(lapply(cand, `[[`, "received_at")))[1]]]
}
SCALE_POS <- D$positions
CAND_NEED <- c(SFR$candidates, SFR$cand_check)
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
    out$scale_pna <- sum(vapply(D$items, function(i) identical(sc$responses[[i]], "pna"), TRUE)) }
  if (!is.null(cd)) { out$cand <- vapply(SFR$candidates, function(i) num(cd$responses[[i]]), 0)
    out$cand_pna <- vapply(SFR$candidates, function(i) identical(cd$responses[[i]], "pna"), TRUE)
    out$check_cand <- num(cd$responses[[SFR$cand_check]])
    pos <- cd$responses$`_order`$positions
    out$c9_c10_gap <- if (is.list(pos)) abs(num(pos[[SFR$c9]]) - num(pos[[SFR$c10]])) else NA_real_ }
  if (!is.null(ob)) out$obs <- vapply(SFR$observing, function(i) num(ob$responses[[i]]), 0)
  if (!is.null(ch)) { o <- ch$responses[[SFR$change_item]]; out$practice_change <- if (is.list(o)) o$option_id %||% NA_character_ else NA_character_ }
  out
})
names(recs) <- SESS$participant
subs_log <- rbindlist(subs_log)
scal <- c("has_t2_scale", "has_candidates", "has_observing", "check_agree", "scale_pna", "check_cand", "c9_c10_gap", "practice_change")
M <- rbindlist(lapply(recs, function(r) { x <- r[intersect(scal, names(r))]; x$participant <- r$participant; as.data.table(x) }), fill = TRUE)
for (v in setdiff(scal, names(M))) M[[v]] <- NA
M <- merge(SESS, M, by = "participant", sort = FALSE)

## Exclusions and flags ---------
fails <- function(x, correct) !is.na(x) & x != correct
M[, in_2b := participant %in% A1$meta$participant]
M[, checks_failed := fails(check_agree, SF2B$checks[["sf2b_attn_agree"]]) + fails(check_cand, SFR$cand_check_value)]
M[, interval_days := as.numeric(as.Date(t2_started_at, tz = "UTC") - as.Date(t1_started_at, tz = "UTC"))]
M[, `:=`(excl_test = is_test,
         excl_2b = !is_test & !in_2b,
         excl_no_scale = !is_test & in_2b & !has_t2_scale)]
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
             has_cand = setNames(has_cand, ids), obs_t1 = O1, obs_t2 = O2, val_t1 = V1, scores = SC, flow = flow, submissions = subs_log)
saveRDS(prep, sfr_derived("prepared"))
fwrite(flow, sfr_out("01_flow.csv"))
fwrite(subs_log[, .(submissions = .N, flagged_resubmissions = sum(flagged_resubmission),
                    participants_with_repeat = sum(table(participant[!flagged_resubmission]) > 1)), by = slug], sfr_out("01_submissions.csv"))
fwrite(A[, .(n = .N, interval_min = min(interval_days), interval_median = median(interval_days), interval_max = max(interval_days),
             outside_14_21 = sum(flag_interval)), by = arm], sfr_out("01_intervals.csv"))
print(flow)
