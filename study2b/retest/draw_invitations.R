# Study 2b follow-up: draw the invitation sample and write the Prolific allowlist.
#
# Registration (preregistration_draft.md, Section 2 "Randomization" and Section 3):
# a simple random sample of approved Prolific submissions to Study 2b, main study and
# pilot together, drawn by script with a recorded seed. Plan D3: about 400 invited.
#
# Norm runs this himself, once, on Prolific's exported demographic CSVs. Its output holds
# Prolific ids, so:
#   - no id is ever printed to the console (only counts, the seed and file paths);
#   - the output directory must be outside every git working tree, this public repo
#     included; the script refuses one inside;
#   - nothing it writes is ever shared with Claude or committed.
#
# Eligibility here is only "approved on Prolific". Study 2b's analysis exclusions are
# applied at analysis, not here (plan, "Invitation sample").
#
# Reproducibility: the approved ids are de-duplicated and sorted (C locale) before the
# draw, so the sample depends only on the set of ids and the seed, not on row order or
# on which file an id came from. The RNG kind is set explicitly. The log records the
# seed, the counts and the MD5 of each input file, so the draw can be re-run and checked.
#
# Run from anywhere (arguments are key=value; they override the settings below):
#   Rscript study2b/retest/draw_invitations.R main="C:/path/prolific_export_main.csv" \
#     pilot="C:/path/prolific_export_pilot.csv" seed=<integer> out="C:/path/outside/repo"
# Optional: pilot=<csv> (only if the pilot was a separate Prolific study; Study 2b's was not), n=400 (the number to draw), overwrite=TRUE (replace this date's files).
#
# Writes, to `out`:
#   retest_allowlist_<YYYYMMDD>.txt  the drawn ids on one line, comma-separated, sorted
#                                    (paste into Prolific's Custom Allowlist)
#   retest_draw_log_<YYYYMMDD>.txt   seed, counts in / approved / unique / drawn, date,
#                                    input file names and MD5s, R version, RNG kind

# Set Up ---------
## Load libraries ---------
packages <- c("dplyr", "readr")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
for (thispack in packages) {
  suppressPackageStartupMessages(library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE))
}

## Settings ---------
# Set these here, or pass them as key=value arguments (arguments win).
MAIN_CSV  <- NA_character_   # Prolific demographic export, Study 2b main study
PILOT_CSV <- NA_character_   # Prolific demographic export, Study 2b pilot
SEED      <- NA_integer_     # required; record it in the registration at filing
OUT_DIR   <- NA_character_   # outside the repo (and outside any git working tree)
N_DRAW    <- 400L            # plan D3: about 400 invited for about 300 completions
OVERWRITE <- FALSE

args <- commandArgs(trailingOnly = TRUE)
for (a in args) {
  kv <- regmatches(a, regexpr("=", a), invert = TRUE)[[1]]
  if (length(kv) != 2 || !nzchar(kv[1])) stop("Arguments are key=value (main=, pilot=, seed=, out=, n=, overwrite=); got: ", a, call. = FALSE)
  key <- tolower(trimws(kv[1]))
  val <- trimws(kv[2])
  switch(key,
         main      = MAIN_CSV  <- val,
         pilot     = PILOT_CSV <- val,
         seed      = SEED      <- suppressWarnings(as.integer(val)),
         out       = OUT_DIR   <- val,
         n         = N_DRAW    <- suppressWarnings(as.integer(val)),
         overwrite = OVERWRITE <- toupper(val) %in% c("TRUE", "T", "1", "YES"),
         stop("Unknown argument '", kv[1], "'. Use main=, pilot=, seed=, out=, n=, overwrite=.", call. = FALSE))
}

## Checks on the settings ---------
if (is.na(SEED)) stop("A seed is required: seed=<integer>. It is printed and logged, and goes into the registration.", call. = FALSE)
if (is.na(N_DRAW) || N_DRAW < 1) stop("n must be a positive whole number.", call. = FALSE)
# The pilot is optional: Study 2b's pilot ran on the same Prolific posting as the main
# sample (13 Nov, then the remaining places opened on 15 Nov), so one export holds both.
# Pass pilot= only if a pilot was posted as a separate Prolific study.
HAS_PILOT <- !is.na(PILOT_CSV) && nzchar(PILOT_CSV)
if (is.na(MAIN_CSV) || !nzchar(MAIN_CSV)) stop("The study's export is required: main=<csv> (pilot=<csv> only if the pilot was a separate Prolific study).", call. = FALSE)
for (f in c(MAIN_CSV, if (HAS_PILOT) PILOT_CSV)) {
  if (!file.exists(f)) stop("Input file not found: ", f, call. = FALSE)
}
if (is.na(OUT_DIR) || !nzchar(OUT_DIR)) stop("An output directory is required: out=<directory outside the repo>.", call. = FALSE)

# The output holds Prolific ids: refuse any directory inside a git working tree (this
# repository is public). Walks up from the absolute path, existing or not.
abs_path <- function(p) {
  p <- path.expand(p)
  if (!grepl("^([A-Za-z]:)?[/\\\\]", p)) p <- file.path(getwd(), p)
  normalizePath(p, winslash = "/", mustWork = FALSE)
}
inside_git_tree <- function(p) {
  repeat {
    if (file.exists(file.path(p, ".git"))) return(p)
    parent <- dirname(p)
    if (identical(parent, p)) return(NA_character_)
    p <- parent
  }
}
OUT_DIR <- abs_path(OUT_DIR)
repo_hit <- inside_git_tree(OUT_DIR)
if (!is.na(repo_hit)) {
  stop("Refusing to write: ", OUT_DIR, " is inside the git working tree at ", repo_hit,
       ". The allowlist holds Prolific ids and must never sit in a repository. Choose a directory outside it.", call. = FALSE)
}

# Read ---------
# Column names vary across Prolific exports ("Participant id", "participant_id",
# "Status", "status"): matched after lower-casing and dropping everything but letters
# and digits. Everything is read as text, so no parse warning can echo a value.
norm_name <- function(x) gsub("[^a-z0-9]", "", tolower(x))
ID_NAMES     <- c("participantid", "prolificid", "prolificpid")
STATUS_NAMES <- c("status")

read_export <- function(path, label) {
  d <- readr::read_csv(path, col_types = readr::cols(.default = readr::col_character()),
                       show_col_types = FALSE, progress = FALSE, na = c("", "NA"))
  n <- norm_name(names(d))
  id_col     <- names(d)[match(ID_NAMES, n)[!is.na(match(ID_NAMES, n))][1]]
  status_col <- names(d)[match(STATUS_NAMES, n)[!is.na(match(STATUS_NAMES, n))][1]]
  if (is.na(id_col) || is.na(status_col)) {
    # Column names only, never values.
    stop("The ", label, " export (", basename(path), ") has no ",
         if (is.na(id_col)) "participant-id column ('Participant id' or 'participant_id')" else "",
         if (is.na(id_col) && is.na(status_col)) " and no " else "",
         if (is.na(status_col)) "'Status' column" else "",
         ". Columns found: ", paste(names(d), collapse = ", "),
         ". Is this the demographic export of the study's submissions?", call. = FALSE)
  }
  d |>
    dplyr::transmute(id = trimws(.data[[id_col]]),
                     status = toupper(trimws(.data[[status_col]])),
                     source = label)
}

main  <- read_export(MAIN_CSV, "main")
pilot <- if (HAS_PILOT) read_export(PILOT_CSV, "pilot") else NULL
all_rows <- dplyr::bind_rows(main, pilot)

# Keep approved ---------
count_rows <- function(d) dplyr::count(d, source, name = "n")
status_tab <- dplyr::count(all_rows, source, status, name = "n")
approved <- all_rows |>
  dplyr::filter(status == "APPROVED", !is.na(id), nzchar(id))
if (!nrow(approved)) stop("No row has Status 'APPROVED'. Statuses found: ",
                          paste(unique(all_rows$status), collapse = ", "), call. = FALSE)
awaiting <- sum(all_rows$status %in% c("AWAITING REVIEW", "AWAITING_REVIEW"), na.rm = TRUE)
if (awaiting) warning(awaiting, " submission(s) still awaiting review are not eligible. Approve or reject them and re-export first if they should count.", call. = FALSE)

# Prolific ids are 24 hexadecimal characters; anything else is counted, not dropped.
odd_format <- sum(!grepl("^[0-9a-f]{24}$", approved$id))
if (odd_format) warning(odd_format, " approved id(s) are not 24 hex characters. They are kept; check the export.", call. = FALSE)

# De-duplicate (within and across the two exports) ---------
eligible <- approved |>
  dplyr::distinct(id) |>
  dplyr::pull(id)
eligible <- sort(eligible, method = "radix")   # C-locale order, the same on every machine
in_both <- length(intersect(unique(approved$id[approved$source == "main"]),
                            unique(approved$id[approved$source == "pilot"])))

# Draw ---------
n_take <- min(N_DRAW, length(eligible))
if (n_take < N_DRAW) warning("Only ", length(eligible), " eligible; all of them are drawn (asked for ", N_DRAW, ").", call. = FALSE)
RNGkind(kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
set.seed(SEED)
drawn <- sort(sample(eligible, n_take), method = "radix")

# Write ---------
stamp <- format(Sys.Date(), "%Y%m%d")
allow_file <- file.path(OUT_DIR, sprintf("retest_allowlist_%s.txt", stamp))
log_file   <- file.path(OUT_DIR, sprintf("retest_draw_log_%s.txt", stamp))
if (!OVERWRITE && (file.exists(allow_file) || file.exists(log_file))) {
  stop("Today's output already exists in ", OUT_DIR, ". Pass overwrite=TRUE to replace it.", call. = FALSE)
}
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(OUT_DIR)) stop("Could not create the output directory: ", OUT_DIR, call. = FALSE)

writeLines(paste(drawn, collapse = ","), allow_file, useBytes = TRUE)

rows_in <- count_rows(all_rows)
appr_in <- count_rows(approved)
get_n <- function(tab, s) { v <- tab$n[tab$source == s]; if (length(v)) v else 0L }
log_lines <- c(
  "Sense Foraging Study 2b follow-up: invitation draw",
  paste0("date: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  paste0("seed: ", SEED),
  paste0("rng: ", paste(RNGkind(), collapse = " / ")),
  paste0("r_version: ", R.version.string),
  paste0("input_main: ", basename(MAIN_CSV), "  md5 ", unname(tools::md5sum(MAIN_CSV))),
  paste0("input_pilot: ", if (HAS_PILOT) paste0(basename(PILOT_CSV), "  md5 ", unname(tools::md5sum(PILOT_CSV))) else "none (pilot on the main posting)"),
  paste0("rows_in_main: ", get_n(rows_in, "main")),
  paste0("rows_in_pilot: ", get_n(rows_in, "pilot")),
  paste0("approved_main: ", get_n(appr_in, "main")),
  paste0("approved_pilot: ", get_n(appr_in, "pilot")),
  paste0("approved_in_both_exports: ", in_both),
  paste0("approved_not_24_hex: ", odd_format),
  paste0("awaiting_review_not_eligible: ", awaiting),
  paste0("eligible_unique: ", length(eligible)),
  paste0("asked_to_draw: ", N_DRAW),
  paste0("drawn: ", length(drawn)),
  paste0("allowlist_md5: ", unname(tools::md5sum(allow_file))),
  "status_counts (source, status, n):",
  paste0("  ", status_tab$source, ", ", status_tab$status, ", ", status_tab$n)
)
writeLines(log_lines, log_file, useBytes = TRUE)

# Report (counts and paths only, never ids) ---------
message("Seed: ", SEED)
message("Rows in: main ", get_n(rows_in, "main"), ", pilot ", get_n(rows_in, "pilot"),
        ". Approved: main ", get_n(appr_in, "main"), ", pilot ", get_n(appr_in, "pilot"),
        " (", in_both, " in both). Eligible after de-duplication: ", length(eligible), ".")
message("Drawn: ", length(drawn), ".")
message("Allowlist: ", allow_file)
message("Log:       ", log_file)
