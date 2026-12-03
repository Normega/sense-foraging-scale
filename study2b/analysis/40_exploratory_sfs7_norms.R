# 40: norms for the SFS-7 (the 8 without U4, sf2b_07), with the SFS-8 beside it as a
# check. EXPLORATORY, NOT REGISTERED.
#
# Not part of the filed registration (osf.io/d4a5u) and not in its list of exploratory
# analyses. Specified on 30 November 2026 (manuscript plan, "run first": "Norms for the
# SFS-7: mean, SD, percentiles, overall and by practice group, not by race"), after the
# registered analyses and 10-39 had been seen.
#
#   scores    the SFS-8 as 01 scored it (SC$sf8: mean after reverse-scoring 7 - x, 7 of 8
#             answered) and the SFS-7 with sf2b_score on the same matrix (6 of 7 answered,
#             the 80% rule, as 35 and the retest's config.R score it)
#   norms     n, mean, SD, skew, excess kurtosis, percentiles 5-95, floor (1.00) and
#             ceiling (6.00) counts and shares, overall and by practice group: 01's
#             practice_group (never / past_or_occasional / current; a missing answer is
#             "missing"), and dedicated (01's flag; a subset of current, as in 35).
#             Nothing by race.
#   check     the SFS-8 rows must reproduce 28_norms.csv (n, mean, SD, percentiles, to its
#             4 decimals); the run stops otherwise.
# Writes aggregates only:
#   output/real/40_sfs7_norms.csv (rounded to 4), 40_exploratory_sfs7_norms.json (unrounded)
# Run from the repo root:  SF2B_MODE=real Rscript study2b/analysis/40_exploratory_sfs7_norms.R

# Set Up ---------
## Load libraries ---------
packages <- c("jsonlite", "data.table", "psych")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
options(readr.show_col_types = FALSE)
for (thispack in packages) {
  library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE)
}

## Settings ---------
source("study2b/analysis/config.R")
source("study2b/analysis/sf2b_models.R")
stopifnot(SF2B$mode == "real")
T0 <- Sys.time()
A <- readRDS(sf2b_derived("sf2b")); D <- A$defs; M <- as.data.table(A$meta); SC <- A$scores
stopifnot(identical(SC$participant, M$participant))
U4 <- "sf2b_07"
I7 <- setdiff(D$sf8, U4)
stopifnot(length(I7) == 7, all(c("sf2b_02", "sf2b_09") %in% intersect(I7, D$reversed)), !U4 %in% I7)
FORMS <- list(sfs7 = unname(sf2b_score(A$scale_raw, I7, D$reversed, need = 6)), sfs8 = SC$sf8)
# The 8 rescored here must equal 01's score (same function, same rule).
stopifnot(isTRUE(all.equal(unname(sf2b_score(A$scale_raw, D$sf8, D$reversed, need = SF2B$min_answered[["sf8"]])), unname(SC$sf8))))

## Norms ---------
desc <- function(v, form, group) {
  v <- v[!is.na(v)]
  q <- quantile(v, c(.05, .10, .25, .50, .75, .90, .95), names = FALSE)
  data.table(form = form, group = group, n = length(v), mean = mean(v), sd = sd(v),
             skew = if (length(v) > 2) psych::skew(v) else NA_real_, kurtosis = if (length(v) > 3) psych::kurtosi(v) else NA_real_,
             p05 = q[1], p10 = q[2], p25 = q[3], p50 = q[4], p75 = q[5], p90 = q[6], p95 = q[7],
             floor_n = sum(v <= 1 + 1e-9), ceiling_n = sum(v >= 6 - 1e-9),
             floor_share = mean(v <= 1 + 1e-9), ceiling_share = mean(v >= 6 - 1e-9))
}
pg <- fifelse(is.na(M$practice_group), "missing", M$practice_group)
GROUPS <- c(list(all = rep(TRUE, nrow(M))),
            setNames(lapply(c("never", "past_or_occasional", "current"), function(g) pg == g),
                     paste0("practice: ", c("never", "past_or_occasional", "current"))),
            list(`practice: dedicated (within current)` = M$dedicated %in% TRUE),
            list(`practice: missing` = pg == "missing"))
stopifnot(setequal(unique(pg), c("never", "past_or_occasional", "current", "missing")),
          all(M$practice_group[M$dedicated %in% TRUE] %in% "current"))
norms <- rbindlist(lapply(names(FORMS), function(f) rbindlist(lapply(names(GROUPS), function(g) desc(FORMS[[f]][GROUPS[[g]]], f, g)))))

## Check: the 8 reproduces 28 ---------
n28 <- fread(sf2b_out("28_norms.csv"))
chk <- merge(norms[form == "sfs8", .(group = sub("missing", "other", group), n, mean, sd, p05, p10, p25, p50, p75, p90, p95)],
             n28[, .(group, n28 = n, mean28 = mean, sd28 = sd, p05_28 = p05, p50_28 = p50, p95_28 = p95)], by = "group")
stopifnot(nrow(chk) >= 4)
bad <- chk[n != n28 | abs(round(mean, 4) - mean28) > 1e-9 | abs(round(sd, 4) - sd28) > 1e-9 |
             abs(round(p05, 4) - p05_28) > 1e-9 | abs(round(p50, 4) - p50_28) > 1e-9 | abs(round(p95, 4) - p95_28) > 1e-9]
if (nrow(bad)) { print(bad); stop("40: the SFS-8 does not reproduce 28_norms.csv") }
sfr8 <- norms[form == "sfs8" & group == "all"]
stopifnot(sprintf("%.2f", sfr8$mean) == "4.24", sprintf("%.2f", sfr8$sd) == "0.74")
sf2b_log(sprintf("40: the SFS-8 reproduces 28 (%d groups; all: M %.4f, SD %.4f)", nrow(chk), sfr8$mean, sfr8$sd))

## Write ---------
num <- function(DT, k = 4) { cols <- names(DT)[vapply(DT, is.double, TRUE)]; DT[, (cols) := lapply(.SD, function(x) round(x, k)), .SDcols = cols]; DT }
fwrite(num(copy(norms)), sf2b_out("40_sfs7_norms.csv"))
write_json(list(
  analysis = "40: norms for the SFS-7 (the 8 without U4), the SFS-8 beside it. EXPLORATORY, NOT REGISTERED (osf.io/d4a5u does not include it); specified 30 November 2026 after 10-39 were seen (manuscript plan, run first).",
  scoring = list(sfs7 = "Mean of sf2b_01, 02, 03, 04, 06, 09, 10 after reverse-scoring 02 and 09 (7 - x), 6 of 7 answered (sf2b_score).",
                 sfs8 = "01's score: mean of the 8 after reverse-scoring 02, 07, 09, 7 of 8 answered."),
  groups = "01's practice_group: never (no regular practice), past_or_occasional (regular practice 'yes', less than weekly or none now), current (1-2 a week or more); missing = no regular-practice answer. Dedicated (01: current at 3+ a week, a year or more, teacher-led training) is a subset of current. Nothing by race.",
  check_vs_28 = list(groups_compared = nrow(chk), reproduced = TRUE),
  norms = norms,
  minutes = as.numeric(difftime(Sys.time(), T0, units = "mins"))),
  sf2b_out("40_exploratory_sfs7_norms.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null")
print(num(copy(norms), 3)[, .(form, group, n, mean, sd, skew, p05, p10, p25, p50, p75, p90, p95, floor_n, ceiling_n)], nrows = 50)
sf2b_log("40 done")
