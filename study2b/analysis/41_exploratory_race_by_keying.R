# 41: the race/ethnicity gap statement by statement, forward vs reverse-keyed (exploratory,
# not registered; asked by Norm on 30 November 2026 for card ED14 of the decision party on the
# simulated peer review). Descriptive, observed metric, nothing fitted.
#
# If the gap were agreement (acquiescence) alone, the higher-scoring group would also agree
# MORE with the reverse-keyed statements, so the keyed gap on those would run the other way.
# The same split for practice (H6's groups), whose gap is the validity evidence, is the benchmark.
#
# Reuses 24's data and groups (evaluated up to `means_syntax`, as 25 does).
# d = (comparison group mean - White-only / never mean) / pooled SD, normal-approximation 95% CI.
# Raw d is on the answers as given (1-6, agreement); keyed d reverses the sign for reverse-keyed
# statements, so a positive keyed d means a higher sense-foraging score.
#
# Writes:
#   output/real/41_by_statement.csv
#   output/real/41_by_keying.csv
#   output/real/41_exploratory_race_by_keying.json
# Run from the repo root:  SF2B_MODE=real Rscript study2b/analysis/41_exploratory_race_by_keying.R

# Set Up ---------
## Load libraries ---------
packages <- c("jsonlite", "data.table", "lavaan")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
for (thispack in packages) {
  library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE)
}

## Settings: 24's data and groups, nothing fitted ---------
ex24 <- parse("study2b/analysis/24_exploratory_invariance_race.R", keep.source = FALSE)
stop_at <- which(vapply(ex24, function(e) is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("means_syntax")), TRUE))
stopifnot(length(stop_at) == 1)
for (i in seq_len(stop_at - 1)) eval(ex24[[i]], envir = globalenv())
stopifnot(exists("GROUPS"), exists("X"), exists("D"))
T0 <- Sys.time()

REV <- D$reversed
ITEMS <- grep("^sf2b_[0-9]+$", colnames(X), value = TRUE)
stopifnot(length(ITEMS) == 13, all(D$sf8 %in% ITEMS), "sf2b_07" %in% REV)
SETS <- list(sfs8 = D$sf8, sfs7 = setdiff(D$sf8, "sf2b_07"), all13 = ITEMS)
COMPARISONS <- c("race2", "race_bw", "practice")

dstat <- function(a, b) {
  a <- a[!is.na(a)]; b <- b[!is.na(b)]; na <- length(a); nb <- length(b)
  sp <- sqrt(((na - 1) * var(a) + (nb - 1) * var(b)) / (na + nb - 2))
  d <- (mean(b) - mean(a)) / sp
  se <- sqrt((na + nb) / (na * nb) + d^2 / (2 * (na + nb)))
  c(mean_ref = mean(a), mean_grp = mean(b), d = d, lower = d - 1.96 * se, upper = d + 1.96 * se, n_ref = na, n_grp = nb)
}

Xr <- as.data.frame(X[, ITEMS])
BY_ITEM <- list(); BY_KEY <- list()
for (cmp in COMPARISONS) {
  g <- GROUPS[[cmp]]$g; lv <- sort(unique(na.omit(g))); stopifnot(length(lv) == 2)
  ref <- !is.na(g) & g == lv[1]; grp <- !is.na(g) & g == lv[2]
  for (it in ITEMS) {
    s <- dstat(Xr[ref, it], Xr[grp, it]); sg <- if (it %in% REV) -1 else 1
    BY_ITEM[[length(BY_ITEM) + 1]] <- data.table(comparison = cmp, reference = lv[1], group = lv[2], item = it,
      in_sfs8 = it %in% D$sf8, reversed = it %in% REV, n_ref = s[["n_ref"]], n_grp = s[["n_grp"]],
      raw_mean_ref = s[["mean_ref"]], raw_mean_grp = s[["mean_grp"]],
      raw_d = s[["d"]], raw_lower = s[["lower"]], raw_upper = s[["upper"]],
      keyed_d = sg * s[["d"]], keyed_lower = if (sg > 0) s[["lower"]] else -s[["upper"]], keyed_upper = if (sg > 0) s[["upper"]] else -s[["lower"]])
  }
  for (set in names(SETS)) {
    f <- setdiff(SETS[[set]], REV); r <- intersect(SETS[[set]], REV)
    fm <- rowMeans(Xr[, f, drop = FALSE], na.rm = TRUE); rm_ <- rowMeans(Xr[, r, drop = FALSE], na.rm = TRUE)
    a <- dstat(fm[ref], fm[grp]); b <- dstat(rm_[ref], rm_[grp])
    BY_KEY[[length(BY_KEY) + 1]] <- data.table(comparison = cmp, reference = lv[1], group = lv[2], set = set,
      n_forward = length(f), n_reversed = length(r), n_ref = a[["n_ref"]], n_grp = a[["n_grp"]],
      forward_d = a[["d"]], forward_lower = a[["lower"]], forward_upper = a[["upper"]],
      reversed_raw_d = b[["d"]], reversed_keyed_d = -b[["d"]], reversed_keyed_lower = -b[["upper"]], reversed_keyed_upper = -b[["lower"]])
  }
}
by_item <- rbindlist(BY_ITEM); by_key <- rbindlist(BY_KEY)

## Write ---------
num <- function(DT, k = 4) { DT <- copy(DT); cols <- names(DT)[vapply(DT, is.double, TRUE)]; DT[, (cols) := lapply(.SD, round, k), .SDcols = cols]; DT }
fwrite(num(by_item), sf2b_out("41_by_statement.csv"))
fwrite(num(by_key), sf2b_out("41_by_keying.csv"))
out <- list(script = "41_exploratory_race_by_keying", status = "exploratory, not registered", mode = SF2B$mode,
  groups = lapply(GROUPS[COMPARISONS], function(x) x[c("label", "n")]),
  choices = list(metric = "Observed answers, 1-6; d with the pooled SD; normal-approximation 95% CI.",
                 keyed = "Keyed d = raw d with the sign reversed for reverse-keyed statements; positive = higher score.",
                 sets = "Forward and reversed means within the SFS-8, the SFS-7 and all 13 administered statements; a mean needs one answered statement."),
  by_keying = by_key, by_statement = by_item,
  runtime_secs = as.numeric(difftime(Sys.time(), T0, units = "secs")))
write_json(out, sf2b_out("41_exploratory_race_by_keying.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null")
sf2b_log("41 done: ", nrow(by_item), " statement rows, ", nrow(by_key), " keying rows")
