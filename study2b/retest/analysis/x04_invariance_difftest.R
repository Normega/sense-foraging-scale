# x04: scaled chi-square difference tests for the follow-up's invariance comparisons (R2
# across occasions, R5b across arms), for the 8 and the 7. EXPLORATORY, NOT REGISTERED.
#
# Not part of the filed registration (osf.io/cjgv8) and not in its list of reported
# analyses. Specified on 30 November 2026 (decision party on the simulated peer review, card
# ER11), after every registered analysis of the follow-up (and x01-x03) had been seen. R2 and
# R5b are judged by Study 2b's H8 rule (non-invariant when delta scaled CFI < -.010 AND delta
# scaled RMSEA > .015); reviewers asked for the scaled chi-square difference test at each
# step as well. The difference test is not registered; the "registered" column says whether
# the comparison itself was (for the 8; nothing about the 7 is registered).
#
# Comparisons (each as its script runs it; the steps are unchanged):
#   R2 vignettes   03: the two-occasion model (sfr_run_long), vignette arm   registered (R2's test)
#   R2 pooled      03: the same, both arms                                   registered (also reported)
#   R5b arms       06: the second occasion, vignette vs no-vignette arm      registered (R5b)
#                  (sf2b_run_mg)
# Steps: configural, thresholds, loadings (Wu & Estabrook 2016), each judged against the last
# step that held, with up to four items released (best CFI first).
# Method: the script's procedure is rerun (for the 8 it reproduces 03_r2_invariance.csv and
# 06_r5b_invariance.csv; column chisq_matches_reported), every row's model is refitted with
# that row's releases and starting values, and compared with its reference model by
# lavTestLRT, lavaan's default for WLSMV (Satorra 2000 scaled-shifted difference). R5b's
# refit and the test are Study 2b's 39 (its functions lrt and difftest, evaluated from
# study2b/analysis/39_exploratory_invariance_difftest.R, nothing else run). Both forms: the 8
# and the 7 (the 8 without U4, sf2b_07). Settings as registered: ordinal items, WLSMV, theta,
# missing = "pairwise", conditional.x = FALSE. Writes aggregates only:
#   output/real/x04_invariance_difftest.csv   every step, both forms
#   output/real/x04_merges.csv                categories merged
#   output/real/x04_invariance_difftest.json
# Run from the repo root:  SFR_MODE=real Rscript study2b/retest/analysis/x04_invariance_difftest.R

# Set Up ---------
## Load libraries ---------
packages <- c("jsonlite", "data.table", "lavaan")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
for (thispack in packages) {
  library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE)
}

## Settings ---------
source("study2b/retest/analysis/config.R")
stopifnot(SFR$mode == "real")
T0 <- Sys.time()
P <- readRDS(sfr_derived("prepared")); D <- P$defs
I8 <- D$sf8; I7 <- setdiff(I8, SFR$u4)
FORMS <- list(sfs8 = I8, sfs7 = I7)
# 39's difference test and multi-group refit (function definitions only)
ex39 <- parse("study2b/analysis/39_exploratory_invariance_difftest.R", keep.source = FALSE)
for (e in ex39) if (is.call(e) && identical(e[[1]], as.name("<-")) && as.character(e[[2]])[1] %in% c("lrt", "difftest")) eval(e, envir = globalenv())
stopifnot(is.function(lrt), is.function(difftest))

## R2: the two-occasion refit (sfr_run_long's data and fits) ---------
long_difftest <- function(X1, X2, items, label) {
  res <- sfr_run_long(X1, X2, items, label)
  if (!"noninvariant" %in% names(res$table)) res$table[, noninvariant := NA]
  ok <- rowSums(!is.na(X1[, items, drop = FALSE])) > 0 & rowSums(!is.na(X2[, items, drop = FALSE])) > 0
  mg <- sfr_merge_sparse_long(X1[ok, items, drop = FALSE], X2[ok, items, drop = FALSE])
  ncat <- setNames(vapply(items, function(i) length(unique(c(mg$X1[, i], mg$X2[, i])[!is.na(c(mg$X1[, i], mg$X2[, i]))])), 0), items)
  d <- data.frame(mg$X1, mg$X2); names(d) <- c(paste0(items, "_1"), paste0(items, "_2")); ord <- names(d)
  fit_one <- function(step, free, start = NULL) {   # sfr_run_long's
    a <- list(sfr_long_syntax(items, ncat, step, free), d, ord, auto.fix.first = FALSE, control = list(iter.max = 3000))
    if (inherits(start, "lavaan")) a$start <- start
    f <- sf2b_try(do.call(sf2b_sem, a))
    if (sf2b_failed(f) && !is.null(a$start)) { a$start <- NULL; f <- sf2b_try(do.call(sf2b_sem, a)) }
    f
  }
  tab <- res$table; base <- sub(" \\(partial\\)$", "", tab$step)
  rows <- list(); free <- list(thresholds = character(), loadings = character()); held <- NULL; held_step <- NA_character_
  for (st in unique(base)) {
    idx <- which(base == st); last_f <- NULL; last_rel <- character()
    for (k in idx) {
      rel <- if (nzchar(tab$released[k])) strsplit(tab$released[k], " ", fixed = TRUE)[[1]] else character()
      fr <- free; if (st != "configural") fr[[st]] <- c(fr[[st]], rel)
      f <- fit_one(st, fr, held)
      refit_chisq <- if (sf2b_failed(f)) NA_real_ else round(fitMeasures(f, "chisq.scaled")[[1]], 4)
      rows[[length(rows) + 1]] <- cbind(tab[k, .(step, released, converged, chisq, df, cfi, rmsea, srmr, d_cfi, d_rmsea, noninvariant)],
                                        reference = if (st == "configural") "" else held_step, refit_chisq = refit_chisq,
                                        as.data.table(lrt(if (st == "configural") NULL else held, f)))
      last_f <- f; last_rel <- rel
    }
    if (st != "configural") free[[st]] <- c(free[[st]], last_rel)
    held <- last_f; held_step <- tab$step[tail(idx, 1)]
    if (sf2b_failed(last_f) || isTRUE(tail(tab$noninvariant[idx], 1))) break
  }
  list(table = rbindlist(rows, fill = TRUE), groups = list(occasion_pairs = res$n), merges = res$merges,
       latent_retest_r = res$latent_retest_r, holds_through_loadings = res$holds_through_loadings)
}

## Run ---------
vig <- P$meta$arm == "vignettes"; all_ <- rep(TRUE, nrow(P$meta))
REG <- c(r2_vignettes = "registered (osf.io/cjgv8, R2: the test)", r2_pooled = "registered (osf.io/cjgv8, R2: also reported)",
         r5b_arms = "registered (osf.io/cjgv8, R5b)")
TAB <- list(); MER <- list(); LAT <- list()
for (fm in names(FORMS)) {
  items <- FORMS[[fm]]
  runs <- list(
    r2_vignettes = function() long_difftest(P$scale_t1[vig, items, drop = FALSE], P$scale_t2[vig, items, drop = FALSE], items, "R2 vignettes"),
    r2_pooled    = function() long_difftest(P$scale_t1[all_, items, drop = FALSE], P$scale_t2[all_, items, drop = FALSE], items, "R2 pooled"),
    r5b_arms     = function() difftest(P$scale_t2, items, P$meta$arm, "R5b arms (T2)", FALSE))
  for (k in names(runs)) {
    o <- sf2b_try(runs[[k]]())
    if (inherits(o, "error")) { sfr_log("x04 FAILED: ", k, " ", fm, ": ", conditionMessage(o)); next }
    gn <- unlist(o$groups)
    TAB[[paste(fm, k)]] <- cbind(form = fm, comparison = k, script = if (startsWith(k, "r2")) "03" else "06",
      registered = if (fm == "sfs8") REG[[k]] else "not registered (the 7)",
      groups = paste(names(gn), gn, sep = " = ", collapse = "; "), min_group_n = min(gn), group_below_200 = any(gn < SF2B$country_min),
      o$table)
    if (!is.null(o$merges) && nrow(o$merges)) MER[[paste(fm, k)]] <- cbind(form = fm, comparison = k, o$merges)
    if (!is.null(o$latent_retest_r)) LAT[[paste(fm, k)]] <- data.table(form = fm, comparison = k, holds_through_loadings = o$holds_through_loadings,
      latent_retest_r = o$latent_retest_r[["est"]], lower = o$latent_retest_r[["lower"]], upper = o$latent_retest_r[["upper"]])
  }
}
TAB <- rbindlist(TAB, fill = TRUE)
TAB[, `:=`(diff_significant = !is.na(p_diff) & p_diff < .05, rule_passes = !is.na(noninvariant) & !noninvariant)]
TAB[, significant_though_rule_passes := diff_significant & rule_passes]

## The 8 must reproduce 03's and 06's tables ---------
R03 <- fread(sfr_out("03_r2_invariance.csv"), colClasses = list(character = "released"))
R06 <- fread(sfr_out("06_r5b_invariance.csv"), colClasses = list(character = "released"))
REP <- rbind(R03[, .(comparison = fifelse(sample == "vignettes", "r2_vignettes", "r2_pooled"), step, released, reported_chisq = chisq)],
             R06[, .(comparison = "r5b_arms", step, released, reported_chisq = chisq)])
REP[is.na(released), released := ""]
TAB[, .row := .I]
TAB <- merge(TAB, cbind(form = "sfs8", REP), by = c("form", "comparison", "step", "released"), all.x = TRUE, sort = FALSE)
setorder(TAB, .row); TAB[, .row := NULL]
TAB[, chisq_matches_reported := fifelse(form == "sfs8", !is.na(reported_chisq) & abs(chisq - reported_chisq) < 1e-3 & abs(refit_chisq - chisq) < 1e-3,
                                        abs(refit_chisq - chisq) < 1e-3)]
n_unmatched <- TAB[form == "sfs8" & !(chisq_matches_reported %in% TRUE), .N]

## Write ---------
num <- function(DT, k = 4) { DT <- copy(DT); cols <- setdiff(names(DT)[vapply(DT, is.numeric, TRUE)], "p_diff")
  DT[, (cols) := lapply(.SD, function(x) round(x, k)), .SDcols = cols]
  if ("p_diff" %in% names(DT)) DT[, p_diff := signif(p_diff, 3)]
  DT }
COLS <- c("form", "comparison", "script", "registered", "groups", "min_group_n", "group_below_200", "step", "released", "reference",
          "converged", "chisq", "df", "cfi", "rmsea", "srmr", "d_cfi", "d_rmsea", "noninvariant", "rule_passes",
          "chisq_diff", "df_diff", "p_diff", "diff_significant", "significant_though_rule_passes", "lrt_method", "lrt_note",
          "refit_chisq", "reported_chisq", "chisq_matches_reported")
fwrite(num(TAB[, ..COLS]), sfr_out("x04_invariance_difftest.csv"))
if (length(MER)) fwrite(rbindlist(MER, fill = TRUE), sfr_out("x04_merges.csv"))
LAT <- rbindlist(LAT)
write_json(list(
  status = "EXPLORATORY, NOT REGISTERED (osf.io/cjgv8 does not include a difference test); specified 30 November 2026 (card ER11) after every registered analysis had been seen.",
  method = "lavTestLRT(reference, step): lavaan's default for WLSMV (scaled-shifted difference, Satorra 2000). Reference = the model the step's delta CFI/RMSEA was computed against.",
  lavaan = as.character(packageVersion("lavaan")), sfs8_rows_not_matching_reported = n_unmatched,
  latent_retest_r_last_step_held = num(LAT),
  steps = num(TAB[, ..COLS]),
  minutes = round(as.numeric(difftime(Sys.time(), T0, units = "mins")), 1)),
  sfr_out("x04_invariance_difftest.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null")
options(width = 250)
print(num(TAB)[, .(form, comparison, groups, step, released, d_cfi, d_rmsea, noninvariant, chisq_diff, df_diff, p_diff, significant_though_rule_passes, chisq_matches_reported)])
print(num(LAT))
sfr_log("x04: the 8's rows not matching the reported tables: ", n_unmatched)
sfr_log("x04: done in ", round(as.numeric(difftime(Sys.time(), T0, units = "mins")), 1), " min")
