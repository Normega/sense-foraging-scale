# 39: scaled chi-square difference tests for every Study 2b invariance comparison, for the 8
# and the 7. EXPLORATORY, NOT REGISTERED.
#
# Not part of the filed registration (osf.io/d4a5u) and not in its list of exploratory
# analyses. Specified on 30 November 2026 (decision party on the simulated peer review, card
# ER11), after every registered analysis (and 10-35) had been seen. The paper judges each
# invariance step by the registered conjunctive rule (non-invariant when delta scaled CFI <
# -.010 AND delta scaled RMSEA > .015); reviewers asked for the scaled chi-square difference
# test at each step as well. The difference test is not registered for any comparison; the
# "registered" column says whether the comparison itself was.
#
# Comparisons (each as its own script defines and runs it; nothing about the steps changes):
#   h8        08: tells the modes apart (yes / no)            registered (Section 5, H8)
#   gender    08: men vs women                                 registered (posting-free invariance)
#   race2     24: White only vs not White                      not registered
#   race_bw   24: White only vs Black only                     not registered
#   race3     24: White / Black / other not White              not registered
#   practice  24: never vs current practice                    not registered
#   country   33: six listed countries vs other                not registered (the registered
#                 country comparison needed 200+ per group and did not run; six countries = 173)
#   device    31: computer vs phone                            not registered
#   study     34: Study 2a vs Study 2b                         not registered
# The "registered" labels are for the 8; nothing about the 7 is registered.
# Steps: H8's (sf2b_run_mg, unchanged): configural, thresholds, loadings (Wu & Estabrook
# 2016), each judged against the last step that held, with up to four items released (best
# CFI first); for 24, 31, 33 and 34 also 24's intercepts step (intercepts fixed 0, S's mean
# free, the agreement factor's mean free or fixed 0, partial releases as 24), judged against
# the loadings step. 08 stops at loadings, as it did.
# Method: sf2b_run_mg is rerun (for the 8 it reproduces the reported table; checked against
# 08/24/31/33/34's CSVs, column chisq_matches_reported), then every row's model is refitted
# with that row's releases and the same starting values, and compared with its reference
# model (the model its delta CFI was computed against) by lavTestLRT, lavaan's default for
# WLSMV (Satorra 2000 scaled-shifted difference, A.method = "delta"). The intercepts rows
# repeat 24's two-start fit (the loadings-step solution and lavaan's default, lower fmin
# kept). Both forms: the 8 (as reported) and the 7 (the 8 without U4, sf2b_07: its first
# invariance results). Group ns after excluding missing group; groups below SF2B$country_min
# (200) are flagged.
# Data as 24 reads them (24's preamble is evaluated, nothing fitted: race/ethnicity from the
# extraction's option ids only); 34's matching of Study 2a's answers by source id (2a's
# derived object, as 34 reads it). Settings as registered: ordinal items, WLSMV, theta,
# missing = "pairwise", conditional.x = FALSE (sf2b_sem). Writes aggregates only:
#   output/real/39_invariance_difftest.csv     every step, both forms
#   output/real/39_sfs7_invariance.csv          the 7's step table
#   output/real/39_invariance_merges.csv        categories merged
#   output/real/39_exploratory_invariance_difftest.json
# Run from the repo root:  SF2B_MODE=real Rscript study2b/analysis/39_exploratory_invariance_difftest.R

# Set Up ---------
## Load libraries ---------
packages <- c("jsonlite", "data.table", "lavaan")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
for (thispack in packages) {
  library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE)
}

## Settings: 24's data and functions, nothing fitted ---------
ex24 <- parse("study2b/analysis/24_exploratory_invariance_race.R", keep.source = FALSE)
run_at <- which(vapply(ex24, function(e) is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("INV")), TRUE))
stopifnot(length(run_at) == 1)
for (i in seq_len(run_at - 1)) eval(ex24[[i]], envir = globalenv())
stopifnot(exists("means_syntax"), exists("defined_d"), exists("race_me"), !exists("INV"))
T0 <- Sys.time()
I7 <- setdiff(I8, "sf2b_07")
FORMS <- list(sfs8 = I8, sfs7 = I7)
RACE <- GROUPS

## Study 2a's answers to the 8, matched by source id (as 34) ---------
A2 <- readRDS("F:/radlab_data/sf_study2a/derived/sf2a_real.rds")
stopifnot(identical(A2$mode, "real"))
d2 <- A2$definition
src8 <- D$source[I8]
id2a <- setNames(d2$items[match(src8, d2$source)], I8)
stopifnot(!anyNA(id2a))
X2A <- as.matrix(A2$items_raw[, unname(id2a)]); colnames(X2A) <- I8; storage.mode(X2A) <- "double"
stopifnot(all(X2A %in% c(1:6, NA)), all(X[, I8] %in% c(1:6, NA)))
XALL <- rbind(X2A, as.matrix(X[, I8]))
GALL <- c(rep("1_study2a", nrow(X2A)), rep("2_study2b", nrow(X)))
rm(A2)

## The comparisons ---------
X8 <- as.matrix(X[, I8]); storage.mode(X8) <- "double"
dev <- M$pause_device; cg <- M$country2
REG_H8 <- "registered (osf.io/d4a5u, Section 5, Exploratory analysis: H8)"
REG_GENDER <- "registered (osf.io/d4a5u, Section 5, Exploratory analysis: posting-free invariance by gender)"
NOT <- function(s) paste0("not registered (", s, ")")
COMP <- list(
  h8       = list(script = "08", X = X8, g = M$tells_apart, label = "H8: tells the modes apart (yes / no)", means = FALSE, registered = REG_H8),
  gender   = list(script = "08", X = X8, g = M$gender2, label = "gender (man / woman)", means = FALSE, registered = REG_GENDER),
  race2    = list(script = "24", X = X8, g = RACE$race2$g, label = RACE$race2$label, means = TRUE, registered = NOT("24")),
  race_bw  = list(script = "24", X = X8, g = RACE$race_bw$g, label = RACE$race_bw$label, means = TRUE, registered = NOT("24")),
  race3    = list(script = "24", X = X8, g = RACE$race3$g, label = RACE$race3$label, means = TRUE, registered = NOT("24")),
  practice = list(script = "24", X = X8, g = RACE$practice$g, label = RACE$practice$label, means = TRUE, registered = NOT("24")),
  country  = list(script = "33", X = X8, g = fifelse(cg == "six_countries", "1_six", fifelse(cg == "other", "2_other", NA_character_)),
                  label = "country: six listed countries vs other", means = TRUE,
                  registered = NOT("33; the registered country comparison required 200+ per group and did not run")),
  device   = list(script = "31", X = X8, g = fifelse(dev == "desktop", "1_computer", fifelse(dev == "phone", "2_phone", NA_character_)),
                  label = "device: computer vs phone", means = TRUE, registered = NOT("31")),
  study    = list(script = "34", X = XALL, g = GALL, label = "study: 2a vs 2b", means = TRUE,
                  registered = NOT("34; neither osf.io/vt7gn nor osf.io/d4a5u"))
)

## The scaled difference test ---------
# f0 the reference (less constrained), f1 the step. Warnings are kept, not shown.
lrt <- function(f0, f1) {
  none <- list(chisq_diff = NA_real_, df_diff = NA_real_, p_diff = NA_real_, lrt_method = "", lrt_note = "")
  if (is.null(f0)) return(none)   # configural: nothing to compare with
  if (sf2b_failed(f0) || sf2b_failed(f1)) return(modifyList(none, list(lrt_note = "a model failed")))
  w <- character()
  a <- withCallingHandlers(tryCatch(lavTestLRT(f0, f1), error = function(e) e),
                           warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  if (inherits(a, "error")) return(modifyList(none, list(lrt_note = conditionMessage(a))))
  h <- attr(a, "heading"); h <- if (length(h)) sub("[)].*$", ")", trimws(gsub("[[:space:]]+", " ", h[1]))) else ""
  list(chisq_diff = a[2, "Chisq diff"], df_diff = a[2, "Df diff"], p_diff = a[2, "Pr(>Chisq)"], lrt_method = h,
       lrt_note = paste(unique(trimws(gsub("[[:space:]]+", " ", w))), collapse = "; "))
}

## One comparison, one form ---------
difftest <- function(Xc, items, g, label, means) {
  inv <- sf2b_run_mg(Xc, items, g, label)
  if (!"noninvariant" %in% names(inv$table)) inv$table[, noninvariant := NA]
  # The data exactly as sf2b_run_mg builds them
  keep <- !is.na(g)
  mg <- sf2b_merge_sparse(Xc[keep, items, drop = FALSE], g[keep])
  ncat <- apply(mg$X, 2, function(x) length(unique(x[!is.na(x)])))
  d <- as.data.frame(mg$X); d$.group <- as.character(g[keep]); G <- length(unique(d$.group))
  d <- d[order(d$.group), ]
  n <- as.integer(table(d$.group)); labs <- names(table(d$.group))
  fit_one <- function(step, free, start = NULL) {   # sf2b_run_mg's
    a <- list(sf2b_inv_syntax(items, ncat, G, step, free), d, items, group = ".group", auto.fix.first = FALSE, control = list(iter.max = 3000))
    if (inherits(start, "lavaan")) a$start <- start
    f <- sf2b_try(do.call(sf2b_sem, a))
    if (sf2b_failed(f) && !is.null(a$start)) { a$start <- NULL; f <- sf2b_try(do.call(sf2b_sem, a)) }
    f
  }
  tab <- inv$table; base <- sub(" \\(partial\\)$", "", tab$step)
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
  # 24's intercepts step (only when the loadings step was reached and held)
  last <- tail(tab, 1)
  if (means && grepl("^loadings", last$step) && !isTRUE(last$noninvariant)) {
    ref <- list(cfi = last$cfi, rmsea = last$rmsea)
    fl <- sf2b_try(sf2b_sem(sf2b_inv_syntax(items, ncat, G, "loadings", inv$free), d, items, group = ".group",
                            auto.fix.first = FALSE, control = list(iter.max = 3000)))
    fmin_of <- function(f) if (sf2b_failed(f)) NA_real_ else fitMeasures(f, "fmin")[[1]]
    eig_rel <- function(f) { ev <- tryCatch(eigen(lavInspect(f, "vcov"), symmetric = TRUE, only.values = TRUE)$values, error = function(e) NA_real_)
      min(ev) / max(abs(ev)) }
    fit_m <- function(free_int, ri_free) {   # 24's fit_m, with the form's items
      syn <- c(means_syntax(items, ncat, G, inv$free, free_int, ri_free), defined_d(n, ri_free))
      one <- function(start) { a <- list(syn, d, items, group = ".group", auto.fix.first = FALSE, control = list(iter.max = 3000))
        if (inherits(start, "lavaan")) a$start <- start
        sf2b_try(do.call(sf2b_sem, a)) }
      fs <- list(loadings = if (!sf2b_failed(fl)) one(fl) else simpleError("no loadings fit"), default = one(NULL))
      fm <- vapply(fs, fmin_of, 0); er <- vapply(fs, function(f) if (sf2b_failed(f)) NA_real_ else eig_rel(f), 0)
      ok <- !is.na(fm)
      pick <- if (!any(ok)) "default" else if (sum(ok) == 1) names(fs)[ok] else
        if (abs(diff(fm)) < 1e-7) names(fs)[which.max(er)] else names(fs)[which.min(fm)]
      f <- fs[[pick]]; attr(f, "start") <- pick; f
    }
    mrow <- function(f, st, released) {
      fs <- sf2b_fit_stats(f)
      r <- data.table(step = st, released = paste(released, collapse = " "), converged = !sf2b_failed(f),
                      chisq = fs$chisq.scaled, df = fs$df, cfi = fs$cfi.scaled, rmsea = fs$rmsea.scaled, srmr = fs$srmr,
                      d_cfi = round(fs$cfi.scaled - ref$cfi, 4), d_rmsea = round(fs$rmsea.scaled - ref$rmsea, 4))
      r[, noninvariant := !converged | (!is.na(d_cfi) & d_cfi < SF2B$inv_d_cfi & d_rmsea > SF2B$inv_d_rmsea)]
      cbind(r, reference = held_step, refit_chisq = r$chisq, as.data.table(lrt(held, f)))
    }
    for (ri_free in c(TRUE, FALSE)) {
      st <- if (ri_free) "intercepts, means (RI mean free)" else "intercepts, means (RI mean fixed 0)"
      free_int <- character(); f <- fit_m(free_int, ri_free); r <- mrow(f, st, free_int); rows[[length(rows) + 1]] <- r
      while (isTRUE(r$noninvariant) && length(free_int) < SF2B$partial_max_free) {
        cand <- setdiff(items, free_int)
        cf <- vapply(cand, function(i) { f2 <- fit_m(c(free_int, i), ri_free); if (sf2b_failed(f2)) NA_real_ else fitMeasures(f2, "cfi.scaled")[[1]] }, 0)
        if (all(is.na(cf))) break
        free_int <- c(free_int, cand[which.max(cf)])
        f <- fit_m(free_int, ri_free); r <- mrow(f, paste0(st, " (partial)"), free_int); rows[[length(rows) + 1]] <- r
      }
    }
  }
  list(table = rbindlist(rows, fill = TRUE), groups = setNames(as.list(n), labs),
       merges = if (nrow(mg$log)) mg$log else NULL)
}

## Run (every comparison x form, in parallel) ---------
JOBS <- unlist(lapply(names(COMP), function(k) lapply(names(FORMS), function(fm) list(key = k, form = fm))), recursive = FALSE)
sf2b_log("39: ", length(JOBS), " comparison x form runs on ", SF2B$cores, " workers")
OUT <- sf2b_par_lapply(JOBS, function(j) {
  cp <- COMP[[j$key]]
  sf2b_try(difftest(cp$X, FORMS[[j$form]], cp$g, cp$label, cp$means))
}, data = list(COMP = COMP, FORMS = FORMS, difftest = difftest, lrt = lrt, means_syntax = means_syntax, defined_d = defined_d))

TAB <- list(); MER <- list(); GRP <- list()
for (k in seq_along(JOBS)) {
  j <- JOBS[[k]]; cp <- COMP[[j$key]]; o <- OUT[[k]]
  if (inherits(o, "error")) { sf2b_log("39 FAILED: ", j$key, " ", j$form, ": ", conditionMessage(o)); next }
  gn <- unlist(o$groups)
  TAB[[k]] <- cbind(form = j$form, comparison = j$key, script = cp$script,
                    registered = if (j$form == "sfs8") cp$registered else "not registered (the 7)",
                    groups = paste(names(gn), gn, sep = " = ", collapse = "; "), min_group_n = min(gn),
                    group_below_200 = any(gn < SF2B$country_min), o$table)
  if (!is.null(o$merges)) MER[[k]] <- cbind(form = j$form, comparison = j$key, o$merges)
  GRP[[paste(j$key, j$form)]] <- as.list(gn)
}
TAB <- rbindlist(TAB, fill = TRUE)
TAB[, `:=`(diff_significant = !is.na(p_diff) & p_diff < .05,
           rule_passes = !is.na(noninvariant) & !noninvariant)]
TAB[, significant_though_rule_passes := diff_significant & rule_passes]

## The 8 must reproduce the reported tables ---------
rep_src <- list(h8 = c("08_invariance.csv", "analysis"), gender = c("08_invariance.csv", "analysis"),
                race2 = c("24_invariance.csv", "comparison"), race_bw = c("24_invariance.csv", "comparison"),
                race3 = c("24_invariance.csv", "comparison"), practice = c("24_invariance.csv", "comparison"),
                country = c("33_invariance.csv", "comparison"), device = c("31_invariance.csv", "comparison"),
                study = c("34_invariance.csv", "comparison"))
REP <- rbindlist(lapply(names(rep_src), function(k) {
  f <- sf2b_out(rep_src[[k]][1]); if (!file.exists(f)) return(NULL)
  R <- fread(f, colClasses = list(character = "released"))
  R <- if (rep_src[[k]][2] == "analysis") R[analysis == COMP[[k]]$label] else R[comparison == k]
  R[is.na(released), released := ""]
  cbind(comparison = k, R[, .(step, released, reported_chisq = chisq, reported_d_cfi = d_cfi, reported_d_rmsea = d_rmsea)])
}))
TAB[, .row := .I]
TAB <- merge(TAB, cbind(form = "sfs8", REP), by = c("form", "comparison", "step", "released"), all.x = TRUE, sort = FALSE)
TAB[, chisq_matches_reported := fifelse(form == "sfs8", !is.na(reported_chisq) & abs(chisq - reported_chisq) < 1e-3 &
                                          abs(refit_chisq - chisq) < 1e-3, NA)]
TAB[form == "sfs7", chisq_matches_reported := abs(refit_chisq - chisq) < 1e-3]   # the refit reproduces its own sequence
ord_c <- names(COMP)
TAB[, `:=`(o1 = match(form, names(FORMS)), o2 = match(comparison, ord_c))]
setorder(TAB, o1, o2, .row); TAB[, c("o1", "o2", ".row") := NULL]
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
fwrite(num(TAB[, ..COLS]), sf2b_out("39_invariance_difftest.csv"))
fwrite(num(TAB[form == "sfs7", ..COLS]), sf2b_out("39_sfs7_invariance.csv"))
if (length(MER)) fwrite(rbindlist(MER, fill = TRUE), sf2b_out("39_invariance_merges.csv"))
SUM <- TAB[, .(steps = .N, rule_flags = sum(noninvariant %in% TRUE), diff_significant = sum(diff_significant),
               significant_though_rule_passes = sum(significant_though_rule_passes)), by = .(form, comparison, registered, min_group_n, group_below_200)]
write_json(list(
  status = "EXPLORATORY, NOT REGISTERED (osf.io/d4a5u does not include a difference test); specified 30 November 2026 (card ER11) after every registered analysis and 10-35 had been seen.",
  method = "lavTestLRT(reference, step): lavaan's default for WLSMV (scaled-shifted difference, Satorra 2000). Reference = the model the step's delta CFI/RMSEA was computed against.",
  lavaan = as.character(packageVersion("lavaan")), groups = GRP, summary = num(SUM),
  sfs8_rows_not_matching_reported = n_unmatched,
  significant_though_rule_passes = num(TAB[significant_though_rule_passes == TRUE, .(form, comparison, step, released, chisq_diff, df_diff, p_diff, d_cfi, d_rmsea)]),
  steps = num(TAB[, ..COLS]),
  minutes = round(as.numeric(difftime(Sys.time(), T0, units = "mins")), 1)),
  sf2b_out("39_exploratory_invariance_difftest.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null")
options(width = 250)
print(num(TAB)[, .(form, comparison, min_group_n, step, released, d_cfi, d_rmsea, noninvariant, chisq_diff, df_diff, p_diff, significant_though_rule_passes, chisq_matches_reported)], nrows = 500)
print(num(SUM))
sf2b_log("39: the 8's rows not matching the reported tables: ", n_unmatched)
sf2b_log("39 done in ", round(as.numeric(difftime(Sys.time(), T0, units = "mins")), 1), " min")
