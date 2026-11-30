# 36: 26's comparison with FFMQ Observing, rerun with 20's battery-wide agreement factor, for the SFS-8 and the SFS-7. EXPLORATORY, NOT REGISTERED.
#
# Not part of the filed registration (osf.io/d4a5u) and not in its list of exploratory
# analyses. Specified on 30 November 2026 (decision party on the simulated peer review,
# card ED1), after every registered analysis and 10-35 had been seen, so every number here
# is hypothesis-generating only. No registered cell, test or output is changed.
#
# Why: the registered models, and 26, remove agreement (acquiescence) from the scale's
# statements only, so the scale is agreement-corrected while FFMQ Observing and the
# validity measures are not. The reviewers flagged the asymmetry. 20 showed that agreement
# modelled across the battery moves several cells of the 8 and of Observing by different
# amounts (e.g. SPSQ-SF Sensory Discomfort, ASI-3 Physical Concerns, SBI), so some of 26's
# differences could be the asymmetry rather than the constructs.
#
# Method.
#   1. 26's latent model for every criterion (04's model for the measure with the FFMQ
#      Observing factor added; single items as single-indicator factors with no residual;
#      Brief MAIA-2 with decision 46's bound), with 20's battery-wide agreement factor A in
#      place of the scale's own: A loads on every item of every multi-item instrument in the
#      model (the scale, the FFMQ-15 items in the model, the criterion's instrument) in the
#      raw direction, equal loadings within an instrument and free between, variance 1,
#      uncorrelated with every content factor; single items get no A loading. Built by 20's
#      model builder and fitted by 20's run_spec, both taken from 20 as written, so the
#      usability checks (convergence, keyed orientation, 10's improper_of, vcov, finite A
#      SEs, identification by reversed items) are 20's.
#   2. Every model holds the scale, whose reversed statements identify A and anchor its
#      loadings on the other instruments: the condition under which 20 estimates A's
#      loadings freely (its parts a-d). 20's "calibrated" sensitivity (A's loadings fixed at
#      their values from each instrument's model with the 8) applies only to models without
#      the 8 and is not needed here. 20's own cells (the 8's battery-A r from part a;
#      Observing's battery-A and calibrated r from part e's matrix) are given beside these
#      for the 8 as a check.
#   3. 20's fallback chain per model: full A; A on the instruments with reversed items
#      only; the registered form (A on the scale only). The form used is reported, and a
#      model that needed a step past full is flagged.
#   4. Labelled: r_x = cor(S, x), o_x = cor(Observing, x), d_x := r_x - o_x, delta-method
#      95% CI and Wald p; Holm within form over every latent criterion except Observing
#      itself (26's family). Practice group (current vs never) as 26's MIMIC (S ~ bS*grp,
#      Observing ~ bO*grp, residual variances 1; A ~ 0*grp), outside the family, as in 26.
#   5. Both forms: the SFS-8 (D$sf8) and the SFS-7 (the 8 without U4, sf2b_07, as 15, 25,
#      30, 35). The registered column is 26_latent.csv / 26_practice.csv for the 8 (26's
#      models are refitted here as a reproduction check) and, for the 7, 26's models (taken
#      as written) with the 7 in place of the 8, so the two columns are like-for-like.
#
# Settings as registered (Section 5): ordinal items, WLSMV, theta, missing = "pairwise",
# conditional.x = FALSE. CHOICES below are written to the JSON. Writes aggregates only:
#   output/real/36_vs_observing_battery.csv, 36_practice.csv, 36_fit.csv,
#   36_exploratory_vs_observing_battery.json
# Run from the repo root:  SF2B_MODE=real Rscript study2b/analysis/36_exploratory_vs_observing_battery.R

# Set Up ---------
## Load libraries ---------
packages <- c("jsonlite", "data.table", "lavaan", "psych")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
for (thispack in packages) {
  library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE)
}

## Settings: 04's data, nothing fitted (as 12, 20, 26) ---------
source("study2b/analysis/config.R")
source("study2b/analysis/sf2b_models.R")
stopifnot(SF2B$mode == "real")
T0 <- Sys.time()
ex04 <- parse("study2b/analysis/04_validity.R", keep.source = FALSE)
first_fit <- which(vapply(ex04, function(e) grepl("^sf2b_log\\(\"fitting", deparse(e)[1]), TRUE))
stopifnot(length(first_fit) == 1)
for (i in seq_len(first_fit - 1)) eval(ex04[[i]], envir = globalenv())
stopifnot(exists("DAT"), exists("score_items"), !exists("RES"))

# Definitions taken as written from 10, 20 and 26 (top-level assignments, evaluated here).
is_def <- function(e, nm) is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name(nm))
take <- function(file, nm) {
  ex <- Filter(function(e) is_def(e, nm), as.list(parse(file.path("study2b/analysis", file), keep.source = FALSE)))
  stopifnot(length(ex) >= 1)
  eval(ex[[1]][[3]], envir = globalenv())
}
F20 <- "20_exploratory_battery_agreement.R"; F26 <- "26_exploratory_vs_observing.R"
improper_of <- take("10_deviation_maia.R", "improper_of")
for (nm in c("improper_list", "sem_txt", "sf2b_sem_loud", "fit_w", "groups_of", "a_on_of", "build_model", "orient_ok", "run_spec",
             "chain_of", "run_chains", "form_of", "fit_row", "chain_rows", "mname", "get_est", "INST_OF"))
  assign(nm, take(F20, nm), envir = globalenv())
environment(sf2b_sem_loud) <- environment(sf2b_sem)
model_of <- take(F26, "model_of"); run_task <- take(F26, "run_task"); SINGLE_CRIT <- take(F26, "SINGLE_CRIT")

OBS <- "ffmq_observing"; MAIA_BOUND <- 9; NB <- SF2B_H2
BLOCKS <- SF2B_MEASURES
DAT$grp <- fifelse(M$practice_group == "current", 1, fifelse(M$practice_group == "never", 0, NA_real_))
G_DAT <- DAT[!is.na(DAT$grp), , drop = FALSE]
stopifnot(sum(DAT$grp == 1, na.rm = TRUE) == 443, sum(DAT$grp == 0, na.rm = TRUE) == 164)
stopifnot(D$source[["sf2b_07"]] == "U4", "sf2b_07" %in% D$reversed)
FORMS <- list(sf8 = D$sf8, sf7 = setdiff(D$sf8, "sf2b_07"))
FORM_LABEL <- c(sf8 = "SFS-8 (the 8)", sf7 = "SFS-7 (the 8 without U4, sf2b_07)")
LABELS <- setNames(SF2B_PREDICTED$label, SF2B_PREDICTED$score)

CHOICES <- list(
  status = "Exploratory and post hoc: specified 30 November 2026 (decision party on the simulated peer review, card ED1) after every registered analysis and 10-35 were seen. Not registered.",
  models = "26's model for each criterion: 04's model for the measure with the FFMQ Observing factor added (the FFMQ model already holds it); single items (life satisfaction, the past-week items, the engaged pause) as single-indicator factors with no residual variance; Brief MAIA-2 with decision 46's bound. Observing correlates freely with S and with every validity factor.",
  agreement_factor = "20's battery-wide A, built by 20's build_model and fitted by 20's run_spec as written: A loads on every item of every multi-item instrument in the model (the scale; FFMQ-15, i.e. Observing's three items or, in the FFMQ model, all 15; the criterion's instrument) in the raw direction; equal loadings within an instrument, free between; variance 1; uncorrelated with every content factor and (MIMIC) A ~ 0*grp. Single items get no A loading. Every model holds the scale, so the scale's reversed statements identify A.",
  calibration = "Not used. In 20, 'calibrated' fixes A's loading on each instrument at its estimate from the instrument's model with the 8, and is applied only to models without the 8, where A would otherwise be identified only by other instruments' reversed subscales. Every model here holds the scale, which is the case where 20 estimates A's loadings freely. 20's cells are reported beside these for the 8 (r_S_20: 20_a's battery-A r of the 8; r_obs_20 and r_obs_20_calibrated: part e's matrix cell of Observing, battery A and calibrated).",
  fallback = "20's chain per model, until one is usable: full A; A on the instruments with reversed items in the model only (which drops A from Observing's three items, none reversed, outside the FFMQ model); the registered form (A on the scale only). A model whose full form was unusable is flagged (fell_back) with the form used.",
  usable = "20's rule: converged, every factor oriented as keyed, proper by 10's improper_of() (single-indicator loadings of 1 excepted), parameter covariance matrix with no eigenvalue below -1e-6, every free A loading with a finite SE, A identified by reversed items.",
  holm = "Holm within form over the latent differences of every criterion except Observing itself (26's family), separately for the registered and the battery-A columns. Practice group outside the family (26).",
  practice = "26's MIMIC on cases with a practice group (current 1, never 0): S ~ bS*grp, Observing ~ bO*grp, residual variances 1, their residual covariance free; dd := bS - bO. Battery A: A on the scale and Observing's items, A ~ 0*grp.",
  forms = "SFS-8 = D$sf8 (sf2b_01, 02, 03, 04, 06, 07, 09, 10; reversed 02, 07, 09). SFS-7 = the 8 without U4 (sf2b_07), as 15, 25, 30 and 35; reversed 02 and 09. In 20's builder the scale's A group keeps the name sf8 for the 7 too; outputs relabel it sf7.",
  registered = "The 8: 26_latent.csv and 26_practice.csv (26's models are also refitted here, as a check). The 7: 26's run_task and model_of taken as written, with the 7 in place of the 8 (the registered agreement factor on the 7's statements), and 26's practice MIMIC likewise.",
  survives = "A difference from Observing 'survives' battery-wide agreement when its Holm-adjusted p is below .05 in both columns; listed also by unadjusted 95% CI excluding zero.")

## Form switching: 20's functions read I8 and ALL_REV, and run_chains reads PAR ---------
use_form <- function(items) {
  assign("I8", items, envir = globalenv())
  assign("ALL_REV", c(intersect(items, D$reversed), unlist(lapply(D$validity, `[[`, "reverse"))), envir = globalenv())
  assign("PAR", list(DAT = DAT, G_DAT = G_DAT, D = D, score_items = score_items, I8 = items, NB = NB, INST_OF = INST_OF, ALL_REV = ALL_REV,
                     MAIA_BOUND = MAIA_BOUND, groups_of = groups_of, a_on_of = a_on_of, build_model = build_model, orient_ok = orient_ok,
                     run_spec = run_spec, fit_w = fit_w, sf2b_sem_loud = sf2b_sem_loud, improper_of = improper_of, improper_list = improper_list),
         envir = globalenv())
}

## Specs ---------
TASKS <- c(lapply(names(BLOCKS), function(b) list(block = b, scores = BLOCKS[[b]], single = NULL)),
           lapply(SINGLE_CRIT, function(v) list(block = v, scores = character(), single = v)))
spec36 <- function(t, a_mode = "full") {
  if (!is.null(t$single)) { v <- t$single
    return(list(part = "latent", name = t$block, has8 = TRUE, scores = OBS, singles = v, a_mode = a_mode, s_corr = TRUE, crit = v,
                struct = c(sprintf("%s ~~ o_%s*L_%s", OBS, v, v), sprintf("d_%s := r_%s - o_%s", v, v, v)))) }
  scores <- unique(c(OBS, t$scores)); crit <- setdiff(scores, OBS)
  list(part = "latent", name = t$block, has8 = TRUE, scores = scores, a_mode = a_mode, s_corr = TRUE, crit = crit,
       struct = c(sprintf("%s ~~ o_%s*%s", OBS, crit, crit), sprintf("d_%s := r_%s - o_%s", crit, crit, crit)))
}
spec_practice <- function(a_mode = "full") list(part = "practice", name = "practice group", has8 = TRUE, scores = OBS, a_mode = a_mode, s_corr = TRUE,
  struct = c("S ~ bS*grp", sprintf("%s ~ bO*grp", OBS), "dd := bS - bO"), covariate = "grp", data = "grp")
# 26's practice MIMIC, registered agreement factor, for a given item set.
reg_practice <- function(items) {
  syn <- c(sf2b_scale_syntax(items), sf2b_validity_syntax(OBS, D), "S ~ bS*grp", paste0(OBS, " ~ bO*grp"), "dd := bS - bO")
  f <- sf2b_try(sf2b_sem(syn, G_DAT, ordered = unique(c(items, score_items[[OBS]]))))
  if (sf2b_failed(f)) return(data.table(label = c("bS", "bO", "dd"), est = NA_real_, error = sf2b_msg(f)))
  as.data.table(parameterEstimates(f))[label %in% c("bS", "bO", "dd"), .(label, est, se, ci.lower, ci.upper, pvalue)]
}

## Fit both forms ---------
relabel <- function(x, fm) if (fm == "sf7") gsub("the 8", "the 7", gsub("\\bsf8\\b", "sf7", x, perl = TRUE), fixed = TRUE) else x
RUN <- list()
for (fm in names(FORMS)) {
  items <- FORMS[[fm]]; use_form(items)
  sf2b_log("36 ", fm, ": battery A, ", length(TASKS) + 1, " chains")
  t1 <- Sys.time()
  CH <- run_chains(c(lapply(TASKS, function(t) chain_of(spec36(t))), list(chain_of(spec_practice()))), paste("36", fm))
  secs_A <- as.numeric(difftime(Sys.time(), t1, units = "secs"))
  sf2b_log("36 ", fm, ": registered (26's models), ", length(TASKS), " models")
  REG <- sf2b_par_lapply(TASKS, run_task, data = list(DAT = DAT, D = D, I8 = items, OBS = OBS, MAIA_BOUND = MAIA_BOUND,
                                                      score_items = score_items, model_of = model_of))
  RUN[[fm]] <- list(CH = CH, REG = REG, REGP = reg_practice(items), secs_A = secs_A)
}

## Assemble ---------
num <- function(DT, k = 4) { cols <- names(DT)[vapply(DT, is.numeric, TRUE) & !grepl("^p($|_)", names(DT))]
  DT[, (cols) := lapply(.SD, function(x) round(x, k)), .SDcols = cols]
  pc <- names(DT)[grepl("^p($|_)", names(DT)) & vapply(DT, is.numeric, TRUE)]; if (length(pc)) DT[, (pc) := lapply(.SD, signif, 3), .SDcols = pc]; DT }
L26 <- fread(sf2b_out("26_latent.csv")); P26 <- fread(sf2b_out("26_practice.csv"))
A20 <- fread(sf2b_out("20_a_correlations_with_8.csv"))
C20 <- fread(sf2b_out("20_e_cell_changes.csv"))
cell20 <- function(x, col) { v <- C20[(a == OBS & b == x) | (a == x & b == OBS)][[col]]; if (length(v)) v[1] else NA_real_ }

lat_A <- function(CH, fm) rbindlist(lapply(seq_along(TASKS), function(i) {
  ch <- CH[[i]]; u <- ch$used; sp <- ch$attempts[[1]]$spec
  step <- if (is.null(u)) NA_integer_ else u$step
  base <- data.table(criterion = sp$crit, block = sp$name, form_used = relabel(form_of(u), fm), a_on = if (is.null(u)) "" else relabel(paste(u$a_on, collapse = " "), fm),
                     chain_step = step, fell_back = is.null(u) || step > 1, attempts = length(ch$attempts),
                     first_form_problem = if (isTRUE(ch$attempts[[1]]$usable)) "" else paste(Filter(nzchar, c(ch$attempts[[1]]$error, ch$attempts[[1]]$improper,
                       if (isFALSE(ch$attempts[[1]]$vcov_ok)) "vcov not positive definite", if (isFALSE(ch$attempts[[1]]$a_se_ok)) "A loading SE not finite")), collapse = "; "))
  if (is.null(u)) return(base)
  e <- as.data.table(u$est)
  g <- function(l, col) { v <- e[label == l][[col]]; if (length(v)) v[1] else NA_real_ }
  aq <- as.data.table(u$aq)
  cbind(base, data.table(
    r_S_A = vapply(sp$crit, function(x) g(paste0("r_", x), "est"), 0), r_S_A_lo = vapply(sp$crit, function(x) g(paste0("r_", x), "ci.lower"), 0),
    r_S_A_hi = vapply(sp$crit, function(x) g(paste0("r_", x), "ci.upper"), 0),
    r_obs_A = vapply(sp$crit, function(x) g(paste0("o_", x), "est"), 0), r_obs_A_lo = vapply(sp$crit, function(x) g(paste0("o_", x), "ci.lower"), 0),
    r_obs_A_hi = vapply(sp$crit, function(x) g(paste0("o_", x), "ci.upper"), 0),
    d_A = vapply(sp$crit, function(x) g(paste0("d_", x), "est"), 0), d_A_lo = vapply(sp$crit, function(x) g(paste0("d_", x), "ci.lower"), 0),
    d_A_hi = vapply(sp$crit, function(x) g(paste0("d_", x), "ci.upper"), 0), p_A = vapply(sp$crit, function(x) g(paste0("d_", x), "pvalue"), 0),
    r_S_obs_A = g(paste0("r_", OBS), "est"),
    a_loadings = if (nrow(aq)) relabel(paste(sprintf("%s %.3f", aq$instrument, aq$est), collapse = "; "), fm) else ""))
}), fill = TRUE)
lat_reg <- function(REG) {
  x <- rbindlist(lapply(Filter(function(r) r$ok, REG), `[[`, "r"))
  x[, .(criterion, r_S_reg = r_8, r_S_reg_lo = r_8_lo, r_S_reg_hi = r_8_hi, r_obs_reg = r_obs, r_obs_reg_lo = r_obs_lo, r_obs_reg_hi = r_obs_hi,
        d_reg = diff, d_reg_lo = diff_lo, d_reg_hi = diff_hi, p_reg = p)]
}

OUT <- list(); PRAC <- list(); CHECKS <- list(); FITS <- list(); FLAGS <- list()
for (fm in names(FORMS)) {
  R <- RUN[[fm]]
  A <- lat_A(R$CH, fm)
  RG_here <- lat_reg(R$REG)
  if (fm == "sf8") {
    RG <- L26[, .(criterion, r_S_reg = r_8, r_S_reg_lo = r_8_lo, r_S_reg_hi = r_8_hi, r_obs_reg = r_obs, r_obs_reg_lo = r_obs_lo, r_obs_reg_hi = r_obs_hi,
                  d_reg = diff, d_reg_lo = diff_lo, d_reg_hi = diff_hi, p_reg = p, p_holm_reg = p_holm)]
    chk <- merge(RG[, .(criterion, d26 = d_reg, r26 = r_S_reg)], RG_here[, .(criterion, d_here = d_reg, r_here = r_S_reg)], by = "criterion")
    CHECKS$registered_8_refit_vs_26_max_abs_diff <- max(abs(c(chk$d26 - chk$d_here, chk$r26 - chk$r_here)))
    RG[, registered_source := "26_latent.csv"]
  } else {
    RG <- copy(RG_here); RG[, p_holm_reg := p.adjust(p_reg, "holm")]; RG[, registered_source := "26's models with the 7 (this script)"]
  }
  X <- merge(RG, A, by = "criterion", all = TRUE, sort = FALSE)
  X[, p_holm_A := p.adjust(p_A, "holm")]
  X[, `:=`(form = fm, label = fifelse(criterion %in% names(LABELS), LABELS[criterion], criterion), change_d = d_A - d_reg,
           change_r_S = r_S_A - r_S_reg, change_r_obs = r_obs_A - r_obs_reg,
           holm_sig_reg = p_holm_reg < .05, holm_sig_A = p_holm_A < .05,
           ci_excl0_reg = d_reg_lo > 0 | d_reg_hi < 0, ci_excl0_A = d_A_lo > 0 | d_A_hi < 0)]
  if (fm == "sf8") {
    X <- merge(X, A20[, .(criterion = score, r_S_20 = r_battery_A)], by = "criterion", all.x = TRUE, sort = FALSE)
    X[, `:=`(r_obs_20 = vapply(criterion, cell20, 0, col = "r_battery_A"), r_obs_20_calibrated = vapply(criterion, cell20, 0, col = "r_calibrated"))]
    X[, d_20_calibrated := r_S_20 - r_obs_20_calibrated]
    CHECKS$max_abs_diff_r_S_A_vs_20 <- X[, max(abs(r_S_A - r_S_20), na.rm = TRUE)]
  }
  X <- X[order(match(criterion, c(SF2B_PREDICTED$score, SINGLE_CRIT)))]
  OUT[[fm]] <- X
  # Practice.
  pu <- R$CH[[length(TASKS) + 1]]$used
  pe <- if (!is.null(pu)) as.data.table(pu$est)[label %in% c("bS", "bO", "dd")] else
    data.table(label = c("bS", "bO", "dd"), est = NA_real_, ci.lower = NA_real_, ci.upper = NA_real_, pvalue = NA_real_)
  preg <- if (fm == "sf8") P26[, .(label = c("bS", "bO", "dd"), est_reg = est, lo_reg = ci.lower, hi_reg = ci.upper, p_reg = pvalue)]
          else R$REGP[, .(label, est_reg = est, lo_reg = ci.lower, hi_reg = ci.upper, p_reg = pvalue)]
  if (fm == "sf8") CHECKS$practice_registered_8_refit_vs_26_max_abs_diff <- max(abs(reg_practice(FORMS$sf8)$est - P26$est))
  PRAC[[fm]] <- merge(preg, pe[, .(label, est_A = est, lo_A = ci.lower, hi_A = ci.upper, p_A = pvalue)], by = "label", all = TRUE)[
    , `:=`(form = fm, quantity = c(bS = "scale (S): current - never", bO = "Observing: current - never", dd = "difference")[label],
           n = nrow(G_DAT), form_used = relabel(form_of(pu), fm), a_on = if (is.null(pu)) "" else relabel(paste(pu$a_on, collapse = " "), fm))]
  # Fit log.
  FITS[[fm]] <- rbind(cbind(form = fm, chain_rows(R$CH, "battery A", function(r) r$spec$name)),
                      cbind(form = fm, rbindlist(lapply(R$REG, function(r) c(list(part = "registered (26's model)", model = r$task$block, ok = r$ok, error = r$error %||% ""),
                                                                              r$fit[setdiff(names(r$fit), "block")])), fill = TRUE)), fill = TRUE)
  FLAGS[[fm]] <- list(fell_back = X[fell_back == TRUE, .(criterion, form_used, first_form_problem)],
                      battery_none_usable = X[is.na(d_A), criterion], registered_failed = vapply(Filter(function(r) !r$ok, R$REG), function(r) r$task$block, ""),
                      attempts_failed_or_unusable = FITS[[fm]][part == "battery A" & usable == FALSE, .(model, chain_step, a_mode, error, improper)])
}
LAT <- rbindlist(OUT, fill = TRUE)
COLS <- c("form", "criterion", "label", "block", "r_S_reg", "r_S_reg_lo", "r_S_reg_hi", "r_obs_reg", "r_obs_reg_lo", "r_obs_reg_hi",
          "d_reg", "d_reg_lo", "d_reg_hi", "p_reg", "p_holm_reg", "r_S_A", "r_S_A_lo", "r_S_A_hi", "r_obs_A", "r_obs_A_lo", "r_obs_A_hi",
          "d_A", "d_A_lo", "d_A_hi", "p_A", "p_holm_A", "change_r_S", "change_r_obs", "change_d", "holm_sig_reg", "holm_sig_A", "ci_excl0_reg", "ci_excl0_A",
          "r_S_obs_A", "form_used", "a_on", "chain_step", "fell_back", "first_form_problem", "a_loadings", "registered_source",
          "r_S_20", "r_obs_20", "r_obs_20_calibrated", "d_20_calibrated")
LAT <- LAT[, intersect(COLS, names(LAT)), with = FALSE]
PRACTICE <- rbindlist(PRAC, fill = TRUE)[, .(form, quantity, n, est_reg, lo_reg, hi_reg, p_reg, est_A, lo_A, hi_A, p_A, form_used, a_on)]
FIT <- rbindlist(FITS, fill = TRUE)
FIT[form == "sf7", a_on := relabel(a_on, "sf7")]

summ <- function(fm) { X <- OUT[[fm]]
  arr <- function(x) I(as.character(x))   # a JSON array even with one element (auto_unbox)
  l <- list(form = FORM_LABEL[[fm]], criteria = nrow(X),
       holm_significant_registered = X[holm_sig_reg == TRUE, criterion], holm_significant_battery_A = X[holm_sig_A == TRUE, criterion],
       survive_battery_A = X[holm_sig_reg == TRUE & holm_sig_A == TRUE, criterion], lost_under_battery_A = X[holm_sig_reg == TRUE & !(holm_sig_A %in% TRUE), criterion],
       gained_under_battery_A = X[!(holm_sig_reg %in% TRUE) & holm_sig_A == TRUE, criterion],
       ci_excludes_zero_registered = X[ci_excl0_reg == TRUE, criterion], ci_excludes_zero_battery_A = X[ci_excl0_A == TRUE, criterion],
       median_abs_d_registered = median(abs(X$d_reg), na.rm = TRUE), median_abs_d_battery_A = median(abs(X$d_A), na.rm = TRUE),
       r_S_observing_battery_A_range = range(X$r_S_obs_A, na.rm = TRUE),
       models_fell_back = FLAGS[[fm]]$fell_back, battery_none_usable = FLAGS[[fm]]$battery_none_usable, registered_failed = FLAGS[[fm]]$registered_failed,
       battery_seconds = round(RUN[[fm]]$secs_A))
  for (k in c("holm_significant_registered", "holm_significant_battery_A", "survive_battery_A", "lost_under_battery_A", "gained_under_battery_A",
              "ci_excludes_zero_registered", "ci_excludes_zero_battery_A", "battery_none_usable", "registered_failed")) l[[k]] <- arr(l[[k]])
  l }

## Write ---------
fwrite(num(copy(LAT)), sf2b_out("36_vs_observing_battery.csv"))
fwrite(num(copy(PRACTICE)), sf2b_out("36_practice.csv"))
fwrite(FIT, sf2b_out("36_fit.csv"))
write_json(list(
  analysis = "36: 26's comparison of the scale with FFMQ Observing, rerun with 20's battery-wide agreement factor, for the SFS-8 and the SFS-7. EXPLORATORY, NOT REGISTERED (osf.io/d4a5u does not include it); specified 30 November 2026 (decision party on the simulated peer review, card ED1) after every registered analysis and 10-35 were seen.",
  mode = SF2B$mode, tag = SF2B$tag, written = format(Sys.time(), "%Y-%m-%d %H:%M"),
  software = list(R = R.version.string, lavaan = as.character(packageVersion("lavaan"))),
  n = nrow(DAT), n_practice = nrow(G_DAT), choices = CHOICES, checks = CHECKS,
  summary = lapply(setNames(names(FORMS), names(FORMS)), summ),
  latent = num(copy(LAT)), practice = num(copy(PRACTICE)),
  models = list(fitted = nrow(FIT), not_usable = FIT[part == "battery A" & usable == FALSE, .(form, model, chain_step, a_mode, error, improper)],
                registered_failed = FIT[part != "battery A" & ok == FALSE, .(form, model, error)]),
  minutes = round(as.numeric(difftime(Sys.time(), T0, units = "mins")), 1), cores = SF2B$cores),
  sf2b_out("36_exploratory_vs_observing_battery.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null")
print(num(copy(LAT))[, .(form, criterion, d_reg, d_reg_lo, d_reg_hi, p_holm_reg, d_A, d_A_lo, d_A_hi, p_holm_A, form_used)], nrows = 200)
print(num(copy(PRACTICE)))
print(CHECKS)
sf2b_log("36 done in ", round(as.numeric(difftime(Sys.time(), T0, units = "mins")), 1), " min")
