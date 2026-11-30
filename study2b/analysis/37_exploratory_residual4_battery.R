# 37: 18's residual of the scale after its four H2 neighbours, with 20's battery-wide agreement factor, for the SFS-8 and the SFS-7. EXPLORATORY, NOT REGISTERED.
#
# Not part of the filed registration (osf.io/d4a5u) and not in its list of exploratory
# analyses. Specified on 30 November 2026 (decision party on the simulated peer review,
# card EO3), after every registered analysis and 10-35 had been seen, so every number here
# is hypothesis-generating only. No registered cell, test or output is changed.
#
# Why: 18's residual (what is left of the 8 once FFMQ Observing, SBI Savoring the Moment,
# BFI-2 Aesthetic Sensitivity and Brief MAIA-2 Noticing are accounted for together) and its
# semipartial correlations (e.g. SPSQ-SF Sensory Discomfort -.19, past-week pause days .21)
# were estimated with agreement removed from the scale only. The reviewers asked whether
# they hold when agreement is modelled across the battery, and for the recommended SFS-7.
#
# Method.
#   1. The 8: 20 already re-estimated 18's model with battery-wide A (20's part d: 18's
#      regression of S on the four neighbours, S's residual variance 1; 18's targets each in
#      a model of its own; the practice-group MIMIC). Its values are taken from
#      20_d_regression.csv, 20_d_residual_correlations.csv and 20_d_practice.csv and set
#      beside 18's registered values (18_regression.csv, 18_residual_correlations.csv,
#      18_practice.csv). Nothing of the 8 is refitted except the two base models, as a check
#      that this script's code reproduces 18's R (registered) and 20's R (battery A).
#   2. The 7 (the 8 without U4, sf2b_07, as 15, 25, 30, 35): 20's part d rerun as written
#      (20's spec18, core18, build_model, run_spec, chain_of and run_chains, taken from 20;
#      18's TARGETS, pl and vexp_expr), with the 7 in place of the 8, in two forms:
#      battery A (20's: A on every item of every multi-item instrument in the model, raw
#      direction, equal loadings within an instrument, variance 1, uncorrelated with every
#      content factor, A ~ 0*grp in the MIMIC; 20's fallback chain full -> A on instruments
#      with reversed items -> registered) and the registered form (A on the 7 alone: 18's
#      registered agreement factor, reparameterized as in 20), so the 7's two columns are
#      like-for-like. 18's restart rule (refit from the base model's estimates) and 18's
#      block fallback (each factor of an unusable block alone) as 20 applies them.
#   3. Reported: R^2, R, the standardized weights and the total correlations with the
#      neighbours; each target's semipartial correlation (res_T, Wald CI and p) and the
#      scale's total r with it in the same model (tot_T); the practice-group residual d.
#      No multiplicity correction, as in 18 and 20.
#
# Settings as registered (Section 5): ordinal items, WLSMV, theta, missing = "pairwise",
# conditional.x = FALSE. CHOICES below are written to the JSON. Writes aggregates only:
#   output/real/37_residual_correlations.csv, 37_regression.csv, 37_practice.csv,
#   37_fit.csv, 37_exploratory_residual4_battery.json
# Run from the repo root:  SF2B_MODE=real Rscript study2b/analysis/37_exploratory_residual4_battery.R

# Set Up ---------
## Load libraries ---------
packages <- c("jsonlite", "data.table", "lavaan", "psych")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
for (thispack in packages) {
  library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE)
}

## Settings: 04's data, nothing fitted (as 18, 20) ---------
source("study2b/analysis/config.R")
source("study2b/analysis/sf2b_models.R")
stopifnot(SF2B$mode == "real")
T0 <- Sys.time()
ex04 <- parse("study2b/analysis/04_validity.R", keep.source = FALSE)
first_fit <- which(vapply(ex04, function(e) grepl("^sf2b_log\\(\"fitting", deparse(e)[1]), TRUE))
stopifnot(length(first_fit) == 1)
for (i in seq_len(first_fit - 1)) eval(ex04[[i]], envir = globalenv())
stopifnot(exists("DAT"), exists("score_items"), !exists("RES"))

# Definitions taken as written from 10, 18 and 20 (top-level assignments, evaluated here).
is_def <- function(e, nm) is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name(nm))
take <- function(file, nm) {
  ex <- Filter(function(e) is_def(e, nm), as.list(parse(file.path("study2b/analysis", file), keep.source = FALSE)))
  stopifnot(length(ex) >= 1)
  eval(ex[[1]][[3]], envir = globalenv())
}
F18 <- "18_exploratory_residual4.R"; F20 <- "20_exploratory_battery_agreement.R"
improper_of <- take("10_deviation_maia.R", "improper_of")
for (nm in c("improper_list", "sem_txt", "sf2b_sem_loud", "fit_w", "groups_of", "a_on_of", "build_model", "orient_ok", "run_spec",
             "chain_of", "run_chains", "form_of", "fit_row", "chain_rows", "get_est", "INST_OF", "core18", "spec18"))
  assign(nm, take(F20, nm), envir = globalenv())
environment(sf2b_sem_loud) <- environment(sf2b_sem)
NB <- SF2B_H2
TG18 <- take(F18, "TARGETS"); NBC <- take(F18, "NBC"); PAIRS <- t(combn(seq_along(NB), 2))
pl <- take(F18, "pl"); vexp_expr <- take(F18, "vexp_expr")
stopifnot(identical(NB, c("ffmq_observing", "sbi_moment", "bfi_aesthetic", "maia_noticing")), identical(names(NBC), NB))
MAIA_BOUND <- 9

DAT$grp <- fifelse(M$practice_group == "current", 1, fifelse(M$practice_group == "never", 0, NA_real_))
DAT$separation <- M$separation
DAT$vig_self <- M$vig_self
G_DAT <- DAT[!is.na(DAT$grp), , drop = FALSE]
PQ <- mean(G_DAT$grp) * (1 - mean(G_DAT$grp))
stopifnot(sum(DAT$grp == 1, na.rm = TRUE) == 443, sum(DAT$grp == 0, na.rm = TRUE) == 164)
stopifnot(D$source[["sf2b_07"]] == "U4", "sf2b_07" %in% D$reversed)
FORMS <- list(sf8 = D$sf8, sf7 = setdiff(D$sf8, "sf2b_07"))
FORM_LABEL <- c(sf8 = "SFS-8 (the 8)", sf7 = "SFS-7 (the 8 without U4, sf2b_07)")
LABELS <- c(setNames(SF2B_PREDICTED$label, SF2B_PREDICTED$score), separation = "Vignettes: separation score", vig_self = "Vignettes: self-rating")
ORDER18 <- unlist(lapply(TG18, function(x) c(x$scores, x$single, x$cont)), use.names = FALSE)
REG_Q <- c("r2", "unexplained", "R", paste0("beta_", NBC), paste0("totnb_", NBC))
PR_Q <- c("d_residual", "d_res_in_8_sd", "d_res_in_8_total_sd", "d_8_whole", "d_8_whole_in_total_sd", "r2", "R", "g", "tot")

CHOICES <- list(
  status = "Exploratory and post hoc: specified 30 November 2026 (decision party on the simulated peer review, card EO3) after every registered analysis and 10-35 were seen. Not registered.",
  the_8 = "20 (part d) already re-estimated 18's residual with battery-wide A, so the 8's battery-A values are 20's (20_d_regression.csv, 20_d_residual_correlations.csv, 20_d_practice.csv) and its registered values 18's (18_regression.csv, 18_residual_correlations.csv, 18_practice.csv). 20_d_regression.csv carries no p values. Only the 8's two base models are refitted here, as a reproduction check.",
  the_7 = "The 8 without U4 (sf2b_07), as 15, 25, 30 and 35 (reversed statements sf2b_02 and sf2b_09). 20's part d rerun as written with the 7 in place of the 8: 18's model (S ~ the four neighbours, S's residual variance 1, Noticing on maia_02-04 only), 18's targets each in a model of its own (correlated with the neighbours and with S's disturbance), 18's practice-group MIMIC (current 1 vs never 0, cases with a group). In 20's builder the scale's A group keeps the name sf8; outputs relabel it sf7.",
  agreement_forms = "Battery A: 20's (A on every item of every multi-item instrument in the model, raw direction, equal loadings within an instrument and free between, variance 1, uncorrelated with every content factor, A ~ 0*grp in the MIMIC), with 20's fallback chain full -> A on the instruments with reversed items only -> registered. Registered: A on the 7 alone (equal loadings, variance 1: the registered agreement factor with loadings 1 and free variance, reparameterized, as 20 refits 18's registered models); no fallback chain.",
  restart_and_fallback = "18's rule as 20 applies it: a target or MIMIC model that does not converge or is improper is refitted once from the converged base model of the same form; a multi-factor target unusable in every form is refitted with each factor alone.",
  usable = "20's rule: converged, every factor oriented as keyed, proper by 10's improper_of() (single-indicator and phantom loadings excepted), parameter covariance matrix with no eigenvalue below -1e-6, every free A loading with a finite SE, A identified by reversed items. Every MIMIC draws lavaan's vcov warning of an eigenvalue near machine zero from the observed covariate under conditional.x = FALSE (12, 18, 20): recorded, not a failure.",
  multiplicity = "None, as in 18 and 20: the semipartials are descriptive.")

## Form switching: 20's functions read I8 and ALL_REV, and run_chains reads PAR ---------
use_form <- function(items) {
  assign("I8", items, envir = globalenv())
  assign("ALL_REV", c(intersect(items, D$reversed), unlist(lapply(D$validity, `[[`, "reverse"))), envir = globalenv())
  assign("PAR", list(DAT = DAT, G_DAT = G_DAT, D = D, score_items = score_items, I8 = items, NB = NB, INST_OF = INST_OF, ALL_REV = ALL_REV,
                     MAIA_BOUND = MAIA_BOUND, groups_of = groups_of, a_on_of = a_on_of, build_model = build_model, orient_ok = orient_ok,
                     run_spec = run_spec, fit_w = fit_w, sf2b_sem_loud = sf2b_sem_loud, improper_of = improper_of, improper_list = improper_list),
         envir = globalenv())
}
relabel <- function(x, fm) if (fm == "sf7") gsub("the 8", "the 7", gsub("\\bsf8\\b", "sf7", x, perl = TRUE), fixed = TRUE) else x

# 20's part d for the scale now in I8, in one agreement form, with 18's block fallback.
run_d <- function(a_mode, label) {
  specs <- c(list(spec18(NULL, a_mode)), lapply(names(TG18), function(n) spec18(n, a_mode)), list(spec18(mimic = TRUE, a_mode = a_mode)))
  chains <- if (a_mode == "full") lapply(specs, chain_of) else lapply(specs, list)
  CH <- run_chains(chains, label)
  fb <- character()
  for (i in seq_along(specs)) { sp <- specs[[i]]
    if (!is.null(TG18[[sp$name]]) && length(TG18[[sp$name]]$scores) > 1 && is.null(CH[[i]]$used)) fb <- c(fb, sp$name) }
  if (length(fb)) {
    fs <- unlist(lapply(fb, function(n) lapply(TG18[[n]]$scores, function(s) { x <- spec18(paste0(n, ": ", s), a_mode, tg = list(scores = s)); x$fallback_of <- n; x })), recursive = FALSE)
    CH <- c(CH, run_chains(if (a_mode == "full") lapply(fs, chain_of) else lapply(fs, list), paste(label, "block fallback"))); specs <- c(specs, fs)
  }
  list(specs = specs, CH = CH, block_fallback = fb)
}
used_of <- function(R, name) { i <- which(vapply(R$specs, function(s) identical(s$name, name), TRUE)); if (length(i)) R$CH[[i[1]]]$used else NULL }
target_used <- function(R, t) {   # the block model if usable, else its single-factor fallback (20's d_target_used)
  for (i in seq_along(R$specs)) { s <- R$specs[[i]]; if (s$name %in% c("base", "practice group")) next
    u <- R$CH[[i]]$used; if (is.null(u)) next
    e <- get_est(u, paste0("res_", t)); if (!is.null(e) && nrow(e)) return(u) }
  NULL }
q_rows <- function(u, qs) rbindlist(lapply(qs, function(q) { e <- get_est(u, q); ok <- !is.null(e) && nrow(e)
  data.table(quantity = q, est = if (ok) e$est[1] else NA_real_, lower = if (ok) e$ci.lower[1] else NA_real_, upper = if (ok) e$ci.upper[1] else NA_real_,
             p = if (ok) e$pvalue[1] else NA_real_) }))
res_rows <- function(R, fm) rbindlist(lapply(ORDER18, function(t) { u <- target_used(R, t)
  e <- get_est(u, paste0("res_", t)); tt <- get_est(u, paste0("tot_", t)); ok <- !is.null(e) && nrow(e)
  data.table(score = t, r_total = if (!is.null(tt) && nrow(tt)) tt$est[1] else NA_real_, residual_r = if (ok) e$est[1] else NA_real_,
             lower = if (ok) e$ci.lower[1] else NA_real_, upper = if (ok) e$ci.upper[1] else NA_real_, p = if (ok) e$pvalue[1] else NA_real_,
             form_used = relabel(form_of(u), fm), model = if (!is.null(u)) u$spec$name else "",
             a_on = if (!is.null(u)) relabel(paste(u$a_on, collapse = " "), fm) else "", chain_step = if (!is.null(u)) u$step else NA_integer_,
             restarted = if (!is.null(u)) u$restarted else NA) }))

## The 8: reproduction check of the two base models ---------
use_form(FORMS$sf8)
sf2b_log("37 the 8: base models (check)")
CHK8 <- sf2b_par_lapply(list(spec18(NULL, "registered"), spec18(NULL, "full")), run_spec, data = PAR)
REG18 <- fread(sf2b_out("18_regression.csv")); D20 <- fread(sf2b_out("20_d_regression.csv"))
CHECKS <- list(R_8_registered_here = get_est(CHK8[[1]], "R")$est, R_8_registered_18 = REG18[variant == "registered" & quantity == "R", est],
               R_8_battery_A_here = get_est(CHK8[[2]], "R")$est, R_8_battery_A_20 = D20[quantity == "R", est_battery_A],
               base_8_battery_A_usable = CHK8[[2]]$usable, base_8_battery_A_a_on = paste(CHK8[[2]]$a_on, collapse = " "))

## The 7: 20's part d, battery A and registered ---------
use_form(FORMS$sf7)
t7 <- Sys.time()
R7 <- list(full = run_d("full", "37 the 7, battery A"), registered = run_d("registered", "37 the 7, registered"))
secs7 <- as.numeric(difftime(Sys.time(), t7, units = "secs"))

## Assemble ---------
R18 <- fread(sf2b_out("18_residual_correlations.csv")); RC20 <- fread(sf2b_out("20_d_residual_correlations.csv"))
PR18 <- fread(sf2b_out("18_practice.csv"))[analysis == "practice group" & variant == "registered"]; PR20 <- fread(sf2b_out("20_d_practice.csv"))
# Residual correlations.
RC8 <- merge(R18[, .(score, r_total_registered = r_total, residual_r_registered = residual_r, lower_registered = lower, upper_registered = upper, p_registered = p)],
             RC20[, .(score, r_total_battery_A, residual_r_battery_A, lower_battery_A = lower, upper_battery_A = upper, p_battery_A = p,
                      form_used_battery_A = form_used, model_battery_A = model, a_on_battery_A = a_on)], by = "score", all = TRUE)
RC8[, `:=`(form = "sf8", source = "registered: 18_residual_correlations.csv; battery A: 20_d_residual_correlations.csv")]
r7r <- res_rows(R7$registered, "sf7"); r7a <- res_rows(R7$full, "sf7")
RC7 <- merge(r7r[, .(score, r_total_registered = r_total, residual_r_registered = residual_r, lower_registered = lower, upper_registered = upper, p_registered = p,
                     form_used_registered = form_used, model_registered = model)],
             r7a[, .(score, r_total_battery_A = r_total, residual_r_battery_A = residual_r, lower_battery_A = lower, upper_battery_A = upper, p_battery_A = p,
                     form_used_battery_A = form_used, model_battery_A = model, a_on_battery_A = a_on, chain_step_battery_A = chain_step,
                     restarted_battery_A = restarted)], by = "score", all = TRUE)
RC7[, `:=`(form = "sf7", source = "this script (20's part d with the 7)")]
RC <- rbind(RC8, RC7, fill = TRUE)
RC[, `:=`(label = LABELS[score], change = residual_r_battery_A - residual_r_registered,
          ci_excl0_registered = lower_registered > 0 | upper_registered < 0, ci_excl0_battery_A = lower_battery_A > 0 | upper_battery_A < 0)]
RC <- RC[order(match(form, names(FORMS)), match(score, ORDER18))]
setcolorder(RC, c("form", "score", "label"))
# Regression.
RG8 <- merge(REG18[variant == "registered" & quantity %in% REG_Q, .(quantity, est_registered = est, lower_registered = lower, upper_registered = upper, p_registered = p)],
             D20[, .(quantity, est_battery_A, lower_battery_A = lower, upper_battery_A = upper)], by = "quantity", all.y = TRUE)
RG8[, `:=`(form = "sf8", form_used_battery_A = fread(sf2b_out("20_fallbacks.csv"))[part == "d" & model == "base", form_used][1],
           source = "registered: 18_regression.csv; battery A: 20_d_regression.csv (no p)")]
u7r <- used_of(R7$registered, "base"); u7a <- used_of(R7$full, "base")
RG7 <- merge(q_rows(u7r, REG_Q)[, .(quantity, est_registered = est, lower_registered = lower, upper_registered = upper, p_registered = p)],
             q_rows(u7a, REG_Q)[, .(quantity, est_battery_A = est, lower_battery_A = lower, upper_battery_A = upper, p_battery_A = p)], by = "quantity")
RG7[, `:=`(form = "sf7", form_used_battery_A = relabel(form_of(u7a), "sf7"), source = "this script (20's part d with the 7)")]
RG <- rbind(RG8, RG7, fill = TRUE)[order(match(form, names(FORMS)), match(quantity, REG_Q))]
setcolorder(RG, c("form", "quantity"))
# Practice group.
PG8 <- merge(PR18[quantity %in% PR_Q, .(quantity, est_registered = est, lower_registered = lower, upper_registered = upper, p_registered = p)],
             PR20[, .(quantity, n, est_battery_A, lower_battery_A = lower, upper_battery_A = upper, p_battery_A = p, form_used_battery_A = form_used)], by = "quantity", all.y = TRUE)
PG8[, `:=`(form = "sf8", source = "registered: 18_practice.csv; battery A: 20_d_practice.csv")]
m7r <- used_of(R7$registered, "practice group"); m7a <- used_of(R7$full, "practice group")
PG7 <- merge(q_rows(m7r, PR_Q)[, .(quantity, est_registered = est, lower_registered = lower, upper_registered = upper, p_registered = p)],
             q_rows(m7a, PR_Q)[, .(quantity, est_battery_A = est, lower_battery_A = lower, upper_battery_A = upper, p_battery_A = p)], by = "quantity")
PG7[, `:=`(form = "sf7", n = nrow(G_DAT), form_used_battery_A = relabel(form_of(m7a), "sf7"), source = "this script (20's part d with the 7)")]
PG <- rbind(PG8, PG7, fill = TRUE)[order(match(form, names(FORMS)), match(quantity, PR_Q))]
setcolorder(PG, c("form", "quantity", "n"))
# Fit log and flags.
mname <- function(r) paste(r$spec$part, r$spec$name)
FIT <- rbind(cbind(form = "sf7", chain_rows(R7$full$CH, "battery A", mname)), cbind(form = "sf7", chain_rows(R7$registered$CH, "registered", mname)),
             cbind(form = "sf8", rbindlist(lapply(CHK8, function(r) fit_row(r, "check (base model)", mname(r)))), fill = TRUE), fill = TRUE)
FIT[form == "sf7", a_on := relabel(a_on, "sf7")]
flags_of <- function(R) list(
  fell_back = rbindlist(lapply(seq_along(R$CH), function(i) { u <- R$CH[[i]]$used
    if (!is.null(u) && u$step == 1 && !isTRUE(u$restarted)) return(NULL)
    data.table(model = R$specs[[i]]$name, step_used = if (is.null(u)) NA_integer_ else u$step, form_used = relabel(form_of(u), "sf7"),
               restarted = if (is.null(u)) NA else u$restarted) })),
  block_fallback = I(R$block_fallback))
FLAGS <- list(sf7_battery_A = flags_of(R7$full), sf7_registered = flags_of(R7$registered),
              sf8_battery_A_20 = RC20[form_used != "full", .(score, form_used)],
              attempts_not_usable = FIT[usable == FALSE, .(form, part, model, chain_step, a_mode, error, improper)])

summ <- function(fm) { X <- RC[form == fm]; G <- RG[form == fm]; P <- PG[form == fm]
  list(form = FORM_LABEL[[fm]], R_registered = G[quantity == "R", est_registered], R_battery_A = G[quantity == "R", est_battery_A],
       r2_battery_A = G[quantity == "r2", est_battery_A],
       semipartials_ci_excl0_registered = I(X[ci_excl0_registered == TRUE, score]), semipartials_ci_excl0_battery_A = I(X[ci_excl0_battery_A == TRUE, score]),
       spsq_sd = X[score == "spsq_sd", .(residual_r_registered, residual_r_battery_A, lower_battery_A, upper_battery_A, p_battery_A)],
       crit_pause_days = X[score == "crit_pause_days", .(residual_r_registered, residual_r_battery_A, lower_battery_A, upper_battery_A, p_battery_A)],
       practice_d_residual = P[quantity == "d_residual", .(est_registered, est_battery_A, lower_battery_A, upper_battery_A, p_battery_A)]) }

## Write ---------
num <- function(DT, k = 3) { cols <- names(DT)[vapply(DT, is.numeric, TRUE) & !grepl("^p($|_)", names(DT))]
  DT[, (cols) := lapply(.SD, function(x) round(x, k)), .SDcols = cols]
  pc <- names(DT)[grepl("^p($|_)", names(DT)) & vapply(DT, is.numeric, TRUE)]; if (length(pc)) DT[, (pc) := lapply(.SD, signif, 3), .SDcols = pc]; DT }
fwrite(num(copy(RC)), sf2b_out("37_residual_correlations.csv"))
fwrite(num(copy(RG)), sf2b_out("37_regression.csv"))
fwrite(num(copy(PG)), sf2b_out("37_practice.csv"))
fwrite(FIT, sf2b_out("37_fit.csv"))
write_json(list(
  analysis = "37: 18's residual of the scale after its four H2 neighbours, with 20's battery-wide agreement factor, for the SFS-8 (20's part d, extracted) and the SFS-7 (20's part d rerun). EXPLORATORY, NOT REGISTERED (osf.io/d4a5u does not include it); specified 30 November 2026 (decision party on the simulated peer review, card EO3) after every registered analysis and 10-35 were seen.",
  mode = SF2B$mode, tag = SF2B$tag, written = format(Sys.time(), "%Y-%m-%d %H:%M"),
  software = list(R = R.version.string, lavaan = as.character(packageVersion("lavaan"))),
  n = nrow(DAT), n_practice = nrow(G_DAT), choices = CHOICES, checks = CHECKS,
  summary = lapply(setNames(names(FORMS), names(FORMS)), summ), flags = FLAGS,
  regression = num(copy(RG)), residual_correlations = num(copy(RC)), practice_group = num(copy(PG)),
  minutes = round(as.numeric(difftime(Sys.time(), T0, units = "mins")), 1), seconds_the_7 = round(secs7), cores = SF2B$cores),
  sf2b_out("37_exploratory_residual4_battery.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null")
print(num(copy(RG))[, .(form, quantity, est_registered, est_battery_A, lower_battery_A, upper_battery_A)], nrows = 100)
print(num(copy(RC))[, .(form, score, residual_r_registered, residual_r_battery_A, lower_battery_A, upper_battery_A, p_battery_A, form_used_battery_A)], nrows = 100)
print(num(copy(PG))[, .(form, quantity, est_registered, est_battery_A, lower_battery_A, upper_battery_A)])
print(CHECKS); print(FLAGS[c("sf7_battery_A", "sf7_registered", "sf8_battery_A_20")])
sf2b_log("37 done in ", round(as.numeric(difftime(Sys.time(), T0, units = "mins")), 1), " min")
