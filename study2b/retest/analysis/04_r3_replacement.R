# 04: R3, the replacement rule for U4 (Section 5, R3; a decision rule, not a hypothesis).
#
# For each reverse-keyed candidate Ci (C1-C9), Study 2b's H1 model (sf2b_h1, unchanged)
# is fitted to the SECOND occasion's answers to the 8 with U4 (sf2b_07) replaced by Ci,
# both arms. Ci is eligible when all six hold:
#   1  Study 2b's registered H1 rule holds for that set (sf2b_h1()$supported)
#   2  Ci's keyed standardized content loading >= .40
#   3  "Prefer not to answer" on Ci <= 5%
#   4  the share answering 5 or 6 on Ci is between 15% and 85%
#   5  no residual correlation between Ci and any of the other seven exceeds .15 (absolute)
#   6  in models of the set plus T1 PSS-4, and separately plus T1 ASI-3 Physical Concerns
#      (Study 2b's validity specification), no residual correlation between Ci and an
#      item of that measure exceeds .15 (absolute)
# Choosing among the eligible, in order: the highest keyed content loading; within .02 of
# the highest, the smaller agreement loading; then the smaller absolute correlation with
# PSS-4. None eligible: no replacement is named.
# Reported for every candidate (C1-C10, and U4 itself for reference): the six criteria;
# its latent correlations with every T1 validity measure; its loading in each arm.
# Reported for the chosen one: omega, alpha, the agreement share of the observed score,
# the observed r with the registered 8, the latent r with FFMQ Observing.
#
# PREREG readings:
#   - criterion 3's denominator is everyone analysable who submitted the candidates;
#     criterion 4's is those who answered Ci (not "Prefer not to answer"); bounds inclusive.
#   - criteria 5 and 6 read the residual correlations (lavResiduals, cor.bentler) of the
#     model as fitted, before H1's freed-residual check; criterion 2 the loading of that
#     model (point estimate). A model that fails or a criterion that cannot be computed
#     counts as not met (fail closed).
#   - tie-break 2's "agreement loading" is Ci's standardized agreement (RI) loading in its
#     set's model; tie-break 3 applies only when the smallest agreement loadings are
#     themselves within .02 (an exact tie of estimates cannot happen); "the correlation
#     with PSS-4" is Ci's latent correlation with the T1 PSS-4 factor (below).
#   - a candidate's latent correlation with a T1 measure: the H1 model of the registered
#     8 (T2) plus Ci as a single-indicator factor (loading 1, residual 0, variance 1, also
#     loaded 1 by RI, so net of agreement) plus that measure's factors (Study 2b's
#     specification: a measure's subscales as correlated factors), the candidate's factor
#     correlated with S and with each validity factor. Reported raw (as answered) and
#     keyed (reverse-keyed candidates' sign flipped, so + = toward sense foraging).
#   - the agreement share of the observed score is 25's observed metric (MLR, the 1-6
#     answers as continuous, the keyed sum split into content, agreement and residual).

# Set Up ---------
## Load libraries ---------
packages <- c("jsonlite", "data.table", "lavaan", "psych", "irr", "MASS")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
for (thispack in packages) {
  library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE)
}

source("study2b/retest/analysis/config.R")
P <- readRDS(sfr_derived("prepared")); D <- P$defs
T0 <- Sys.time()
I8 <- D$sf8; I7 <- setdiff(I8, SFR$u4)
REV <- union(D$reversed, SFR$cand_reversed)
D2 <- D; D2$reversed <- REV
score_items <- sf2b_score_items(D)

DAT <- as.data.frame(cbind(P$scale_t2, P$cand))
for (k in names(P$val_t1)) if (k != "past_week") DAT <- cbind(DAT, P$val_t1[[k]])
rownames(DAT) <- NULL
X <- as.matrix(DAT)
arm <- P$meta$arm
hc <- P$has_cand

CANDS <- SFR$cand_reversed                       # eligible to replace U4
ALL <- c(SFR$candidates, SFR$u4)                 # reported: C1-C10, and U4 for reference
set_of <- function(ci) if (ci == SFR$u4) I8 else c(I7, ci)

## The models ---------
TASKS <- list()
add <- function(...) TASKS[[length(TASKS) + 1L]] <<- list(...)
for (ci in c(CANDS, SFR$u4, SFR$c10)) {
  add(kind = "h1", ci = ci)
  for (m in c("pss4", "asi_pc")) add(kind = "crit6", ci = ci, score = m)
  for (a in c("vignettes", "no_vignettes")) add(kind = "arm", ci = ci, arm = a)
}
for (ci in ALL) for (g in names(SF2B_MEASURES)) add(kind = "validity", ci = ci, group = g, scores = SF2B_MEASURES[[g]])

run_task <- function(t) {
  set <- set_of(t$ci)
  if (t$kind == "h1") {
    st <- set                                           # C10 (forward) in U4's place: reported only
    h <- sf2b_h1(X, st, REV)
    if (!h$converged) return(list(task = t, ok = FALSE, error = h$error))
    return(list(task = t, ok = TRUE, supported = h$supported, cfi = h$stats$cfi.scaled, rmsea = h$stats$rmsea.scaled,
                max_residual = h$max_residual, closefit_p = h$closefit_p, local_ok = h$local_ok, omega = h$omega,
                loadings = h$loadings, resid_ci = h$residuals[t$ci, setdiff(st, t$ci)], ri_share = h$ri_share))
  }
  if (t$kind == "arm") {
    w <- arm == t$arm
    f <- sf2b_try(sf2b_sem(sf2b_scale_syntax(set), as.data.frame(X[w, set]), ordered = set))
    if (sf2b_failed(f)) return(list(task = t, ok = FALSE, error = sf2b_msg(f)))
    l <- lavInspect(f, "std")$lambda[t$ci, "S"] * ifelse(t$ci %in% REV, -1, 1)
    return(list(task = t, ok = TRUE, keyed = l, n = sum(w)))
  }
  if (t$kind == "crit6") {
    syn <- c(sf2b_scale_syntax(set), sf2b_validity_syntax(t$score, D))
    ord <- c(set, score_items[[t$score]])
    f <- sf2b_try(sf2b_sem(syn, DAT, ordered = ord))
    if (sf2b_failed(f)) return(list(task = t, ok = FALSE, error = sf2b_msg(f)))
    bad <- sf2b_orientation(f, set, t$score, D2)
    rr <- lavResiduals(f, type = "cor.bentler")$cov
    return(list(task = t, ok = TRUE, orientation_bad = bad, resid = rr[t$ci, score_items[[t$score]]]))
  }
  # validity: the registered 8 + the candidate as a single-indicator factor + the measure
  syn <- c(sf2b_scale_syntax(I8), sfr_single_syntax(t$ci, "LC"), "S ~~ c_S*LC", sf2b_validity_syntax(t$scores, D),
           paste0("LC ~~ c_", t$scores, "*", t$scores))
  ord <- unique(c(I8, t$ci, unlist(score_items[t$scores])))
  f <- sf2b_try(sf2b_sem(syn, DAT, ordered = ord))
  if (sf2b_failed(f)) return(list(task = t, ok = FALSE, error = sf2b_msg(f)))
  bad <- sf2b_orientation(f, I8, t$scores, D)
  if (length(bad)) return(list(task = t, ok = FALSE, error = paste("factor not oriented as keyed:", paste(bad, collapse = ", "))))
  pe <- parameterEstimates(f)
  list(task = t, ok = TRUE, r = pe[grepl("^c_", pe$label), c("label", "est", "se", "ci.lower", "ci.upper", "pvalue")])
}
sfr_log("R3: fitting ", length(TASKS), " models on ", SF2B$cores, " workers")
RES <- sfr_par_lapply(TASKS, run_task, data = list(X = X, DAT = DAT, D = D, D2 = D2, REV = REV, I7 = I7, I8 = I8, arm = arm,
                                                   score_items = score_items, set_of = set_of))
failed <- Filter(function(r) !r$ok, RES)
for (r in failed) sfr_log("FAILED: ", r$task$kind, " ", r$task$ci, " ", r$task$score %||% r$task$group %||% r$task$arm %||% "", ": ", r$error)
pick <- function(kind, ci, ...) { a <- list(...)
  x <- Filter(function(r) r$task$kind == kind && r$task$ci == ci && all(vapply(names(a), function(k) identical(r$task[[k]], a[[k]]), TRUE)), RES)
  if (length(x)) x[[1]] else NULL }

## Validity correlations (every candidate) ---------
VAL <- rbindlist(lapply(Filter(function(r) r$ok && r$task$kind == "validity", RES), function(r) {
  x <- as.data.table(r$r); x[, `:=`(candidate = r$task$ci, group = r$task$group, score = sub("^c_", "", label))]
  x[, sign := ifelse(r$task$ci %in% REV, -1, 1)]
  x[, .(candidate, group, score, r_raw = est, lower_raw = ci.lower, upper_raw = ci.upper,
        r_keyed = sign * est, lower_keyed = pmin(sign * ci.lower, sign * ci.upper), upper_keyed = pmax(sign * ci.lower, sign * ci.upper), p = pvalue)]
}))
# S (the registered 8) appears in every model; keep its correlation with the candidate once (from the PSS-4 model).
VAL_S <- VAL[score == "S" & group == "pss"]
VAL <- VAL[score != "S"]
fwrite(VAL[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 4) else x)], sfr_out("04_r3_candidate_validity.csv"))

## The six criteria ---------
lab <- setNames(c(sprintf("C%d", 1:10), "U4 (registered)"), ALL)
answered_share <- function(ci) {
  x <- P$cand[hc, ci]; pna <- P$cand_pna[hc, ci]
  list(pna = mean(pna), top = mean(x[!is.na(x)] >= 5), n_cand = sum(hc), n_answered = sum(!is.na(x)))
}
crit <- rbindlist(lapply(c(CANDS, SFR$u4, SFR$c10), function(ci) {
  h <- pick("h1", ci); c6 <- lapply(c(pss4 = "pss4", asi_pc = "asi_pc"), function(m) pick("crit6", ci, score = m))
  if (ci == SFR$u4) { x <- P$scale_t2[, ci]; sh <- list(pna = NA_real_, top = mean(x[!is.na(x)] >= 5), n_cand = NA, n_answered = sum(!is.na(x))) }
  else sh <- answered_share(ci)
  L <- if (!is.null(h) && h$ok) h$loadings[item == ci] else NULL
  m6 <- vapply(c6, function(r) if (!is.null(r) && r$ok) max(abs(r$resid)) else NA_real_, 0)
  armL <- vapply(c("vignettes", "no_vignettes"), function(a) { r <- pick("arm", ci, arm = a); if (!is.null(r) && r$ok) r$keyed else NA_real_ }, 0)
  pss <- VAL[candidate == ci & score == "pss4"]
  data.table(candidate = ci, label = lab[[ci]], role = if (ci %in% CANDS) "candidate" else if (ci == SFR$c10) "C10 (forward; not eligible, reported)" else "U4 (reference)",
    h1_converged = !is.null(h) && h$ok, h1_supported = if (!is.null(h) && h$ok) h$supported else NA,
    h1_cfi = if (!is.null(h) && h$ok) h$cfi else NA_real_, h1_max_residual = if (!is.null(h) && h$ok) h$max_residual else NA_real_,
    h1_closefit_p = if (!is.null(h) && h$ok) h$closefit_p else NA_real_,
    keyed_loading = if (!is.null(L)) L$keyed_content else NA_real_, agreement_loading = if (!is.null(L)) L$agreement else NA_real_,
    pna_share = sh$pna, top_share = sh$top, n_answered = sh$n_answered,
    max_resid_with_seven = if (!is.null(h) && h$ok) max(abs(h$resid_ci)) else NA_real_,
    max_resid_pss4 = m6[["pss4"]], max_resid_asi_pc = m6[["asi_pc"]],
    loading_vignettes = armL[["vignettes"]], loading_no_vignettes = armL[["no_vignettes"]],
    r_pss4_keyed = if (nrow(pss)) pss$r_keyed else NA_real_, omega_set = if (!is.null(h) && h$ok) h$omega else NA_real_)
}))
crit[, `:=`(c1_h1_rule = h1_supported %in% TRUE,
            c2_loading = !is.na(keyed_loading) & keyed_loading >= SFR$r3_loading,
            c3_pna = !is.na(pna_share) & pna_share <= SFR$r3_pna_max,
            c4_top_share = !is.na(top_share) & top_share >= SFR$r3_top_share[1] & top_share <= SFR$r3_top_share[2],
            c5_resid_seven = !is.na(max_resid_with_seven) & max_resid_with_seven <= SFR$r3_resid,
            c6_resid_pss_asi = !is.na(max_resid_pss4) & !is.na(max_resid_asi_pc) & max_resid_pss4 <= SFR$r3_resid & max_resid_asi_pc <= SFR$r3_resid)]
crit[, eligible := candidate %in% CANDS & c1_h1_rule & c2_loading & c3_pna & c4_top_share & c5_resid_seven & c6_resid_pss_asi]
crit[, failed_criteria := vapply(seq_len(.N), function(k) { v <- unlist(.SD[k]); paste(sub("_.*", "", names(v)[!v]), collapse = " ") }, ""),
     .SDcols = c("c1_h1_rule", "c2_loading", "c3_pna", "c4_top_share", "c5_resid_seven", "c6_resid_pss_asi")]

## The choice ---------
el <- crit[eligible == TRUE]
choice <- list(eligible = el$candidate, chosen = NA_character_, step = "none eligible: no replacement is named", tie_set = character())
if (nrow(el) == 1) choice <- list(eligible = el$candidate, chosen = el$candidate, step = "the only eligible candidate", tie_set = el$candidate)
if (nrow(el) > 1) {
  top <- max(el$keyed_loading); ts <- el[keyed_loading >= top - SFR$r3_tie]
  if (nrow(ts) == 1) choice <- list(eligible = el$candidate, chosen = ts$candidate, step = "1: the highest keyed content loading", tie_set = ts$candidate)
  else {
    amin <- min(ts$agreement_loading); ts2 <- ts[agreement_loading <= amin + SFR$r3_tie]
    if (nrow(ts2) == 1) choice <- list(eligible = el$candidate, chosen = ts2$candidate, step = "2: within .02 of the highest, the smaller agreement loading", tie_set = ts$candidate)
    else { ch <- ts2[which.min(abs(r_pss4_keyed))]$candidate
      choice <- list(eligible = el$candidate, chosen = if (length(ch)) ch else NA_character_,
                     step = "3: then the smaller absolute correlation with PSS-4", tie_set = ts2$candidate) }
  }
}
sfr_log("R3: eligible ", if (length(choice$eligible)) paste(choice$eligible, collapse = ", ") else "none", "; chosen ",
        if (is.na(choice$chosen)) "none" else paste0(choice$chosen, " (", lab[[choice$chosen]], ")"), " by ", choice$step)

## The chosen one ---------
chosen_stats <- NULL
if (!is.na(choice$chosen)) {
  ci <- choice$chosen; set <- set_of(ci); k <- ifelse(set %in% REV, -1, 1)
  Xs <- P$scale_t2; Xs <- cbind(Xs[, I7], P$cand[, ci, drop = FALSE])
  rec <- Xs; for (j in seq_along(set)) if (k[j] < 0) rec[, j] <- 7 - rec[, j]
  al <- suppressWarnings(psych::alpha(rec, warnings = FALSE))$total$raw_alpha
  sc_new <- sf2b_score(Xs, set, REV, need = SFR$min_answered[["sf8"]])
  # 25's observed metric
  fo <- sf2b_try(suppressWarnings(lavaan::sem(paste(sf2b_scale_syntax(set), collapse = "\n"), data = as.data.frame(Xs[, set]),
                                               estimator = "MLR", missing = "ml")))
  if (!sf2b_failed(fo)) { e <- lavInspect(fo, "est")
    cs <- sum(k * e$lambda[set, "S"])^2; ag <- sum(k * e$lambda[set, "RI"])^2 * e$psi["RI", "RI"]; er <- as.numeric(t(k) %*% e$theta[set, set] %*% k)
  } else { cs <- ag <- er <- NA_real_; sfr_log("the chosen candidate's observed-metric model failed: ", sf2b_msg(fo)) }
  ff <- sf2b_try(sf2b_sem(c(sf2b_scale_syntax(set), sf2b_validity_syntax(SF2B_MEASURES$ffmq, D)), DAT,
                          ordered = c(set, unlist(score_items[SF2B_MEASURES$ffmq]))))
  r_obs <- if (!sf2b_failed(ff)) { pe <- parameterEstimates(ff); x <- pe[pe$label == "r_ffmq_observing", ]
    list(r = x$est, lower = x$ci.lower, upper = x$ci.upper) } else list(r = NA, lower = NA, upper = NA, error = sf2b_msg(ff))
  chosen_stats <- list(candidate = ci, label = lab[[ci]], set = set, omega = crit[candidate == ci]$omega_set, alpha = al,
                       agreement_share_observed = ag / (cs + ag + er), content_share_observed = cs / (cs + ag + er),
                       observed_r_with_registered_8 = cor(sc_new, P$scores$sf8_t2, use = "complete.obs"),
                       latent_r_with_ffmq_observing = r_obs)
}

## Write ---------
num <- function(DT, kk = 4) { cols <- names(DT)[vapply(DT, is.numeric, TRUE)]; DT[, (cols) := lapply(.SD, function(x) round(x, kk)), .SDcols = cols]; DT }
fwrite(num(copy(crit)), sfr_out("04_r3_candidates.csv"))
dec <- list(R3 = list(rule = "eligible when all six criteria hold; then highest keyed loading, within .02 the smaller agreement loading, then the smaller |r| with PSS-4",
                      eligible = choice$eligible, chosen = choice$chosen, chosen_label = if (is.na(choice$chosen)) NA else lab[[choice$chosen]],
                      decided_by = choice$step, tie_set = choice$tie_set, outcome = if (is.na(choice$chosen)) "none eligible" else "one candidate chosen"),
            candidates = num(copy(crit)), chosen = chosen_stats, candidate_r_with_registered_S = num(copy(VAL_S)),
            models = length(TASKS), models_failed = length(failed),
            failures = lapply(failed, function(r) list(kind = r$task$kind, candidate = r$task$ci, error = r$error)),
            minutes = round(as.numeric(difftime(Sys.time(), T0, units = "mins")), 2))
write_json(dec, sfr_out("04_r3_decision.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null")
resid6 <- rbindlist(lapply(Filter(function(r) r$ok && r$task$kind == "crit6", RES), function(r)
  data.table(candidate = r$task$ci, measure = r$task$score, item = names(r$resid), residual = unname(r$resid))))
fwrite(num(copy(resid6)), sfr_out("04_r3_criterion6_residuals.csv"))
saveRDS(list(decision = dec, validity = VAL, criterion6_residuals = resid6), sfr_derived("r3"))
print(num(copy(crit))[, .(label, keyed_loading, agreement_loading, pna_share, top_share, max_resid_with_seven, max_resid_pss4, max_resid_asi_pc,
                          h1_supported, eligible, failed_criteria)])
