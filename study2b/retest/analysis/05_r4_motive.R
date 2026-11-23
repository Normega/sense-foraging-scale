# 05: R4, motive (Section 5, R4), both arms.
#
#   R4a  one model per criterion (T1 ASI-3 Physical Concerns; T1 SPSQ-SF Sensory
#        Discomfort): the H1 model of the 8 at T2 (S + RI), C9 unreversed as a
#        single-indicator factor, and the criterion's factor (Study 2b's specification).
#        d := r(C9, x) - r(S, x), a defined parameter with a delta-method 95% CI. R4a
#        holds when both lower bounds are above 0.
#   R4b  the H1 model of the 8 plus C9 and C10 (T2); keyed standardized loadings as
#        defined parameters (theta: l / sqrt(l^2 + var(RI) + 1)); d := keyed C10 - keyed
#        C9. Holds when C10's lower bound exceeds .40 and d's lower bound exceeds 0.
#   R4c  C9 unreversed regressed on S (T2) and the FFMQ Observing factor (T1) in one
#        model. Holds when the Observing coefficient's 95% CI is above 0.
# PREREG readings:
#   - C9's single-indicator factor (R4a) is Study 2b's single-item form and is also
#     loaded 1 by RI (it is an unrecoded statement), so r(C9, x) is net of agreement
#     (sfr_single_syntax). Reported beside it, not tested: the same without RI on C9.
#   - in R4b and R4c, RI loads 1 on C9 and C10 as on every unrecoded statement.
#   - R4c's Observing factor is the Observing factor of the FFMQ-15's three Observing
#     items alone (variance 1, correlated with S, orthogonal to RI); the coefficient is
#     tested on the unstandardized estimate, whose sign and CI are those of the
#     standardized one. The other FFMQ facets are not in the model.
#   - R4b's lower bound is the 95% delta-method CI of the defined standardized loading.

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
I8 <- D$sf8; C9 <- SFR$c9; C10 <- SFR$c10
score_items <- sf2b_score_items(D)
DAT <- as.data.frame(cbind(P$scale_t2, P$cand))
for (k in names(P$val_t1)) if (k != "past_week") DAT <- cbind(DAT, P$val_t1[[k]])
rownames(DAT) <- NULL
pe_row <- function(f, lab) { pe <- parameterEstimates(f); x <- pe[pe$label == lab, ]
  if (!nrow(x)) return(list(est = NA_real_, se = NA_real_, lower = NA_real_, upper = NA_real_, p = NA_real_))
  list(est = x$est[1], se = x$se[1], lower = x$ci.lower[1], upper = x$ci.upper[1], p = x$pvalue[1]) }
fit_or_note <- function(syn, ord) { f <- sf2b_try(sf2b_sem(syn, DAT, ordered = ord)); if (sf2b_failed(f)) sfr_log("FAILED: ", sf2b_msg(f)); f }

## R4a ---------
r4a_one <- function(x, ri_on_c9 = TRUE) {
  syn <- c(sf2b_scale_syntax(I8), sfr_single_syntax(C9, "L9", ri = ri_on_c9), "S ~~ L9",
           sf2b_validity_syntax(x, D), paste0("L9 ~~ c_", x, "*", x), sprintf("d_%s := c_%s - r_%s", x, x, x))
  f <- fit_or_note(syn, unique(c(I8, C9, score_items[[x]])))
  if (sf2b_failed(f)) return(list(converged = FALSE, error = sf2b_msg(f)))
  bad <- sf2b_orientation(f, I8, x, D)
  list(converged = TRUE, orientation_bad = bad, r_c9 = pe_row(f, paste0("c_", x)), r_S = pe_row(f, paste0("r_", x)),
       difference = pe_row(f, paste0("d_", x)), fit = sf2b_fit_stats(f))
}
R4A <- lapply(c(asi_pc = "asi_pc", spsq_sd = "spsq_sd"), r4a_one)
R4A_noRI <- lapply(c(asi_pc = "asi_pc", spsq_sd = "spsq_sd"), r4a_one, ri_on_c9 = FALSE)
r4a_holds <- all(vapply(R4A, function(r) isTRUE(r$converged) && length(r$orientation_bad) == 0 && isTRUE(r$difference$lower > 0), TRUE))

## R4b ---------
items_b <- c(I8, C9, C10)
syn_b <- c(sfr_scale_syntax_lab(items_b), sfr_std_def(paste0("l_", C9)), sfr_std_def(paste0("l_", C10)),
           sprintf("keyed_c9 := -std_l_%s", C9), sprintf("keyed_c10 := std_l_%s", C10), "d_keyed := keyed_c10 - keyed_c9")
fb <- fit_or_note(syn_b, items_b)
R4B <- if (sf2b_failed(fb)) list(converged = FALSE, error = sf2b_msg(fb)) else {
  ss <- standardizedSolution(fb); chk <- ss[ss$lhs == "S" & ss$op == "=~" & ss$rhs %in% c(C9, C10), ]
  k10 <- pe_row(fb, "keyed_c10"); k9 <- pe_row(fb, "keyed_c9")
  list(converged = TRUE, orientation_bad = if (sum(lavInspect(fb, "std")$lambda[I8, "S"] * ifelse(I8 %in% D$reversed, -1, 1)) <= 0) "S" else character(),
       keyed_c10 = k10, keyed_c9 = k9, difference = pe_row(fb, "d_keyed"),
       check_vs_standardizedSolution = max(abs(c(chk$est.std[chk$rhs == C10] - k10$est, -chk$est.std[chk$rhs == C9] - k9$est))),
       fit = sf2b_fit_stats(fb))
}
r4b_holds <- isTRUE(R4B$converged) && length(R4B$orientation_bad) == 0 && isTRUE(R4B$keyed_c10$lower > SFR$r4b_loading) && isTRUE(R4B$difference$lower > 0)

## R4c ---------
syn_c <- c(sf2b_scale_syntax(I8), paste0("RI =~ 1*", C9), sf2b_validity_syntax("ffmq_observing", D),
           sprintf("%s ~ bS*S + bO*ffmq_observing", C9))
fc <- fit_or_note(syn_c, unique(c(I8, C9, score_items[["ffmq_observing"]])))
R4C <- if (sf2b_failed(fc)) list(converged = FALSE, error = sf2b_msg(fc)) else {
  ss <- standardizedSolution(fc); std <- function(rhs) { x <- ss[ss$lhs == C9 & ss$op == "~" & ss$rhs == rhs, ]
    list(est = x$est.std, lower = x$ci.lower, upper = x$ci.upper) }
  list(converged = TRUE, orientation_bad = sf2b_orientation(fc, I8, "ffmq_observing", D),
       b_observing = pe_row(fc, "bO"), b_S = pe_row(fc, "bS"), std_observing = std("ffmq_observing"), std_S = std("S"),
       r_S_observing = pe_row(fc, "r_ffmq_observing"), fit = sf2b_fit_stats(fc))
}
r4c_holds <- isTRUE(R4C$converged) && length(R4C$orientation_bad) == 0 && isTRUE(R4C$b_observing$lower > 0)

dec <- list(
  R4a = list(test = "r(C9 unreversed, x) - r(S, x) > 0 for ASI-3 PC and SPSQ-SF SD (both lower bounds > 0)", holds = r4a_holds,
             models = R4A, reported_without_RI_on_C9 = R4A_noRI),
  R4b = c(list(test = "C10 keyed loading lower bound > .40 and keyed C10 - keyed C9 lower bound > 0", holds = r4b_holds), R4B),
  R4c = c(list(test = "C9 unreversed on S and FFMQ Observing (T1): Observing coefficient's 95% CI above 0", holds = r4c_holds), R4C),
  minutes = round(as.numeric(difftime(Sys.time(), T0, units = "mins")), 2))
write_json(dec, sfr_out("05_r4_decision.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null")
saveRDS(dec, sfr_derived("r4"))
f3 <- function(x) sprintf("%.3f [%.3f, %.3f]", x$est, x$lower, x$upper)
for (x in names(R4A)) if (isTRUE(R4A[[x]]$converged)) sfr_log("R4a ", x, ": r(C9) ", f3(R4A[[x]]$r_c9), ", r(S) ", f3(R4A[[x]]$r_S), ", d ", f3(R4A[[x]]$difference))
sfr_log("R4a ", if (r4a_holds) "holds" else "does not hold")
if (isTRUE(R4B$converged)) sfr_log("R4b: C10 ", f3(R4B$keyed_c10), ", C9 ", f3(R4B$keyed_c9), ", d ", f3(R4B$difference), " -> ", if (r4b_holds) "holds" else "does not hold",
                                   " (check vs standardizedSolution ", signif(R4B$check_vs_standardizedSolution, 2), ")")
if (isTRUE(R4C$converged)) sfr_log("R4c: b(Observing) ", f3(R4C$b_observing), ", std ", f3(R4C$std_observing), " -> ", if (r4c_holds) "holds" else "does not hold")
