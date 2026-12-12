# x06: the SFS-7 rerun of the retest's R4 (motive) and R5a (format equivalence), which
#      had been run only on the SFS-8. NOT REGISTERED. Exploratory, specified 12 December
#      2026 (Duality of Science review of the manuscript, v3nf; Norm's request), after
#      every registered result had been seen.
#
# The registered code of 05 and 06 with the form swapped and nothing else changed; the
# SFS-8 is rerun beside it in the same code as a reproduction check against
# 05_r4_decision.json and 06_r5_decision.json. The SFS-7 is the 8 without U4 (SFR$u4),
# scored when at least 6 of 7 are answered (01_prepare: sf7_t1, sf7_t2).
#
#   R5a  lm(T2 observed form ~ arm + T1 observed form); arm coefficient over the T1 SD;
#        equivalence when the 90% CI lies within +/-0.20 (sfr_tost, unchanged).
#   R4a  r(C9 unreversed, x) - r(S, x) > 0 for ASI-3 Physical Concerns and SPSQ-SF
#        Sensory Discomfort (T1), S the form's factor at T2.
#   R4b  keyed loading of C10 > .40 and keyed C10 - keyed C9 > 0, in the form's H1 model
#        plus C9 and C10 (T2).
#   R4c  C9 unreversed on S (T2) and FFMQ Observing (T1): Observing coefficient's CI above 0.
#
# Run from the repo root: SFR_MODE=real Rscript study2b/retest/analysis/x06_sfs7_rerun.R
# Writes output/<mode>/x06_sfs7_rerun.json: aggregates only.

packages <- c("jsonlite", "data.table", "lavaan", "psych", "MASS")
for (p in packages) library(p, character.only = TRUE, quietly = TRUE, verbose = FALSE)

source("study2b/retest/analysis/config.R")
P <- readRDS(sfr_derived("prepared")); D <- P$defs; SC <- P$scores
T0 <- Sys.time()
stopifnot(SFR$u4 %in% D$sf8, all(c("sf7_t1", "sf7_t2") %in% names(SC)))
FORM_ITEMS <- list(sf7 = setdiff(D$sf8, SFR$u4), sf8 = D$sf8)
C9 <- SFR$c9; C10 <- SFR$c10
score_items <- sf2b_score_items(D)
DAT <- as.data.frame(cbind(P$scale_t2, P$cand))
for (k in names(P$val_t1)) if (k != "past_week") DAT <- cbind(DAT, P$val_t1[[k]])
rownames(DAT) <- NULL
pe_row <- function(f, lab) { pe <- parameterEstimates(f); x <- pe[pe$label == lab, ]
  if (!nrow(x)) return(list(est = NA_real_, se = NA_real_, lower = NA_real_, upper = NA_real_, p = NA_real_))
  list(est = x$est[1], se = x$se[1], lower = x$ci.lower[1], upper = x$ci.upper[1], p = x$pvalue[1]) }
fit_or_note <- function(syn, ord) { f <- sf2b_try(sf2b_sem(syn, DAT, ordered = ord)); if (sf2b_failed(f)) sfr_log("FAILED: ", sf2b_msg(f)); f }

r4 <- function(I) {
  # R4a
  r4a_one <- function(x) {
    syn <- c(sf2b_scale_syntax(I), sfr_single_syntax(C9, "L9", ri = TRUE), "S ~~ L9",
             sf2b_validity_syntax(x, D), paste0("L9 ~~ c_", x, "*", x), sprintf("d_%s := c_%s - r_%s", x, x, x))
    f <- fit_or_note(syn, unique(c(I, C9, score_items[[x]])))
    if (sf2b_failed(f)) return(list(converged = FALSE, error = sf2b_msg(f)))
    list(converged = TRUE, orientation_bad = sf2b_orientation(f, I, x, D), r_c9 = pe_row(f, paste0("c_", x)),
         r_S = pe_row(f, paste0("r_", x)), difference = pe_row(f, paste0("d_", x)), fit = sf2b_fit_stats(f))
  }
  A4 <- lapply(c(asi_pc = "asi_pc", spsq_sd = "spsq_sd"), r4a_one)
  a_holds <- all(vapply(A4, function(r) isTRUE(r$converged) && length(r$orientation_bad) == 0 && isTRUE(r$difference$lower > 0), TRUE))
  # R4b
  items_b <- c(I, C9, C10)
  syn_b <- c(sfr_scale_syntax_lab(items_b), sfr_std_def(paste0("l_", C9)), sfr_std_def(paste0("l_", C10)),
             sprintf("keyed_c9 := -std_l_%s", C9), sprintf("keyed_c10 := std_l_%s", C10), "d_keyed := keyed_c10 - keyed_c9")
  fb <- fit_or_note(syn_b, items_b)
  B4 <- if (sf2b_failed(fb)) list(converged = FALSE, error = sf2b_msg(fb)) else
    list(converged = TRUE, orientation_bad = if (sum(lavInspect(fb, "std")$lambda[I, "S"] * ifelse(I %in% D$reversed, -1, 1)) <= 0) "S" else character(),
         keyed_c10 = pe_row(fb, "keyed_c10"), keyed_c9 = pe_row(fb, "keyed_c9"), difference = pe_row(fb, "d_keyed"), fit = sf2b_fit_stats(fb))
  b_holds <- isTRUE(B4$converged) && length(B4$orientation_bad) == 0 && isTRUE(B4$keyed_c10$lower > SFR$r4b_loading) && isTRUE(B4$difference$lower > 0)
  # R4c
  syn_c <- c(sf2b_scale_syntax(I), paste0("RI =~ 1*", C9), sf2b_validity_syntax("ffmq_observing", D),
             sprintf("%s ~ bS*S + bO*ffmq_observing", C9))
  fc <- fit_or_note(syn_c, unique(c(I, C9, score_items[["ffmq_observing"]])))
  C4 <- if (sf2b_failed(fc)) list(converged = FALSE, error = sf2b_msg(fc)) else {
    ss <- standardizedSolution(fc); std <- function(rhs) { x <- ss[ss$lhs == C9 & ss$op == "~" & ss$rhs == rhs, ]
      list(est = x$est.std, lower = x$ci.lower, upper = x$ci.upper) }
    list(converged = TRUE, orientation_bad = sf2b_orientation(fc, I, "ffmq_observing", D),
         b_observing = pe_row(fc, "bO"), b_S = pe_row(fc, "bS"), std_observing = std("ffmq_observing"), std_S = std("S"),
         r_S_observing = pe_row(fc, "r_ffmq_observing"), fit = sf2b_fit_stats(fc))
  }
  c_holds <- isTRUE(C4$converged) && length(C4$orientation_bad) == 0 && isTRUE(C4$b_observing$lower > 0)
  list(R4a = c(list(holds = a_holds), A4), R4b = c(list(holds = b_holds), B4), R4c = c(list(holds = c_holds), C4))
}

r5a <- function(form) { x <- sfr_tost(SC[[paste0(form, "_t2")]], SC$arm01, SC[[paste0(form, "_t1")]])
  c(x[setdiff(names(x), "equivalent")], list(holds = x$equivalent)) }

out <- list(label = "exploratory, specified 12 December 2026; not registered",
            sf7 = list(R5a = r5a("sf7"), R4 = r4(FORM_ITEMS$sf7)),
            sf8_reproduction = list(R5a = r5a("sf8"), R4 = r4(FORM_ITEMS$sf8)),
            minutes = round(as.numeric(difftime(Sys.time(), T0, units = "mins")), 2))
write_json(out, sfr_out("x06_sfs7_rerun.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null")
f3 <- function(x) sprintf("%.3f [%.3f, %.3f]", x$est, x$lower, x$upper)
s7 <- out$sf7
sfr_log(sprintf("R5a SFS-7: d %.3f, 90%% CI [%.3f, %.3f] -> %s", s7$R5a$d, s7$R5a$ci90[1], s7$R5a$ci90[2], if (s7$R5a$holds) "equivalent" else "not shown equivalent"))
for (x in c("asi_pc", "spsq_sd")) if (isTRUE(s7$R4$R4a[[x]]$converged)) sfr_log("R4a SFS-7 ", x, ": d ", f3(s7$R4$R4a[[x]]$difference))
if (isTRUE(s7$R4$R4b$converged)) sfr_log("R4b SFS-7: C10 ", f3(s7$R4$R4b$keyed_c10), " -> ", s7$R4$R4b$holds)
if (isTRUE(s7$R4$R4c$converged)) sfr_log("R4c SFS-7: b(Observing) ", f3(s7$R4$R4c$b_observing), " -> ", s7$R4$R4c$holds)
