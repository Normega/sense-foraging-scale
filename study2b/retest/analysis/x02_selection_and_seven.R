# EXPLORATORY (not registered; added 29 November 2026, after the one real-mode run).
# Two questions from Norm, after x01:
#
# A  How optimistic is C3's loading, given that it was picked from nine? And would the same
#    rule pick C3 again in another sample like this one?
#    C3 was preferred because it is the one candidate that meets every registered criterion
#    except criterion 4 (the agreement share). So the rule bootstrapped here is "R3 with
#    criterion 4 set aside": eligible = criteria 1, 2, 3, 5 and 6; choose the highest keyed
#    content loading. (For reference, also the bare rule "the highest keyed loading of
#    C1-C9", which is what the 'best of nine' caveat is about.) In each resample of people
#    the rule is applied from scratch; the chosen candidate's in-resample loading minus its
#    loading in the full sample is that resample's optimism (Harrell's optimism bootstrap,
#    evaluated on the full sample, so no small out-of-bag fits). Corrected loading =
#    apparent loading minus mean optimism. Choice frequencies say how stable the pick is.
#
# B  The 7 (the 8 without U4) as the recommended form, beside the 8 and 8-C3: Study 2b's
#    registered H1 model and rule fitted to each set, in the retest sample at the second
#    occasion (n = 296; the only occasion with C3) and, for the 8 and the 7, at the first
#    occasion. Beside them, read from files already written: Study 2b's own fits of the 8
#    and the 7 (n = 720; 2b's 15_fit.csv, 25_variance_shares.csv, 14_leave_one_out.csv),
#    the retest ICCs (02_icc.csv) and x01's latent r with Observing.
#
# SFR_MODE=real Rscript study2b/retest/analysis/x02_selection_and_seven.R
# SFR_X02_BOOT (default 1000) sets the resamples.
# Writes output/real/x02_*.csv and x02_selection_and_seven.json (aggregates only).

# Set Up ---------
## Load libraries ---------
packages <- c("jsonlite", "data.table", "lavaan", "psych")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
for (thispack in packages) {
  library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE)
}

source("study2b/retest/analysis/config.R")
stopifnot(SFR$mode == "real")
T0 <- Sys.time()
P <- readRDS(sfr_derived("prepared")); D <- P$defs
I8 <- D$sf8; I7 <- setdiff(I8, SFR$u4); C3 <- "sfr_03"
REV <- union(D$reversed, SFR$cand_reversed)
score_items <- sf2b_score_items(D)
CANDS <- SFR$cand_reversed
set_of <- function(ci) c(I7, ci)

DAT <- as.data.frame(cbind(P$scale_t2, P$cand, P$val_t1[["pss4"]], P$val_t1[["asi"]]))
rownames(DAT) <- NULL
X <- as.matrix(DAT)
HC <- P$has_cand
CPNA <- P$cand_pna

## A. The selection bootstrap ---------
r3c <- fread(sfr_out("04_r3_candidates.csv"))
full_loading <- setNames(r3c$keyed_loading, r3c$candidate)
stopifnot(all(CANDS %in% names(full_loading)))

apply_rules <- function(ix) {
  Xb <- X[ix, , drop = FALSE]; Db <- DAT[ix, , drop = FALSE]
  hcb <- HC[ix]
  rows <- lapply(CANDS, function(ci) {
    set <- set_of(ci)
    h <- sf2b_h1(Xb, set, REV)
    x <- Xb[hcb, ci]
    out <- list(candidate = ci, ok = h$converged, c1 = FALSE, loading = NA_real_, c2 = FALSE,
                c3 = mean(CPNA[ix, , drop = FALSE][hcb, ci]) <= SFR$r3_pna_max,
                c4 = { s <- mean(x[!is.na(x)] >= 5); s >= SFR$r3_top_share[1] && s <= SFR$r3_top_share[2] },
                c5 = FALSE, c6 = NA)
    if (h$converged) {
      out$c1 <- isTRUE(h$supported)
      out$loading <- h$loadings[item == ci]$keyed_content
      out$c2 <- out$loading >= SFR$r3_loading
      out$c5 <- max(abs(h$residuals[ci, setdiff(set, ci)])) <= SFR$r3_resid
    }
    out
  })
  R <- rbindlist(rows)
  # criterion 6 only where it can still matter (fail closed: a failed fit = not met)
  for (k in which(R$c1 & R$c2 & R$c3 & R$c5)) {
    ci <- R$candidate[k]; set <- set_of(ci)
    R$c6[k] <- all(vapply(c("pss4", "asi_pc"), function(m) {
      f <- sf2b_try(sf2b_sem(c(sf2b_scale_syntax(set), sf2b_validity_syntax(m, D)), Db,
                             ordered = c(set, score_items[[m]])))
      if (sf2b_failed(f)) return(FALSE)
      rr <- sf2b_try(lavResiduals(f, type = "cor.bentler")$cov)
      if (inherits(rr, "error")) return(FALSE)
      max(abs(rr[ci, score_items[[m]]])) <= SFR$r3_resid
    }, TRUE))
  }
  R[is.na(c6), c6 := FALSE]
  el <- R[c1 & c2 & c3 & c5 & c6 & !is.na(loading)]
  chosen_rule <- if (nrow(el)) el$candidate[which.max(el$loading)] else NA_character_
  ok <- R[!is.na(loading)]
  chosen_best <- if (nrow(ok)) ok$candidate[which.max(ok$loading)] else NA_character_
  list(table = R, chosen_rule = chosen_rule, chosen_best = chosen_best,
       registered_eligible = R[c1 & c2 & c3 & c4 & c5 & c6]$candidate)
}

## The rule on the full sample (must reproduce 04: C3 under the relaxed rule, C5 by loading alone)
FULL <- apply_rules(seq_len(nrow(X)))
sfr_log("x02: full sample, relaxed rule picks ", FULL$chosen_rule, "; highest loading ", FULL$chosen_best,
        "; registered-eligible: ", if (length(FULL$registered_eligible)) paste(FULL$registered_eligible, collapse = ", ") else "none")

B <- as.integer(Sys.getenv("SFR_X02_BOOT", "1000"))
set.seed(20261130)
IDX <- lapply(seq_len(B), function(b) sample.int(nrow(X), replace = TRUE))
sfr_log("x02: selection bootstrap, ", B, " resamples on ", SF2B$cores, " workers")
BT <- sfr_par_lapply(IDX, function(ix) {
  r <- sf2b_try(apply_rules(ix))
  if (inherits(r, "error")) return(list(error = conditionMessage(r)))
  list(chosen_rule = r$chosen_rule, chosen_best = r$chosen_best, registered_eligible = r$registered_eligible,
       loadings = setNames(r$table$loading, r$table$candidate),
       flags = r$table[, .(candidate, c1, c2, c3, c4, c5, c6)])
}, data = list(X = X, DAT = DAT, HC = HC, CPNA = CPNA, CANDS = CANDS, I7 = I7, REV = REV, D = D,
               score_items = score_items, set_of = set_of, apply_rules = apply_rules))
errs <- Filter(function(b) !is.null(b$error), BT)
if (length(errs)) sfr_log(length(errs), " resample(s) errored: ", errs[[1]]$error)
BT <- Filter(function(b) is.null(b$error), BT)

summ_rule <- function(which, apparent_id) {
  ch <- vapply(BT, function(b) b[[which]] %||% NA_character_, "")
  opt <- vapply(BT, function(b) { c <- b[[which]]; if (is.na(c)) NA_real_ else b$loadings[[c]] - full_loading[[c]] }, 0)
  freq <- as.data.table(table(chosen = ifelse(is.na(ch), "none", ch)))
  freq[, share := round(N / length(ch), 4)]
  list(rule = which, resamples = length(ch), none_chosen = mean(is.na(ch)),
       mean_optimism = mean(opt, na.rm = TRUE), optimism_q = unname(quantile(opt, c(.025, .5, .975), na.rm = TRUE)),
       apparent = full_loading[[apparent_id]], apparent_id = apparent_id,
       corrected = full_loading[[apparent_id]] - mean(opt, na.rm = TRUE), freq = freq)
}
S_rule <- summ_rule("chosen_rule", FULL$chosen_rule)
S_best <- summ_rule("chosen_best", FULL$chosen_best)
# C3's own loading across resamples (its sampling spread, selection aside)
c3_l <- vapply(BT, function(b) b$loadings[[C3]], 0)
reg_any <- mean(vapply(BT, function(b) length(b$registered_eligible) > 0, TRUE))
# How often each candidate meets each criterion (c6 is computed only where 1, 2, 3 and 5 hold,
# so its rate is "met all of 1, 2, 3, 5 and 6")
PASS <- rbindlist(lapply(BT, `[[`, "flags"))[, lapply(.SD, mean), by = candidate]
PASS[, label := sprintf("C%d", match(candidate, CANDS))]

## B. The 7 beside the 8 and 8-C3 ---------
fit_row <- function(label, Xm, set, occasion) {
  h <- sf2b_h1(Xm, set, REV)
  if (!h$converged) return(data.table(set = label, occasion = occasion, ok = FALSE, error = h$error))
  s <- h$stats; k <- ifelse(set %in% REV, -1, 1)
  M <- Xm[, set]; for (j in which(k < 0)) M[, j] <- 7 - M[, j]
  data.table(set = label, occasion = occasion, ok = TRUE, error = "", n = s$ntotal, n_items = length(set), n_reversed = sum(k < 0),
             chisq = s$chisq.scaled, df = s$df, cfi = s$cfi.scaled, tli = s$tli.scaled, rmsea = s$rmsea.scaled,
             rmsea_lower = s$rmsea.ci.lower.scaled, rmsea_upper = s$rmsea.ci.upper.scaled, srmr = s$srmr,
             max_residual = h$max_residual, max_residual_pair = h$max_residual_pair, closefit_p = h$closefit_p,
             h1_rule_met = h$supported, omega = h$omega,
             alpha = suppressWarnings(psych::alpha(M, warnings = FALSE))$total$raw_alpha,
             min_keyed_loading = min(h$loadings$keyed_content), min_loading_item = h$loadings[which.min(keyed_content)]$item,
             mean_keyed_loading = mean(h$loadings$keyed_content))
}
X1 <- as.matrix(P$scale_t1)
FITS <- rbindlist(list(
  fit_row("the 8", X, I8, "retest, second occasion"),
  fit_row("8-C3", X, set_of(C3), "retest, second occasion"),
  fit_row("the 7", X, I7, "retest, second occasion"),
  fit_row("the 8", X1, I8, "retest sample, first occasion"),
  fit_row("the 7", X1, I7, "retest sample, first occasion")), fill = TRUE)
LOAD <- rbindlist(lapply(list(list("the 8", I8), list("8-C3", set_of(C3)), list("the 7", I7)), function(z) {
  h <- sf2b_h1(X, z[[2]], REV); if (!h$converged) return(NULL)
  cbind(set = z[[1]], h$loadings[, .(item, keyed_content, agreement)])
}))

# Already written elsewhere (read, not refitted)
f2b <- function(f) file.path(SF2B$data_dir, "output", "real", f)
S2B_FIT <- if (file.exists(f2b("15_fit.csv"))) fread(f2b("15_fit.csv"))[set %in% c("registered", "seven")] else NULL
S2B_SHARE <- if (file.exists(f2b("25_variance_shares.csv"))) fread(f2b("25_variance_shares.csv")) else NULL
S2B_LOO <- if (file.exists(f2b("14_leave_one_out.csv"))) fread(f2b("14_leave_one_out.csv"))[dropped %in% c("none", SFR$u4)] else NULL
ICC <- fread(sfr_out("02_icc.csv"))[measure %in% c("sf8", "sf7")]
X01 <- if (file.exists(sfr_out("x01_c3_swap.json"))) read_json(sfr_out("x01_c3_swap.json"), simplifyVector = TRUE) else NULL

## Write ---------
num <- function(DT, k = 4) { DT <- copy(DT); cols <- names(DT)[vapply(DT, is.numeric, TRUE)]; DT[, (cols) := lapply(.SD, function(x) round(x, k)), .SDcols = cols]; DT }
SEL <- rbindlist(lapply(list(S_rule, S_best), function(s) data.table(
  rule = c(chosen_rule = "R3 with criterion 4 set aside (C3's rule)", chosen_best = "highest keyed loading of C1-C9")[[s$rule]],
  full_sample_pick = s$apparent_id, apparent_loading = s$apparent, mean_optimism = s$mean_optimism,
  optimism_lower = s$optimism_q[1], optimism_median = s$optimism_q[2], optimism_upper = s$optimism_q[3],
  corrected_loading = s$corrected, resamples = s$resamples, none_chosen = s$none_chosen)))
FREQ <- rbindlist(list(cbind(rule = "relaxed", S_rule$freq), cbind(rule = "highest_loading", S_best$freq)))
fwrite(num(SEL), sfr_out("x02_selection.csv"))
fwrite(FREQ, sfr_out("x02_selection_choices.csv"))
fwrite(num(PASS), sfr_out("x02_selection_pass_rates.csv"))
fwrite(num(FITS), sfr_out("x02_seven_fit.csv"))
fwrite(num(LOAD), sfr_out("x02_seven_loadings.csv"))
write_json(list(status = "EXPLORATORY (not registered)", n = nrow(X), resamples = length(BT), resample_errors = length(errs),
                full_sample = list(relaxed_rule_pick = FULL$chosen_rule, highest_loading_pick = FULL$chosen_best,
                                   registered_eligible = FULL$registered_eligible),
                selection = SEL, choices = FREQ, pass_rates = PASS,
                c3_loading_spread = list(median = median(c3_l, na.rm = TRUE), q = unname(quantile(c3_l, c(.025, .975), na.rm = TRUE))),
                share_resamples_with_a_registered_eligible_candidate = reg_any,
                fits_retest = FITS, study2b_fit = S2B_FIT, study2b_variance_shares = S2B_SHARE, study2b_leave_one_out = S2B_LOO,
                icc = ICC, x01_descriptives = X01$descriptives),
           sfr_out("x02_selection_and_seven.json"), auto_unbox = TRUE, digits = 4, pretty = TRUE, na = "null")
print(num(SEL)); print(FREQ); print(num(PASS)); print(num(FITS[, .(set, occasion, n, cfi, rmsea, srmr, max_residual, closefit_p, h1_rule_met, omega, alpha, min_keyed_loading)]))
sfr_log("x02: done in ", round(as.numeric(difftime(Sys.time(), T0, units = "mins")), 1), " min")
