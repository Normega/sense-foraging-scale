# 99 (simulated mode only): does the pipeline recover what 00_simulate.R planted?
# Pass or fail per check, in 99_recovery.csv; numbers beside the truth in 99_recovery.json.
#   flow  every planted exclusion, flag and repeat submission handled as registered
#   R1    the vignette arm's ICC CI covers the population ICC (.80)
#   R2    invariance holds (true by construction); the latent retest r covers rho_S
#   R3    the strong candidate (C2) chosen; the planted bad ones ineligible, each for its reason
#   R4    R4a, R4b, R4c hold (true by construction); CIs cover the population values
#   R5    R5a equivalent when the planted arm effect is 0, not equivalent (and covered)
#         when it is not; R5b holds (true by construction)
# Also: how often the residual criteria (5 and 6) would fail a truly clean candidate,
# estimated from the spread of this run's residuals on pairs that are clean by construction.

# Set Up ---------
## Load libraries ---------
packages <- c("jsonlite", "data.table", "lavaan", "psych", "irr", "MASS")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
for (thispack in packages) {
  library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE)
}

source("study2b/retest/analysis/config.R")
stopifnot(SFR$mode == "simulated")
tr <- readRDS(sfr_derived("simulation_truth")); P <- readRDS(sfr_derived("prepared")); M <- P$meta_all; pl <- tr$planted
r1 <- readRDS(sfr_derived("r1")); r2 <- readRDS(sfr_derived("r2")); r3 <- readRDS(sfr_derived("r3")); r4 <- readRDS(sfr_derived("r4")); r5 <- readRDS(sfr_derived("r5"))
chk <- list()
add <- function(check, pass, detail) chk[[length(chk) + 1L]] <<- data.table(check = check, pass = isTRUE(pass), detail = detail)
covers <- function(x, lo, hi) isTRUE(x >= lo && x <= hi)

## Flow ---------
add("sessions read", nrow(M) == pl$sessions, sprintf("%d of %d", nrow(M), pl$sessions))
add("staff tests excluded", setequal(M[excl_test == TRUE, participant], pl$tests), paste(sum(M$excl_test)))
add("Study 2b's exclusions excluded", setequal(M[excl_2b == TRUE, participant], pl$excluded_in_2b), sprintf("%d (planted %d)", sum(M$excl_2b), length(pl$excluded_in_2b)))
add("both T2 checks failed excluded", setequal(M[excl_attention == TRUE, participant], pl$both_checks_failed), paste(sum(M$excl_attention)))
add("one T2 check failed flagged and kept", all(M[participant %in% pl$one_check_failed, flag_one_check & analysable]) && sum(M$flag_one_check) == length(pl$one_check_failed),
    paste(sum(M$flag_one_check)))
out_an <- intersect(pl$interval_outside, M[excl_test == FALSE & excl_2b == FALSE & excl_attention == FALSE, participant])
add("intervals outside 14-21 flagged and kept", setequal(M[analysable == TRUE & flag_interval == TRUE, participant], out_an), sprintf("%d flagged", length(out_an)))
add("partial sessions kept (scale, no candidates)", all(M[participant %in% pl$partial, analysable & !has_candidates]), paste(length(pl$partial)))
sub <- P$submissions[slug == SFR$slug_scale]
add("flagged resubmissions dropped", sum(sub$flagged_resubmission) == length(pl$resubmission), paste(sum(sub$flagged_resubmission)))
ext <- fromJSON(sfr_path("raw", tr$raw_file), simplifyVector = FALSE)$rows
first_ok <- all(vapply(pl$reentry, function(p) {
  rs <- Filter(function(r) identical(r$participant, p) && identical(r$slug, SFR$slug_scale) && is.null(r$resubmission_of), ext)
  rs <- rs[order(vapply(rs, `[[`, "", "received_at"))]
  first <- vapply(P$defs$items, function(i) { v <- rs[[1]]$responses[[i]]; if (is.numeric(v)) v else NA_real_ }, 0)
  isTRUE(all.equal(unname(first), unname(P$scale_t2[p, P$defs$items])))
}, TRUE))
add("a later re-entry does not replace the first submission", first_ok, paste(length(pl$reentry)))

## R1 ---------
R1 <- r1$R1
add("R1: ICC CI covers the population ICC", covers(tr$population$icc8, R1$lower, R1$upper),
    sprintf("ICC %.3f [%.3f, %.3f]; population %.3f", R1$icc, R1$lower, R1$upper, tr$population$icc8))
add("R1: holds (population .80, n ~ 150: about 80% power)", R1$holds, sprintf("lower bound %.3f", R1$lower))
add("R1: own ICC matches irr and psych", isTRUE(R1$check_vs_irr_psych < 1e-8), sprintf("max |difference| %.2e", R1$check_vs_irr_psych))

## R2 ---------
lr <- r2$R2$latent_retest_r
add("R2: holds (invariant by construction)", r2$R2$holds, r2$R2$last_step_held)
add("R2: latent retest r covers rho_S", covers(tr$rho_S, lr[["lower"]], lr[["upper"]]),
    sprintf("%.3f [%.3f, %.3f]; rho_S %.3f, sample latent r %.3f", lr[["est"]], lr[["lower"]], lr[["upper"]], tr$rho_S, tr$sample_latent_retest_r_vignette))

## R3 ---------
cr <- as.data.table(r3$decision$candidates)
add("R3: the strong candidate (C2) is chosen", identical(r3$decision$R3$chosen, tr$expected$chosen),
    sprintf("chosen %s by %s", r3$decision$R3$chosen, r3$decision$R3$decided_by))
for (ci in tr$expected$ineligible) add(sprintf("R3: %s ineligible (%s)", ci, tr$expected$ineligible_why[[ci]]), !cr[candidate == ci]$eligible,
                                       sprintf("failed: %s", cr[candidate == ci]$failed_criteria))
add("R3: C6 fails criterion 3", !cr[candidate == "sfr_06"]$c3_pna, sprintf("PNA %.3f", cr[candidate == "sfr_06"]$pna_share))
add("R3: C7 fails criterion 6 on PSS-4", cr[candidate == "sfr_07"]$max_resid_pss4 > SFR$r3_resid, sprintf("max |residual| with PSS-4 %.3f", cr[candidate == "sfr_07"]$max_resid_pss4))
add("R3: C8 fails criteria 2 and 4", !cr[candidate == "sfr_08"]$c2_loading && !cr[candidate == "sfr_08"]$c4_top_share,
    sprintf("loading %.3f, share 5-6 %.3f", cr[candidate == "sfr_08"]$keyed_loading, cr[candidate == "sfr_08"]$top_share))
tc <- as.data.table(tr$candidates)
cmp <- merge(cr[candidate %in% SFR$candidates, .(candidate, keyed_loading)], tc[, .(candidate = item, truth = keyed_effective)], by = "candidate")
rmse <- sqrt(mean((cmp$keyed_loading - cmp$truth)^2))
add("R3: keyed loadings recovered (RMSE < .08)", rmse < .08, sprintf("RMSE %.3f over C1-C10", rmse))

# Residual criteria on a truly clean candidate: pairs clean by construction are every
# candidate's residuals with the seven and with PSS-4/ASI items, except C7-PSS and C9-ASI.
res6 <- r3$criterion6_residuals
clean6 <- res6[!(candidate == "sfr_07" & measure == "pss4") & !(candidate == "sfr_09" & measure == "asi_pc") & candidate != SFR$u4]
sd6 <- sd(clean6$residual)
p_pass6 <- (2 * pnorm(SFR$r3_resid / sd6) - 1)^10    # 4 PSS-4 + 6 ASI-3 residuals, each |r| <= SFR$r3_resid
p_pass5 <- (2 * pnorm(SFR$r3_resid / sd6) - 1)^7
add("R3 diagnostic: residual spread on clean pairs (reported)", TRUE,
    sprintf("SD %.3f over %d clean residuals; a clean candidate passes criterion 6 with p ~ %.2f, criterion 5 with p ~ %.2f (normal approximation, independence assumed)",
            sd6, nrow(clean6), p_pass6, p_pass5))

## R4 ---------
a <- r4$R4a$models
add("R4a: holds (by construction)", r4$R4a$holds, sprintf("ASI d %.3f [%.3f, %.3f]; SPSQ d %.3f [%.3f, %.3f]", a$asi_pc$difference$est, a$asi_pc$difference$lower,
                                                         a$asi_pc$difference$upper, a$spsq_sd$difference$est, a$spsq_sd$difference$lower, a$spsq_sd$difference$upper))
for (x in c("asi_pc", "spsq_sd")) add(sprintf("R4a: %s difference CI covers the population value", x),
                                      covers(tr$r4a$difference[[x]], a[[x]]$difference$lower, a[[x]]$difference$upper),
                                      sprintf("population %.3f (r C9 %.3f, r S %.3f)", tr$r4a$difference[[x]], tr$r4a[[x]]$r_c9, tr$r4a[[x]]$r_S))
add("R4b: holds (by construction)", r4$R4b$holds, sprintf("C10 %.3f [%.3f, %.3f] (population %.3f), C9 %.3f (population %.3f)", r4$R4b$keyed_c10$est,
                                                          r4$R4b$keyed_c10$lower, r4$R4b$keyed_c10$upper, tr$r4b$c10_keyed, r4$R4b$keyed_c9$est, tr$r4b$c9_keyed))
add("R4c: holds (by construction)", r4$R4c$holds, sprintf("b %.3f [%.3f, %.3f]; population beta (net of agreement) %.3f", r4$R4c$b_observing$est,
                                                          r4$R4c$b_observing$lower, r4$R4c$b_observing$upper, tr$r4c$beta_observing))

## R5 ---------
R5a <- r5$R5a
if (tr$arm_effect_observed_d == 0) {
  add("R5a: equivalent (arm effect 0)", R5a$holds, sprintf("d %.3f, 90%% CI [%.3f, %.3f]", R5a$d, R5a$ci90[1], R5a$ci90[2]))
} else {
  add(sprintf("R5a: NOT equivalent (planted arm effect %.2f SD)", tr$arm_effect_observed_d), !R5a$holds, sprintf("d %.3f, 90%% CI [%.3f, %.3f]", R5a$d, R5a$ci90[1], R5a$ci90[2]))
}
add("R5a: 95% CI covers the planted arm effect", covers(tr$arm_effect_observed_d, R5a$ci95[1], R5a$ci95[2]),
    sprintf("d %.3f, 95%% CI [%.3f, %.3f]; planted %.2f", R5a$d, R5a$ci95[1], R5a$ci95[2], tr$arm_effect_observed_d))
add("R5b: holds (by construction)", r5$R5b$holds, paste(tail(r5$R5b$steps$step, 1)))

out <- rbindlist(chk)
fwrite(out, sfr_out("99_recovery.csv"))
write_json(list(checks = out, truth = tr[c("rho_S", "rho_agreement", "rho_item_specific", "population", "arm_effect_observed_d", "arm_shift_latent", "r4a", "r4b", "r4c", "expected")],
                candidates_truth = tc), sfr_out("99_recovery.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null")
print(out, nrows = 100)
sfr_log(sum(out$pass), " of ", nrow(out), " checks pass")
