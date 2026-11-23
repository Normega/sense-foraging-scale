# 02: R1, retest reliability (Section 5, R1).
#
#   test      ICC(A,1) (two-way, absolute agreement, single measurement) of the 8's
#             observed score at the two occasions, vignette arm, with its F-based 95% CI.
#             R1 holds when the lower bound is at least .70.
#   reported  the same ICC in the no-vignette arm and both arms pooled; the same for the
#             7, the 10 and FFMQ Observing; SEM = SD x sqrt(1 - ICC) and the smallest
#             detectable change 1.96 x sqrt(2) x SEM; the 8's ICC minus Observing's, with a
#             2,000-resample percentile bootstrap CI; (for R5) the arm difference in the
#             8's ICC, bootstrap CI.
# The ICC is computed from the two-way ANOVA (sfr_icc in sfr_models.R) and checked
# against irr::icc and psych::ICC on every point estimate; the run stops if they differ.
# PREREG: each ICC uses the participants with both occasions' scores for that measure
# (pairwise across measures). In a resample the two ICCs of a difference are each
# computed on that resample's complete pairs. The arm-difference bootstrap resamples
# within each arm (stratified), so both arms keep their sizes.

# Set Up ---------
## Load libraries ---------
packages <- c("jsonlite", "data.table", "lavaan", "psych", "irr", "MASS")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
for (thispack in packages) {
  library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE)
}

source("study2b/retest/analysis/config.R")
P <- readRDS(sfr_derived("prepared")); SC <- P$scores
T0 <- Sys.time()

## Point estimates ---------
SAMPLES <- list(vignettes = SC$arm == "vignettes", no_vignettes = SC$arm == "no_vignettes", pooled = rep(TRUE, nrow(SC)))
MEASURES <- c(sf8 = "the 8", sf7 = "the 7 (no U4)", sf10 = "the 10", obs = "FFMQ Observing")
ICC <- rbindlist(lapply(names(SAMPLES), function(s) rbindlist(lapply(names(MEASURES), function(m) {
  w <- SAMPLES[[s]]
  r <- sfr_icc(SC[[paste0(m, "_t1")]][w], SC[[paste0(m, "_t2")]][w])
  data.table(sample = s, measure = m, label = MEASURES[[m]], n = r$n, icc = r$icc, lower = r$lower, upper = r$upper,
             mean_t1 = r$mean_t1 %||% NA_real_, mean_t2 = r$mean_t2 %||% NA_real_, pearson = r$pearson %||% NA_real_,
             sd_pooled = r$sd_pooled %||% NA_real_, sem = r$sem %||% NA_real_, sdc = r$sdc %||% NA_real_,
             check_vs_irr_psych = r$check_irr_psych_max_abs_diff %||% NA_real_)
}))))
fwrite(ICC[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 4) else x)], sfr_out("02_icc.csv"))

## Bootstraps ---------
B <- SFR$boot
set.seed(SFR$seed_boot)
vig <- which(SAMPLES$vignettes); nov <- which(SAMPLES$no_vignettes)
d8_obs <- function(ix) sfr_icc_fast(SC$sf8_t1[ix], SC$sf8_t2[ix]) - sfr_icc_fast(SC$obs_t1[ix], SC$obs_t2[ix])
boot_vig <- vapply(seq_len(B), function(b) d8_obs(sample(vig, length(vig), TRUE)), 0)
boot_pooled <- vapply(seq_len(B), function(b) d8_obs(sample.int(nrow(SC), nrow(SC), TRUE)), 0)
boot_arm <- vapply(seq_len(B), function(b) { a <- sample(vig, length(vig), TRUE); z <- sample(nov, length(nov), TRUE)
  sfr_icc_fast(SC$sf8_t1[a], SC$sf8_t2[a]) - sfr_icc_fast(SC$sf8_t1[z], SC$sf8_t2[z]) }, 0)
fwrite(data.table(resample = seq_len(B), d8_obs_vignettes = boot_vig, d8_obs_pooled = boot_pooled, d8_arm_vig_minus_novig = boot_arm),
       sfr_out("02_icc_bootstrap.csv"))
ci <- function(x) unname(quantile(x, c(.025, .975), na.rm = TRUE))
get <- function(s, m, f = "icc") ICC[sample == s & measure == m][[f]]

## Decision ---------
r1 <- ICC[sample == "vignettes" & measure == "sf8"]
dec <- list(
  R1 = list(test = "ICC(A,1) of the 8's observed score, vignette arm; holds when the 95% lower bound >= .70",
            n = r1$n, icc = r1$icc, lower = r1$lower, upper = r1$upper, holds = isTRUE(r1$lower >= SFR$r1_lower),
            sem = r1$sem, sdc = r1$sdc, sd_pooled = r1$sd_pooled, check_vs_irr_psych = r1$check_vs_irr_psych),
  icc_table = ICC,
  difference_8_minus_observing = list(
    vignettes = list(estimate = get("vignettes", "sf8") - get("vignettes", "obs"), ci = ci(boot_vig), resamples = B, resamples_ok = sum(!is.na(boot_vig))),
    pooled = list(estimate = get("pooled", "sf8") - get("pooled", "obs"), ci = ci(boot_pooled), resamples = B, resamples_ok = sum(!is.na(boot_pooled)))),
  arm_difference_icc_8 = list(note = "reported for R5: vignette minus no-vignette arm, stratified bootstrap",
                              estimate = get("vignettes", "sf8") - get("no_vignettes", "sf8"), ci = ci(boot_arm), resamples = B),
  minutes = round(as.numeric(difftime(Sys.time(), T0, units = "mins")), 2))
write_json(dec, sfr_out("02_r1_decision.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null")
saveRDS(dec, sfr_derived("r1"))
print(ICC[, .(sample, measure, n, icc = round(icc, 3), lower = round(lower, 3), upper = round(upper, 3), sem = round(sem, 3), sdc = round(sdc, 3))])
sfr_log("R1: ICC ", round(r1$icc, 3), " [", round(r1$lower, 3), ", ", round(r1$upper, 3), "] -> ", if (dec$R1$holds) "holds" else "does not hold",
        "; 8 minus Observing ", round(dec$difference_8_minus_observing$vignettes$estimate, 3), " [",
        paste(round(dec$difference_8_minus_observing$vignettes$ci, 3), collapse = ", "), "]")
