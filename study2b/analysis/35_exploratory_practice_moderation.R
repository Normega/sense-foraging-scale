# 35: does contemplative practice moderate what FFMQ Observing and the 7 relate to?
# EXPLORATORY, NOT REGISTERED.
#
# Not part of the filed registration (osf.io/d4a5u). Specified on 29 November 2026, after
# every registered analysis, 10-34 and the retest (osf.io/cjgv8) had been seen, from Norm's
# question: FFMQ Observing's links with vigilance and distress have been reported mostly in
# people without meditation experience (it relates to other mindfulness facets, and away
# from symptoms, mainly in meditators). If the 7 measures noticing with interest rather
# than vigilant monitoring, its correlations should depend less on practice than
# Observing's. Prediction (Norm's, written before this was run): on the vigilance and
# distress criteria, Observing's correlations change more with practice than the 7's.
#
# The 7 = the registered 8 without U4 (sf2b_07), scored as 01 scores the 8 (mean after
# reverse-scoring, at least 6 of 7 answered). Observing and every criterion as 01 scored
# them (A$scores). Observed scores, Pearson r, all 720 analysable participants with the
# variables (pairwise).
#
# Practice (the background items 01 reads; 07 and 16 use the same codes):
#   freq      the registered 0-4 frequency code (H5b; 0 = no regular practice or none in
#             the past three months ... 4 = daily or near-daily): the moderator.
#   group     never (no regular practice) / past or occasional / current (1-2 a week or
#             more), and dedicated (current at 3-5 a week or more, with years and
#             training as 01 defines it), within-group r.
# "Practice" on the background item is any regular practice "such as meditation, yoga,
# prayer or spending time in nature", so it is broader than meditation.
#
# For each scale X (the 7; Observing) and criterion Y:
#   1  within-group r with Fisher 95% CIs;
#   2  moderation: lm(zY ~ zX * freq), zX and zY standardized in the whole sample; the
#      interaction b = the change in the standardized slope per frequency level;
#   3  the difference in moderation, b_int(Observing) - b_int(the 7), and the difference
#      in (r_current - r_never) between the two scales: a paired bootstrap of people
#      (2,000 resamples, seed 20261131), percentile 95% CI, and a two-sided bootstrap p
#      (Holm over the criteria within each family).
# Families: vigilance and distress (the prediction) and, for contrast, positive criteria.
#
# Writes output/<tag>/35_*.csv and 35_exploratory_practice_moderation.json (aggregates only).
# Run from the repo root:  SF2B_MODE=real Rscript study2b/analysis/35_exploratory_practice_moderation.R

# Set Up ---------
## Load libraries ---------
packages <- c("jsonlite", "data.table")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
for (thispack in packages) {
  library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE)
}

source("study2b/analysis/config.R")
source("study2b/analysis/sf2b_models.R")
stopifnot(SF2B$mode == "real")
T0 <- Sys.time()
A <- readRDS(sf2b_derived("sf2b")); D <- A$defs; M <- as.data.table(A$meta); S <- A$scores
U4 <- "sf2b_07"
I7 <- setdiff(D$sf8, U4)
stopifnot(length(I7) == 7)

FAMILIES <- list(
  vigilance_distress = c(asi_pc = "ASI-3 Physical Concerns", spsq_sd = "SPSQ-SF Sensory Discomfort",
                         pss4 = "PSS-4", phq4_total = "PHQ-4",
                         maia_notworrying = "Brief MAIA-2 Not-Worrying", maia_notdistracting = "Brief MAIA-2 Not-Distracting",
                         ffmq_nonjudging = "FFMQ Nonjudging", ffmq_nonreactivity = "FFMQ Nonreactivity"),
  positive = c(sbi_moment = "SBI Savoring the Moment", bfi_aesthetic = "BFI-2 Aesthetic Sensitivity",
               maia_noticing = "Brief MAIA-2 Noticing", lifesat = "Life satisfaction",
               ffmq_describing = "FFMQ Describing", ffmq_acting = "FFMQ Acting with awareness"))
CRIT <- unlist(lapply(FAMILIES, names), use.names = FALSE)
LAB <- unlist(unname(FAMILIES))
FAM <- rep(names(FAMILIES), lengths(FAMILIES)); names(FAM) <- CRIT

DT <- data.table(sf7 = sf2b_score(A$scale_raw, I7, D$reversed, need = 6),
                 observing = S$ffmq_observing,
                 freq = M$freq_code, group = M$practice_group, dedicated = M$dedicated)
for (y in CRIT) DT[[y]] <- S[[y]]
stopifnot(all(CRIT %in% names(DT)), nrow(DT) == nrow(M))
DT[, group4 := fifelse(dedicated %in% TRUE, "dedicated", group)]
SCALES <- c(sf7 = "the 7", observing = "FFMQ Observing")

fisher_ci <- function(r, n) { z <- atanh(r); se <- 1 / sqrt(n - 3); tanh(z + c(-1, 1) * qnorm(.975) * se) }

## 1. Within-group correlations ---------
GROUPS <- c("never", "past_or_occasional", "current", "dedicated")
WG <- rbindlist(lapply(names(SCALES), function(x) rbindlist(lapply(CRIT, function(y) rbindlist(lapply(c("all", GROUPS), function(g) {
  d <- if (g == "all") DT else if (g == "dedicated") DT[dedicated %in% TRUE] else DT[group %in% g]
  ok <- complete.cases(d[[x]], d[[y]]); n <- sum(ok)
  r <- if (n > 3) cor(d[[x]][ok], d[[y]][ok]) else NA_real_
  ci <- if (n > 3) fisher_ci(r, n) else c(NA, NA)
  data.table(scale = SCALES[[x]], criterion = y, label = LAB[match(y, CRIT)], family = FAM[[y]], group = g, n = n, r = r, lower = ci[1], upper = ci[2])
}))))))

## 2-3. Moderation and the paired bootstrap ---------
mod_b <- function(d, x, y) {
  ok <- complete.cases(d[[x]], d[[y]], d$freq); if (sum(ok) < 20) return(NA_real_)
  zx <- as.numeric(scale(d[[x]][ok])); zy <- as.numeric(scale(d[[y]][ok])); f <- d$freq[ok]
  unname(coef(lm(zy ~ zx * f))["zx:f"])
}
gap <- function(d, x, y) {
  rr <- vapply(c("current", "never"), function(g) { e <- d[group %in% g]; ok <- complete.cases(e[[x]], e[[y]])
    if (sum(ok) > 3) cor(e[[x]][ok], e[[y]][ok]) else NA_real_ }, 0)
  rr[["current"]] - rr[["never"]]
}
stat_all <- function(d) unlist(lapply(CRIT, function(y) c(
  setNames(mod_b(d, "sf7", y), paste0("b7_", y)), setNames(mod_b(d, "observing", y), paste0("bO_", y)),
  setNames(gap(d, "sf7", y), paste0("g7_", y)), setNames(gap(d, "observing", y), paste0("gO_", y)))))

PT <- stat_all(DT)
B <- 2000L
set.seed(20261131)
BT <- do.call(rbind, lapply(seq_len(B), function(b) stat_all(DT[sample.int(nrow(DT), replace = TRUE)])))
q <- function(v) unname(quantile(v[is.finite(v)], c(.025, .975)))
bp <- function(v) { v <- v[is.finite(v)]; min(1, 2 * min(mean(v <= 0), mean(v >= 0))) }

MOD <- rbindlist(lapply(CRIT, function(y) {
  b7 <- BT[, paste0("b7_", y)]; bO <- BT[, paste0("bO_", y)]; g7 <- BT[, paste0("g7_", y)]; gO <- BT[, paste0("gO_", y)]
  data.table(criterion = y, label = LAB[match(y, CRIT)], family = FAM[[y]],
             r_7 = WG[scale == "the 7" & criterion == y & group == "all"]$r,
             r_obs = WG[scale == "FFMQ Observing" & criterion == y & group == "all"]$r,
             mod_7 = PT[[paste0("b7_", y)]], mod_7_lower = q(b7)[1], mod_7_upper = q(b7)[2],
             mod_obs = PT[[paste0("bO_", y)]], mod_obs_lower = q(bO)[1], mod_obs_upper = q(bO)[2],
             mod_diff = PT[[paste0("bO_", y)]] - PT[[paste0("b7_", y)]], mod_diff_lower = q(bO - b7)[1], mod_diff_upper = q(bO - b7)[2],
             mod_diff_p = bp(bO - b7),
             gap_7 = PT[[paste0("g7_", y)]], gap_obs = PT[[paste0("gO_", y)]],
             gap_diff = PT[[paste0("gO_", y)]] - PT[[paste0("g7_", y)]], gap_diff_lower = q(gO - g7)[1], gap_diff_upper = q(gO - g7)[2],
             gap_diff_p = bp(gO - g7))
}))
MOD[, `:=`(mod_diff_p_holm = p.adjust(mod_diff_p, "holm"), gap_diff_p_holm = p.adjust(gap_diff_p, "holm")), by = family]
# A summary of "how much each scale's correlations move with practice": mean |moderation| per family
SUMM <- MOD[, .(mean_abs_mod_7 = mean(abs(mod_7)), mean_abs_mod_obs = mean(abs(mod_obs)),
                mean_abs_gap_7 = mean(abs(gap_7)), mean_abs_gap_obs = mean(abs(gap_obs))), by = family]
NS <- M[, .N, by = .(group = fifelse(dedicated %in% TRUE, "dedicated (within current)", practice_group))]

## Write ---------
num <- function(X, k = 4) { X <- copy(X); cols <- names(X)[vapply(X, is.numeric, TRUE)]; X[, (cols) := lapply(.SD, function(v) round(v, k)), .SDcols = cols]; X }
fwrite(num(WG), sf2b_out("35_within_group.csv"))
fwrite(num(MOD), sf2b_out("35_moderation.csv"))
write_json(list(analysis = "35: practice as a moderator of the 7's and FFMQ Observing's correlations. EXPLORATORY, NOT REGISTERED; specified 29 November 2026 after every registered analysis, 10-34 and the retest had been seen.",
                prediction = "On the vigilance and distress criteria, Observing's correlations change more with practice than the 7's.",
                n = nrow(DT), group_sizes = NS, resamples = B, seed = 20261131,
                summary = num(SUMM), moderation = num(MOD), within_group = num(WG)),
           sf2b_out("35_exploratory_practice_moderation.json"), auto_unbox = TRUE, digits = 4, pretty = TRUE, na = "null")
print(NS)
print(num(MOD[, .(label, family, r_7, r_obs, mod_7, mod_obs, mod_diff, mod_diff_lower, mod_diff_upper, mod_diff_p_holm,
                  gap_7, gap_obs, gap_diff, gap_diff_lower, gap_diff_upper)], 3))
print(num(SUMM, 3))
sf2b_log("35: done in ", round(as.numeric(difftime(Sys.time(), T0, units = "mins")), 1), " min")
