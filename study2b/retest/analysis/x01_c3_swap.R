# EXPLORATORY (not registered; added 29 November 2026, after the one real-mode run).
# Norm's question: does the 8 with C3 in U4's place separate better from FFMQ Observing?
#
# Same 296 people, same models; only the eighth statement changes. Three sets, each at the
# second occasion (the only occasion with C3):
#   sf8      the registered 8 (U4 = sf2b_07)
#   sf8_c3   the 7 + C3 (sfr_03) in U4's place
#   sf7      the 7 (no eighth statement), for reference
# Two models per set:
#   A  the set + Study 2b's five FFMQ-15 facets (first occasion, Study 2b's validity
#      specification): latent r with each facet. Observing here was answered two weeks
#      earlier, inside the full FFMQ-15.
#   B  the set + FFMQ Observing's three items as answered at the second occasion (one
#      factor, variance 1, orthogonal to RI): the same-occasion latent r.
# Uncertainty: a paired bootstrap (1,000 resamples of people, the same resample for every
# set) of r(sf8_c3, Observing) - r(sf8, Observing), percentile 95% CI, models A and B.
# Also: alpha, the agreement share of the observed score (Study 2b's 25 metric, MLR), the
# observed r with the registered 8, and content omega (from 04's H1 fits).
#
# SFR_MODE=real Rscript study2b/retest/analysis/x01_c3_swap.R
# Writes output/real/x01_c3_swap.csv, x01_c3_swap_bootstrap.csv, x01_c3_swap.json (aggregates).

source("study2b/retest/analysis/config.R")
stopifnot(SFR$mode == "real")
P <- readRDS(sfr_derived("prepared")); D <- P$defs
I8 <- D$sf8; I7 <- setdiff(I8, SFR$u4); C3 <- "sfr_03"
REV <- union(D$reversed, SFR$cand_reversed)
D2 <- D; D2$reversed <- REV
score_items <- sf2b_score_items(D)
SETS <- list(sf8 = I8, sf8_c3 = c(I7, C3), sf7 = I7)
FF <- SF2B_MEASURES$ffmq

O2 <- P$obs_t2; colnames(O2) <- sub("^ffmq_", "obs2_", colnames(O2))
DAT <- as.data.frame(cbind(P$scale_t2, P$cand, O2))
DAT <- cbind(DAT, P$val_t1[["ffmq15"]])
rownames(DAT) <- NULL
O2I <- colnames(O2)

syn_A <- function(set) c(sf2b_scale_syntax(set), sf2b_validity_syntax(FF, D))
syn_B <- function(set) c(sf2b_scale_syntax(set),
  paste0("OBS2 =~ NA*", O2I[1], " + ", paste0("start(.6)*", O2I, collapse = " + ")),
  "OBS2 ~~ 1*OBS2", "S ~~ r_obs2*OBS2", "RI ~~ 0*OBS2")
ord_A <- function(set) c(set, unlist(score_items[FF]))
ord_B <- function(set) c(set, O2I)

fit_r <- function(set, model, dat, fast = FALSE) {
  f <- sf2b_try(if (model == "A") sf2b_sem(syn_A(set), dat, ordered = ord_A(set), fast = fast)
                else sf2b_sem(syn_B(set), dat, ordered = ord_B(set), fast = fast))
  if (sf2b_failed(f)) return(list(ok = FALSE, error = sf2b_msg(f)))
  L <- lavInspect(f, "std")$lambda
  if (sum(L[set, "S"] * ifelse(set %in% REV, -1, 1)) <= 0) return(list(ok = FALSE, error = "S not oriented as keyed"))
  if (model == "A") {
    bad <- sf2b_orientation(f, set, FF, D2)
    if (length(bad)) return(list(ok = FALSE, error = paste("not oriented:", paste(bad, collapse = ", "))))
  } else if (sum(L[O2I, "OBS2"]) <= 0) return(list(ok = FALSE, error = "OBS2 not oriented"))
  pe <- parameterEstimates(f); pe <- pe[grepl("^r_", pe$label), intersect(c("label", "est", "ci.lower", "ci.upper"), names(pe))]
  list(ok = TRUE, r = pe)
}

## Point estimates ---------
sfr_log("x01: point estimates")
PT <- rbindlist(lapply(names(SETS), function(s) rbindlist(lapply(c("A", "B"), function(m) {
  r <- fit_r(SETS[[s]], m, DAT)
  if (!r$ok) { sfr_log("FAILED: ", s, " model ", m, ": ", r$error); return(data.table(set = s, model = m, measure = NA_character_, r = NA_real_, lower = NA_real_, upper = NA_real_)) }
  data.table(set = s, model = m, measure = sub("^r_", "", r$r$label), r = r$r$est, lower = r$r$ci.lower, upper = r$r$ci.upper)
}))))

## Descriptives ---------
obs_metric_share <- function(set) {
  k <- ifelse(set %in% REV, -1, 1)
  fo <- sf2b_try(suppressWarnings(lavaan::sem(paste(sf2b_scale_syntax(set), collapse = "\n"), data = DAT[, set], estimator = "MLR", missing = "ml")))
  if (sf2b_failed(fo)) return(NA_real_)
  e <- lavInspect(fo, "est")
  cs <- sum(k * e$lambda[set, "S"])^2; ag <- sum(k * e$lambda[set, "RI"])^2 * e$psi["RI", "RI"]; er <- as.numeric(t(k) %*% e$theta[set, set] %*% k)
  ag / (cs + ag + er)
}
X <- as.matrix(DAT)
sc <- lapply(SETS, function(set) sf2b_score(X, set, REV, need = ceiling(SF2B$min_prop_answered * length(set) - 1e-9)))
alpha_of <- function(set) { M <- X[, set]; for (j in which(set %in% REV)) M[, j] <- 7 - M[, j]
  suppressWarnings(psych::alpha(M, warnings = FALSE))$total$raw_alpha }
r3c <- fread(sfr_out("04_r3_candidates.csv"))
DESC <- data.table(set = names(SETS),
  n_items = vapply(SETS, length, 0L),
  alpha = vapply(SETS, alpha_of, 0),
  agreement_share_observed = vapply(SETS, obs_metric_share, 0),
  observed_r_with_registered_8 = vapply(sc, function(s) cor(s, sc$sf8, use = "complete.obs"), 0),
  observed_r_with_observing_t1 = vapply(sc, function(s) cor(s, P$scores$obs_t1, use = "complete.obs"), 0),
  observed_r_with_observing_t2 = vapply(sc, function(s) cor(s, P$scores$obs_t2, use = "complete.obs"), 0),
  omega_content = c(r3c[candidate == SFR$u4]$omega_set, r3c[candidate == C3]$omega_set, NA_real_))

## Paired bootstrap of the difference (sf8_c3 - sf8), models A and B ---------
B <- 1000L
set.seed(20261129)
IDX <- lapply(seq_len(B), function(b) sample.int(nrow(DAT), replace = TRUE))
sfr_log("x01: bootstrap, ", B, " resamples x 2 sets x 2 models on ", SF2B$cores, " workers")
boot_one <- function(ix) {
  d <- DAT[ix, ]
  out <- c()
  for (m in c("A", "B")) {
    a <- fit_r(SETS$sf8, m, d, fast = TRUE); b <- fit_r(SETS$sf8_c3, m, d, fast = TRUE)
    lab <- if (m == "A") "r_ffmq_observing" else "r_obs2"
    ra <- if (a$ok) a$r$est[a$r$label == lab] else NA_real_
    rb <- if (b$ok) b$r$est[b$r$label == lab] else NA_real_
    out[paste0("sf8_", m)] <- ra; out[paste0("sf8_c3_", m)] <- rb; out[paste0("diff_", m)] <- rb - ra
  }
  out
}
BT <- sfr_par_lapply(IDX, boot_one, data = list(DAT = DAT, SETS = SETS, fit_r = fit_r, syn_A = syn_A, syn_B = syn_B,
                                                ord_A = ord_A, ord_B = ord_B, FF = FF, D = D, D2 = D2, REV = REV,
                                                score_items = score_items, O2I = O2I))
BT <- as.data.table(do.call(rbind, BT))
ci <- function(x) { x <- x[is.finite(x)]; c(n = length(x), lower = unname(quantile(x, .025)), upper = unname(quantile(x, .975))) }
BCI <- rbindlist(lapply(c("A", "B"), function(m) {
  p_a <- PT[set == "sf8" & model == m & measure == (if (m == "A") "ffmq_observing" else "obs2")]$r
  p_b <- PT[set == "sf8_c3" & model == m & measure == (if (m == "A") "ffmq_observing" else "obs2")]$r
  q <- ci(BT[[paste0("diff_", m)]])
  data.table(model = m, r_sf8 = p_a, r_sf8_c3 = p_b, difference = p_b - p_a, boot_n = q[["n"]], lower = q[["lower"]], upper = q[["upper"]])
}))

## Write ---------
num <- function(DT, k = 4) { cols <- names(DT)[vapply(DT, is.numeric, TRUE)]; DT[, (cols) := lapply(.SD, function(x) round(x, k)), .SDcols = cols]; DT }
fwrite(num(copy(PT)), sfr_out("x01_c3_swap.csv"))
fwrite(num(copy(BCI)), sfr_out("x01_c3_swap_bootstrap.csv"))
write_json(list(status = "EXPLORATORY (not registered)", n = nrow(DAT), descriptives = DESC, observing_difference = BCI),
           sfr_out("x01_c3_swap.json"), auto_unbox = TRUE, digits = 4, pretty = TRUE)
print(num(copy(DESC))); print(num(copy(PT[measure %in% c("ffmq_observing", "obs2")]))); print(num(copy(BCI)))
sfr_log("x01: done")
