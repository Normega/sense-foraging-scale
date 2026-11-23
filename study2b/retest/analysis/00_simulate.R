# 00 (simulated mode only): a first session (T1) and a follow-up (T2) from KNOWN values.
#
# T1 is Study 2b's own simulated world: study2b/analysis/00_simulate.R and 01_prepare.R,
# unchanged, run with SF2B_MODE=simulated and SF2B_DATA_DIR = <SFR data_dir>/sim_t1
# (config.R sets both and refuses anything else), so the follow-up joins against the
# same prepared object, by the same path (sf2b_derived("sf2b")), as it will in real mode.
# The 2b simulator's latent scores (S, agreement, every validity factor) are kept from
# its environment so T2 can be generated from them.
#
# The truth at T2 (for 99_check_recovery.R):
#   the 13 statements  y* = l S2 + r A2 + e u2, with 2b's population loadings and
#                      thresholds (and its planted V10 difference for women), where
#                      S2 = rho_S S1 + sqrt(1 - rho_S^2) z (+ the arm shift),
#                      A2 = .70 A1 + ..., and each statement's own part u2 = .40 u1 + ...
#                      (u1 drawn from its posterior given the T1 answer, S1 and A1, so the
#                      joint distribution with the T1 answers is exact). rho_S is
#                      calibrated so that the 8's population ICC(A,1) is .80.
#   arm                1:1 draw; in the no-vignette arm S2 is shifted so the 8's observed
#                      T2 score differs by SFR_ARM_EFFECT first-session SDs (default 0).
#   candidates         C1-C9 reverse-keyed, C10 forward, keyed loadings below. C2 is the
#                      strong one (.78). C8 is the bad one (.15, and 92% answer 5 or 6).
#                      C6 is good on loading but 8% "Prefer not to answer". C7 is good
#                      on loading but carries .35 of the T1 PSS-4 factor (criterion 6).
#                      C9 (vigilant): -.20 S2 + .35 ASI-3 PC + .30 SPSQ-SF SD + .30 FFMQ
#                      Observing (T1 factors), so R4a and R4c hold and it is ineligible.
#                      C10 (curious): .60.
#   FFMQ Observing T2  Observing2 = .85 Observing1 + ..., loadings .75 (no item-specific
#                      stability: the 2b simulator does not keep its item draws).
# Planted mess: staff tests; returning participants Study 2b excluded; both T2 checks
# failed; one failed (kept); a session stopping after the scale; a flagged resubmission
# and a later re-entry (first kept); intervals of 22-23 days (flagged, kept).
# Writes raw/simulated_t2[_arm<x>].json and derived/simulation_truth_<tag>.rds.

# Set Up ---------
## Load libraries ---------
packages <- c("jsonlite", "data.table", "lavaan", "psych", "irr", "MASS")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
for (thispack in packages) {
  library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE)
}

source("study2b/retest/analysis/config.R")
stopifnot(SFR$mode == "simulated", SF2B$mode == "simulated")
T0 <- Sys.time()

## T1: Study 2b's simulated world ---------
lat_file <- file.path(SF2B$data_dir, "derived", "t1_latents_simulated.rds")
if (!file.exists(lat_file) || !file.exists(sf2b_derived("sf2b")) || Sys.getenv("SFR_SIM_REBUILD") == "1") {
  sfr_log("building Study 2b's simulated T1 in ", SF2B$data_dir)
  e1 <- new.env(); sys.source("study2b/analysis/00_simulate.R", envir = e1, toplevel.env = e1)
  saveRDS(list(codes = e1$codes, role = e1$role, S = e1$S, AGR = e1$AGR, F = e1$F, SC = e1$SC, gender = e1$gender,
               t0 = e1$t0, Rtrue = e1$Rtrue, rho = e1$RHO, pop = e1$pop, noninv = e1$NONINV), lat_file)
  rm(e1)
  e2 <- new.env(); sys.source("study2b/analysis/01_prepare.R", envir = e2, toplevel.env = e2); rm(e2)
}
L1 <- readRDS(lat_file); A1 <- readRDS(sf2b_derived("sf2b")); D <- A1$defs; pop <- L1$pop
set.seed(SFR$seed_sim)

## Truth ---------
RHO_A <- .70; RHO_U <- .40; ICC_TARGET <- .80; P_WOMAN <- .48
OBS_STAB <- .85; OBS_LAMBDA <- .75
I13 <- D$items; I8 <- D$sf8; I7 <- setdiff(I8, SFR$u4); I10 <- D$sf10; REV <- D$reversed
Rt <- L1$Rtrue   # population correlations of S (= S1) and every T1 factor
CAND <- data.table(
  item = SFR$candidates,
  label = sprintf("C%d", 1:10),
  keyed = c(.55, .78, .50, .45, .48, .52, .55, .15, .20, .60),       # keyed loading on S2 (direct path)
  ri = c(.28, .25, .30, .28, .30, .28, .28, .30, .30, .28),
  pna = c(.01, .01, .01, .01, .01, .08, .01, .01, .01, .01),
  role = c("good", "strong", "good", "good", "good", "pna_8pct", "pss_link", "bad", "vigilant", "curious"))
CAND[, raw := ifelse(item %in% SFR$cand_reversed, -keyed, keyed)]
EXTRA <- list(sfr_07 = c(pss4 = .35), sfr_09 = c(asi_pc = .35, spsq_sd = .30, ffmq_observing = .30))
th_rev <- c(-1.6, -.7, -.1, .5, 1.3); th_fwd <- c(-2.0, -1.2, -.6, .2, 1.2); th_bad <- c(-2.6, -2.2, -1.8, -1.4, -.2)
CAND_TH <- setNames(lapply(CAND$item, function(i) if (i == "sfr_08") th_bad else if (i == SFR$c10) th_fwd else th_rev), CAND$item)

# Variance of a candidate's systematic part b_S2 * S2 + sum b_x F_x (F_x the T1 factors,
# S2 = rho_S S1 + ...): from the population matrix, analytically.
cand_moments <- function(it, rho_s) {
  b <- CAND[item == it]
  ex <- EXTRA[[it]] %||% c()
  v <- b$raw^2; cS2 <- b$raw
  for (x in names(ex)) { v <- v + 2 * b$raw * ex[[x]] * rho_s * Rt["S", x]; cS2 <- cS2 + ex[[x]] * rho_s * Rt["S", x]
    for (y in names(ex)) v <- v + ex[[x]] * ex[[y]] * Rt[x, y] }
  cov_F <- vapply(rownames(Rt)[-1], function(f) b$raw * rho_s * Rt["S", f] + sum(vapply(names(ex), function(x) ex[[x]] * Rt[x, f], 0)), 0)
  list(var_sys = v, cov_S2 = cS2, cov_F = cov_F, resid = sqrt(1 - v - b$ri^2))
}

## Population: calibrate rho_S (ICC of the 8 = .80) and the arm shift ---------
cut_cat <- function(z, th) findInterval(z, th) + 1L
score <- function(X, items, need) sf2b_score(X, items, REV, need = need)
pop_sim <- function(N, rho_s, delta, seed = 7) {
  set.seed(seed)
  S1 <- rnorm(N); A1 <- rnorm(N); zS <- rnorm(N); A2 <- RHO_A * A1 + sqrt(1 - RHO_A^2) * rnorm(N)
  S2 <- rho_s * S1 + sqrt(1 - rho_s^2) * zS
  w <- runif(N) < P_WOMAN
  X1 <- X2 <- X2d <- matrix(0, N, length(I13), dimnames = list(NULL, I13))
  for (j in seq_along(I13)) {
    i <- I13[j]; l <- rep(pop$loading_S[j], N); if (i == L1$noninv$item) l[w] <- L1$noninv$loading
    e <- sqrt(1 - l^2 - pop$loading_RI[j]^2); u1 <- rnorm(N); u2 <- RHO_U * u1 + sqrt(1 - RHO_U^2) * rnorm(N)
    th <- unlist(pop$thresholds[[i]])
    X1[, i] <- cut_cat(l * S1 + pop$loading_RI[j] * A1 + e * u1, th)
    X2[, i] <- cut_cat(l * S2 + pop$loading_RI[j] * A2 + e * u2, th)
    X2d[, i] <- cut_cat(l * (S2 + delta) + pop$loading_RI[j] * A2 + e * u2, th)
  }
  s1 <- score(X1, I8, 7); s2 <- score(X2, I8, 7); s2d <- score(X2d, I8, 7)
  # FFMQ Observing (approximate: T1 loadings .70 and thresholds at the 2b simulator's base)
  O1 <- .5 * S1 + sqrt(1 - .25) * rnorm(N); O2 <- OBS_STAB * O1 + sqrt(1 - OBS_STAB^2) * rnorm(N)
  base <- qnorm(1:4 / 5)
  ob1 <- rowMeans(sapply(1:3, function(k) cut_cat(.70 * O1 + sqrt(1 - .49) * rnorm(N), base)))
  ob2 <- rowMeans(sapply(1:3, function(k) cut_cat(OBS_LAMBDA * O2 + sqrt(1 - OBS_LAMBDA^2) * rnorm(N), base)))
  list(icc8 = sfr_icc_core(cbind(s1, s2))$icc, icc7 = sfr_icc_core(cbind(score(X1, I7, 6), score(X2, I7, 6)))$icc,
       icc10 = sfr_icc_core(cbind(score(X1, I10, 9), score(X2, I10, 9)))$icc, icc_obs_approx = sfr_icc_core(cbind(ob1, ob2))$icc,
       d_obs = (mean(s2d) - mean(s2)) / sd(s1), sd_t1 = sd(s1))
}
N_CAL <- 2e5
rho_s <- uniroot(function(r) pop_sim(N_CAL, r, 0)$icc8 - ICC_TARGET, c(.6, .995), tol = 1e-4)$root
delta <- if (SFR$arm_effect != 0) uniroot(function(d) pop_sim(N_CAL, rho_s, d)$d_obs - SFR$arm_effect, c(-3, 3), tol = 1e-4)$root else 0
popv <- pop_sim(4e5, rho_s, delta, seed = 11)
sfr_log(sprintf("calibrated: rho_S %.4f (population ICC of the 8 %.3f), latent arm shift %.3f (observed d %.3f)",
                rho_s, popv$icc8, delta, popv$d_obs))
set.seed(SFR$seed_sim)

## Who is invited, who comes back ---------
M1 <- A1$meta_all
pool <- M1[session_completed == TRUE & is_test == FALSE, participant]     # approved on Prolific = completed sessions
invited <- sample(pool, 400)
N_DONE <- 320; N_PARTIAL <- 4
resp <- invited[seq_len(N_DONE + N_PARTIAL)]
partial <- resp[N_DONE + seq_len(N_PARTIAL)]
done <- setdiff(resp, partial)
take <- function(k, from) { s <- sample(from, k); s }
avail <- done[done %in% A1$meta$participant]
pick <- function(k) { s <- sample(avail, k); avail <<- setdiff(avail, s); s }
both_fail <- pick(5); one_fail <- pick(6); resub <- pick(2); reent <- pick(2)
tests <- sprintf("test-r%02d", 1:3)
codes2 <- c(resp, tests)
n2 <- length(codes2)
ix <- match(resp, L1$codes); stopifnot(!anyNA(ix))
arm <- c(ifelse(runif(length(resp)) < .5, "vignettes", "no_vignettes"), rep("vignettes", length(tests)))
interval <- c(ifelse(runif(length(resp)) < .12, sample(22:23, length(resp), TRUE), sample(14:21, length(resp), TRUE)), rep(15L, length(tests)))

## T2 latents ---------
nr <- length(resp)
S1 <- L1$S[ix]; A1l <- L1$AGR[ix]; Fx <- L1$F[ix, , drop = FALSE]; g <- L1$gender[ix]
S2 <- rho_s * S1 + sqrt(1 - rho_s^2) * rnorm(nr) + delta * (arm[seq_len(nr)] == "no_vignettes")
A2 <- RHO_A * A1l + sqrt(1 - RHO_A^2) * rnorm(nr)
rtn <- function(a, b) {                     # standard normal truncated to (a, b), stable in either tail
  flip <- a > 0; a2 <- ifelse(flip, -b, a); b2 <- ifelse(flip, -a, b)
  z <- qnorm(runif(length(a)) * (pnorm(b2) - pnorm(a2)) + pnorm(a2)); ifelse(flip, -z, z) }
SC2 <- sapply(seq_along(I13), function(j) {
  i <- I13[j]; l <- rep(pop$loading_S[j], nr); if (i == L1$noninv$item) l[g == L1$noninv$group] <- L1$noninv$loading
  e <- sqrt(1 - l^2 - pop$loading_RI[j]^2); th <- c(-Inf, unlist(pop$thresholds[[i]]), Inf)
  c1 <- L1$SC[ix, i]; mu <- l * S1 + pop$loading_RI[j] * A1l
  u1 <- rtn((th[c1] - mu) / e, (th[c1 + 1] - mu) / e)
  u2 <- RHO_U * u1 + sqrt(1 - RHO_U^2) * rnorm(nr)
  cut_cat(l * S2 + pop$loading_RI[j] * A2 + e * u2, th[2:6]) })
colnames(SC2) <- I13
CM <- lapply(setNames(CAND$item, CAND$item), cand_moments, rho_s = rho_s)
CX <- sapply(CAND$item, function(i) {
  b <- CAND[item == i]; ex <- EXTRA[[i]] %||% c()
  ys <- b$raw * S2 + b$ri * A2 + CM[[i]]$resid * rnorm(nr)
  for (x in names(ex)) ys <- ys + ex[[x]] * Fx[, x]
  cut_cat(ys, CAND_TH[[i]]) })
O2 <- OBS_STAB * Fx[, "ffmq_observing"] + sqrt(1 - OBS_STAB^2) * rnorm(nr)
obs_th <- lapply(1:3, function(k) qnorm(1:4 / 5) + rnorm(1, 0, .2))
OX <- sapply(1:3, function(k) cut_cat(OBS_LAMBDA * O2 + sqrt(1 - OBS_LAMBDA^2) * rnorm(nr), obs_th[[k]]))
colnames(OX) <- SFR$observing

## Rows ---------
iso <- function(t) format(t, "%Y-%m-%d %H:%M:%OS3+00", tz = "UTC")
uuid <- function() paste(sprintf("%08x", sample.int(2^31 - 1, 1)), sprintf("%04x", sample.int(65535, 1)), "4000",
                         sprintf("%04x", sample.int(65535, 1)), sprintf("%012.0f", runif(1, 1e10, 9e11)), sep = "-")
t1 <- c(L1$t0[ix], rep(as.POSIXct("2026-11-15 10:00:00", tz = "UTC"), length(tests)))
t2 <- as.POSIXct(as.Date(t1, tz = "UTC") + interval, tz = "UTC") + runif(n2, 6 * 3600, 23 * 3600)
rows <- list()
add <- function(r) rows[[length(rows) + 1L]] <<- r
likert <- function(x, pna_p) lapply(x, function(v) if (runif(1) < pna_p) "pna" else as.integer(v))
cand_order <- function() repeat { o <- sample(c(SFR$candidates, SFR$cand_check))
  if (abs(match(SFR$c9, o) - match(SFR$c10, o)) >= 4) return(setNames(as.list(seq_along(o)), o)) }
for (k in seq_len(n2)) {
  p <- codes2[k]; is_t <- p %in% tests; isp <- p %in% partial
  add(list(source = "session", participant = p, is_test = is_t, arm = arm[k], t1_started_at = iso(t1[k]),
           t2_started_at = iso(t2[k]), session_completed = !isp))
  q <- function(slug, resp, at, resub_of = NA) add(list(source = "questionnaire", participant = p, slug = slug, received_at = iso(at),
                                                        resubmission_of = resub_of, response_id = uuid(), responses = resp))
  tt <- t2[k] + if (arm[k] == "vignettes") 200 else 60
  xs <- if (is_t) sample(1:6, 13, TRUE) else SC2[k, ]
  sr <- likert(setNames(xs, I13), .01)
  sr$sf2b_attn_agree <- if (p %in% both_fail || (p %in% one_fail && match(p, one_fail) %% 2 == 0)) 3L else 5L
  sr$`_timing` <- list(total_ms = round(runif(1, 40, 90) * 1000), v = 1L)
  tt <- tt + 70; q(SFR$slug_scale, sr, tt)
  if (p %in% resub) { rid <- rows[[length(rows)]]$response_id; q(SFR$slug_scale, sr, tt + .5, resub_of = rid) }
  if (p %in% reent) { sr2 <- sr; for (j in I13) sr2[[j]] <- as.integer(sample(1:6, 1)); q(SFR$slug_scale, sr2, tt + 600) }
  if (isp) next
  cx <- if (is_t) setNames(sample(1:6, 10, TRUE), SFR$candidates) else CX[k, ]
  cr <- lapply(SFR$candidates, function(i) if (runif(1) < CAND[item == i]$pna) "pna" else as.integer(cx[[i]])); names(cr) <- SFR$candidates
  cr[[SFR$cand_check]] <- if (p %in% both_fail || (p %in% one_fail && match(p, one_fail) %% 2 == 1)) 5L else as.integer(SFR$cand_check_value)
  cr$`_order` <- list(method = "seeded_shuffle", version = 1L, positions = cand_order())
  tt <- tt + 60; q(SFR$slug_candidates, cr, tt)
  ox <- if (is_t) setNames(sample(1:5, 3, TRUE), SFR$observing) else OX[k, ]
  tt <- tt + 20; q(SFR$slug_observing, likert(ox, .01), tt)
  ch <- sample(c("no", "started", "stopped", "changed_freq", "pna"), 1, prob = c(.85, .05, .04, .04, .02))
  cr2 <- list(); cr2[[SFR$change_item]] <- if (ch == "pna") "pna" else list(option_id = ch)
  tt <- tt + 10; q(SFR$slug_change, cr2, tt)
}
raw_name <- if (SFR$arm_effect != 0) sprintf("simulated_t2_arm%s.json", format(SFR$arm_effect)) else "simulated_t2.json"
dir.create(sfr_path("raw"), recursive = TRUE, showWarnings = FALSE)
write_json(list(rows = rows), sfr_path("raw", raw_name), auto_unbox = TRUE, null = "null", na = "null", digits = NA)

## Truth ---------
an <- setdiff(done, c(both_fail, M1[participant %in% done & !(participant %in% A1$meta$participant), participant]))
pop_cor <- function(item) {
  m <- CM[[item]]; sd_net <- sqrt(m$var_sys + m$resid^2)    # net of agreement
  list(r_with_F = m$cov_F / sd_net, cov_S2 = m$cov_S2, keyed_effective = m$cov_S2 * ifelse(item %in% SFR$cand_reversed, -1, 1),
       std_loading_effective = m$cov_S2 * ifelse(item %in% SFR$cand_reversed, -1, 1))
}
PC <- lapply(setNames(CAND$item, CAND$item), pop_cor)
CAND[, keyed_effective := vapply(item, function(i) PC[[i]]$keyed_effective, 0)]
c9 <- CM[[SFR$c9]]; sd9 <- sqrt(c9$var_sys + c9$resid^2)
r4a <- vapply(c("asi_pc", "spsq_sd"), function(x) c(r_c9 = c9$cov_F[[x]] / sd9, r_S = rho_s * Rt["S", x]), c(0, 0))
Sig <- matrix(c(1, rho_s * Rt["S", "ffmq_observing"], rho_s * Rt["S", "ffmq_observing"], 1), 2)
r4c_beta <- solve(Sig, c(c9$cov_S2, c9$cov_F[["ffmq_observing"]]))
truth <- list(
  rho_S = rho_s, rho_agreement = RHO_A, rho_item_specific = RHO_U, icc_target = ICC_TARGET, population = popv,
  arm_effect_observed_d = SFR$arm_effect, arm_shift_latent = delta,
  candidates = CAND, candidate_extra = EXTRA,
  expected = list(chosen = "sfr_02", ineligible = c("sfr_06", "sfr_07", "sfr_08", "sfr_09"),
                  ineligible_why = list(sfr_06 = "criterion 3 (8% Prefer not to answer)", sfr_07 = "criterion 6 (PSS-4 residuals)",
                                        sfr_08 = "criteria 2 and 4", sfr_09 = "criteria 2 and 6 (ASI-3)")),
  r4a = list(asi_pc = as.list(r4a[, "asi_pc"]), spsq_sd = as.list(r4a[, "spsq_sd"]),
             difference = as.list(r4a["r_c9", ] - r4a["r_S", ])),
  r4b = list(c10_keyed = PC[[SFR$c10]]$keyed_effective, c9_keyed = PC[[SFR$c9]]$keyed_effective),
  r4c = list(beta_S = r4c_beta[1], beta_observing = r4c_beta[2], note = "latent-response metric net of agreement (var 1 - r^2)"),
  planted = list(invited = length(invited), sessions = n2, tests = tests, partial = partial, both_checks_failed = both_fail,
                 one_check_failed = one_fail, resubmission = resub, reentry = reent,
                 excluded_in_2b = M1[participant %in% resp & !(participant %in% A1$meta$participant), participant],
                 interval_outside = codes2[interval > 21 & !(codes2 %in% tests)], analysable_completers = length(an)),
  sample_latent_retest_r_vignette = cor(S1[arm[seq_len(nr)] == "vignettes"], S2[arm[seq_len(nr)] == "vignettes"]),
  raw_file = raw_name)
saveRDS(truth, sfr_derived("simulation_truth"))
sfr_log("simulated T2: ", n2, " sessions (", length(done), " complete, ", length(partial), " partial, ", length(tests), " staff tests), ",
        length(rows), " rows -> ", sfr_path("raw", raw_name), " in ", round(as.numeric(difftime(Sys.time(), T0, units = "secs"))), " s")
