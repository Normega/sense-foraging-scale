# 44: Access vs Valuing without reversed wording, and each facet against FFMQ Observing.
#     NOT REGISTERED. Exploratory, specified 12 December 2026 AFTER 43's real results had
#     been seen (verdict "two facets"; 43's keying model M5 did not converge, so its rule
#     R6 was never tested). The rules below are fixed here and pushed before 44's real run.
#
# Part K, keying. 43's Access has two reversed statements of five, Valuing one of five,
# so Access's separation (and its link with lower distress) could be wording. Instead of
# re-specifying M5 after seeing results, drop the reversed statements: Access = sf6_9,
# sf6_8, sf6_7; Valuing = sf6_12, sf6_18, sf6_11, sf6_27 (all forward, Study 1 wording).
# With no reversed statement the agreement factor cannot be separated from content, so
# these models carry none. Agreement then loads equally on both factors; it can only
# raise their correlation (toward one factor), so the test of distinctness is conservative,
# and it enters r(Access, x) and r(Valuing, x) alike, so the contrasts are largely robust.
#   KF1 one factor; KF2 Access and Valuing correlated (WLSMV, theta, pairwise, as 2b).
#   K-criteria: KF2 + each SF2B_PREDICTED measure (43's machinery), d = r(Val, x) - r(Acc, x).
#   K-practice: KF2 MIMIC, current vs never.   K-PRMSE: forward subscores vs forward total.
#
# Part O, FFMQ Observing. The SFS-7 correlated .87 with FFMQ Observing (Table 3) and the
# registered tests of distinctness failed. Does either facet part from Observing?
#   O1  Access, Valuing and FFMQ Observing in one model, all correlated: each facet's latent
#       r with Observing (95% CI), its Ronkko & Cho class, and r(Acc,Obs) - r(Val,Obs).
#       Two specifications: the ten statements with agreement (43's M2, agreement on the
#       ten only, as the registered model puts it on the scale only), and forward-only (KF2).
#   O2  per criterion, for each facet: r(facet, x) - r(Observing, x), delta-method CI,
#       Holm across the criteria within facet and specification (26's comparison, with a
#       facet in place of the scale).
#
# DECISION RULES (fixed 12 December 2026, after 43's results, before 44's real run)
#   K1  distinctness without reversed wording: KF2's r upper bound < .80 "distinct";
#       .80-.90 "marginal"; >= .90 "not distinct" (as 43's R1).
#   K2  two forward factors preferred over one: scaled LRT p < .05 AND dCFI >= .010.
#   K3  added value: a forward subscore's PRMSE exceeds the forward total's.
#   K4  43's criterion differences survive: of the four measures meeting 43's R5 (FFMQ
#       Nonjudging, Brief MAIA-2 Not-Worrying, ASI-3 Physical Concerns, PHQ-4), count those
#       with the same sign, Holm p < .05 (across all criteria) and |d| >= .15.
#   Keying verdict, first that applies:
#     "facets survive without reversed wording"  K1 distinct AND (K3 for either OR K4 >= 2)
#     "keying accounts for the separation"       K1 not distinct
#     "partly"                                   otherwise
#   O-rules (reported, no verdict): each facet's class against Observing by Ronkko & Cho's
#   upper bound (< .80 no problem; .80-.90 marginal; .90-1 moderate; >= 1 severe); a
#   facet differs from Observing on a criterion when Holm p < .05 and |difference| >= .15.
#
# Run from the repo root: SF2B_MODE=real Rscript study2b/analysis/44_exploratory_access_valuing_keying_observing.R
# Writes output/<mode>/44_*.csv and 44_keying_observing.json: aggregates only.

packages <- c("jsonlite", "data.table", "lavaan", "psych")
for (p in packages) library(p, character.only = TRUE, quietly = TRUE, verbose = FALSE)
source("study2b/analysis/config.R")
source("study2b/analysis/sf2b_models.R")
T0 <- Sys.time()
A <- readRDS(sf2b_derived("sf2b")); D <- A$defs; M <- A$meta; S <- A$scores
stopifnot(identical(M$participant, S$participant))

ACC <- c("sf6_35", "sf6_36", "sf6_9", "sf6_8", "sf6_7"); VAL <- c("sf6_12", "sf6_18", "sf6_11", "sf6_27", "sf6_44")
REV <- c("sf6_35", "sf6_36", "sf6_44"); AV <- c(ACC, VAL)
ACCF <- setdiff(ACC, REV); VALF <- setdiff(VAL, REV); AVF <- c(ACCF, VALF)
stopifnot(setequal(names(D$av10), AV), setequal(D$av10_reversed, REV), length(AVF) == 7)
R5_43 <- c("ffmq_nonjudging", "maia_notworrying", "asi_pc", "phq4_total")

X <- cbind(A$end_raw, sf2b_02 = A$scale_raw[, "sf2b_02"], sf2b_11 = A$scale_raw[, "sf2b_11"])[, unname(D$av10)]
colnames(X) <- names(D$av10); X <- X[, AV]
DAT <- as.data.frame(X)
for (k in names(A$val_items)) if (k != "past_week") DAT <- cbind(DAT, A$val_items[[k]])
SINGLE <- c("lifesat", "crit_pause_days", "crit_notice_first", "crit_outdoors", "engaged_pause")
for (v in SINGLE) DAT[[v]] <- S[[v]]
rownames(DAT) <- NULL
score_items <- sf2b_score_items(D)
OBS <- score_items[["ffmq_observing"]]
rv_val <- unlist(lapply(D$validity, `[[`, "reverse"))

st <- function(items) paste0("start(", ifelse(items %in% REV | items %in% rv_val, -.6, .6), ")*", items, collapse = " + ")
fac <- function(name, items) c(paste0(name, " =~ NA*", items[1], " + ", st(items)), paste0(name, " ~~ 1*", name))
ri <- function(items, facs) c(paste0("RI =~ ", paste0("1*", items, collapse = " + ")), "RI ~~ RI",
                              paste0("RI ~~ ", paste0("0*", facs, collapse = " + ")))
SPEC <- list(
  ten     = list(items = AV,  acc = ACC,  val = VAL,  ri = TRUE),
  forward = list(items = AVF, acc = ACCF, val = VALF, ri = FALSE))
two_syn <- function(sp, extra_facs = character()) c(fac("Acc", sp$acc), fac("Val", sp$val), "Acc ~~ r_av*Val",
  if (sp$ri) ri(sp$items, c("Acc", "Val", extra_facs)))

pe_row <- function(f, lab) { pe <- parameterEstimates(f); x <- pe[pe$label == lab, ]
  if (!nrow(x)) return(list(est = NA_real_, se = NA_real_, lower = NA_real_, upper = NA_real_, p = NA_real_))
  list(est = x$est[1], se = x$se[1], lower = x$ci.lower[1], upper = x$ci.upper[1], p = x$pvalue[1]) }
improper <- function(f) { s <- lavInspect(f, "std"); out <- character()
  if (any(abs(s$lambda) >= 1)) out <- c(out, "standardized loading >= 1")
  if (any(diag(lavInspect(f, "est")$theta) < 0)) out <- c(out, "negative residual variance")
  if (min(eigen(lavInspect(f, "cov.lv"), symmetric = TRUE, only.values = TRUE)$values) <= 0) out <- c(out, "latent covariance not positive definite")
  out }
oriented <- function(f, lv, items) { L <- lavInspect(f, "std")$lambda
  sum(L[items, lv] * ifelse(items %in% REV | items %in% rv_val, -1, 1)) > 0 }
rule <- function(f, items) { rr <- tryCatch(lavResiduals(f, type = "cor.bentler", summary = TRUE), error = function(e) NULL)
  if (is.null(rr)) return(list(max_residual = NA_real_, closefit_p = NA_real_))
  R <- rr$cov[items, items]; R[upper.tri(R, TRUE)] <- NA
  list(max_residual = max(abs(R), na.rm = TRUE), closefit_p = unname(rr$summary["usrmr.closefit.pvalue", "cor"])) }
rc_class <- function(est, lower, upper) { ul <- if (isTRUE(est < 0)) abs(lower) else upper
  if (is.na(ul)) NA_character_ else if (ul < .80) "no problem" else if (ul < .90) "marginal" else if (ul < 1) "moderate" else "severe" }
fitm <- function(syn, ord, data = DAT) sf2b_try(sf2b_sem(syn, data, ordered = ord))

# ---- Part K: forward only -------------------------------------------------------------------------------
sp <- SPEC$forward
KF1 <- fitm(c(fac("SF", AVF)), AVF); KF2 <- fitm(two_syn(sp), AVF)
desc <- function(f, items) if (sf2b_failed(f)) list(converged = FALSE, error = sf2b_msg(f)) else
  c(list(converged = TRUE, improper = improper(f)), sf2b_fit_stats(f), rule(f, items))
K_MODELS <- list(KF1 = desc(KF1, AVF), KF2 = desc(KF2, AVF))
if (!sf2b_failed(KF2)) stopifnot(oriented(KF2, "Acc", ACCF), oriented(KF2, "Val", VALF))
k_r <- if (!sf2b_failed(KF2)) pe_row(KF2, "r_av") else NULL
k_lrt <- if (!sf2b_failed(KF1) && !sf2b_failed(KF2)) tryCatch({ t <- lavTestLRT(KF1, KF2)
  list(chisq_diff = t[2, "Chisq diff"], df_diff = t[2, "Df diff"], p = t[2, "Pr(>Chisq)"]) }, error = function(e) list(error = conditionMessage(e))) else NULL
K1 <- if (is.null(k_r)) NA_character_ else if (k_r$upper < .80) "distinct" else if (k_r$upper < .90) "marginal" else "not distinct"
K2 <- isTRUE(k_lrt$p < .05) && isTRUE(K_MODELS$KF2$cfi.scaled - K_MODELS$KF1$cfi.scaled >= .010)

Kf <- X[, AVF]; storage.mode(Kf) <- "double"; Kf <- Kf[complete.cases(Kf), , drop = FALSE]
prmse <- function(its) { s <- rowMeans(Kf[, its]); x <- rowMeans(Kf)
  a_s <- psych::alpha(Kf[, its], warnings = FALSE)$total$raw_alpha
  vs <- var(s); w <- length(its) / length(AVF); cvt <- cov(s, x) - (1 - a_s) * vs * w
  p_x <- cvt^2 / (a_s * vs * var(x))
  list(n = nrow(Kf), k = length(its), alpha = a_s, prmse_subscore = a_s, prmse_total = p_x, adds_value = a_s > p_x) }
K_PR <- list(access = prmse(ACCF), valuing = prmse(VALF))
K3 <- K_PR$access$adds_value || K_PR$valuing$adds_value

# ---- criterion models: facets (and, for Part O, Observing) with one measure x -----------------------------
x_syn <- function(x, lv_cor) {
  if (x %in% SINGLE) return(list(syn = c(paste0("L_", x, " =~ 1*", x), paste0(x, " ~~ 0*", x), paste0("L_", x, " ~~ 1*L_", x),
                                         paste0(lv_cor, " ~~ ", tolower(lv_cor), "_x*L_", x)), lv = paste0("L_", x), ord = x))
  v <- sf2b_validity_syntax(x, D, ri = FALSE); v <- v[!grepl("^S ~~ ", v)]
  if ("maia_12" %in% score_items[[x]]) v <- c(v, "maia_notworrying =~ l_maia12*maia_12", "l_maia12^2 < 9")
  list(syn = c(v, paste0(lv_cor, " ~~ ", tolower(lv_cor), "_x*", x)), lv = x, ord = score_items[[x]])
}
crit_one <- function(x, spec, with_obs) {
  sp <- SPEC[[spec]]; lvs <- c("Acc", "Val", if (with_obs) "Obs")
  xs <- x_syn(x, lvs)
  syn <- c(two_syn(sp, c(if (with_obs) "Obs", xs$lv)), if (with_obs) c(fac("Obs", OBS), "Acc ~~ Obs", "Val ~~ Obs"), xs$syn,
           "d_va := val_x - acc_x", if (with_obs) c("d_ao := acc_x - obs_x", "d_vo := val_x - obs_x"))
  f <- sf2b_try(sf2b_sem(syn, DAT, ordered = unique(c(sp$items, if (with_obs) OBS, xs$ord))))
  if (sf2b_failed(f)) return(data.table(spec = spec, score = x, converged = FALSE, note = sf2b_msg(f)))
  if (!(x %in% SINGLE) && !oriented(f, x, score_items[[x]])) return(data.table(spec = spec, score = x, converged = FALSE, note = "not oriented as keyed"))
  g <- function(l) pe_row(f, l)
  row <- data.table(spec = spec, score = x, converged = TRUE, note = paste(improper(f), collapse = "; "),
                    r_access = g("acc_x")$est, r_valuing = g("val_x")$est, d_va = g("d_va")$est, d_va_lower = g("d_va")$lower,
                    d_va_upper = g("d_va")$upper, p_va = g("d_va")$p)
  if (with_obs) row <- cbind(row, data.table(r_observing = g("obs_x")$est,
    d_ao = g("d_ao")$est, d_ao_lower = g("d_ao")$lower, d_ao_upper = g("d_ao")$upper, p_ao = g("d_ao")$p,
    d_vo = g("d_vo")$est, d_vo_lower = g("d_vo")$lower, d_vo_upper = g("d_vo")$upper, p_vo = g("d_vo")$p))
  row
}
CRIT <- setdiff(SF2B_PREDICTED$score, "ffmq_observing")
TASKS <- c(lapply(CRIT, function(x) list(x = x, spec = "forward", obs = FALSE)),
           lapply(CRIT, function(x) list(x = x, spec = "ten", obs = TRUE)),
           lapply(CRIT, function(x) list(x = x, spec = "forward", obs = TRUE)))
sf2b_log("criterion models: ", length(TASKS), " on ", SF2B$cores, " workers")
RES <- rbindlist(sf2b_par_lapply(TASKS, function(t) cbind(with_observing = t$obs, crit_one(t$x, t$spec, t$obs)),
  data = list(crit_one = crit_one, x_syn = x_syn, two_syn = two_syn, fac = fac, ri = ri, st = st, SPEC = SPEC, DAT = DAT, D = D,
              SINGLE = SINGLE, OBS = OBS, REV = REV, rv_val = rv_val, score_items = score_items, pe_row = pe_row,
              improper = improper, oriented = oriented)), fill = TRUE)
RES <- merge(RES, SF2B_PREDICTED[, .(score, label)], by = "score", sort = FALSE)

# K4 on the forward-only contrasts without Observing
KC <- RES[with_observing == FALSE & spec == "forward" & converged == TRUE]
KC[, p_holm := p.adjust(p_va, "holm")]
SIGN_43 <- c(ffmq_nonjudging = -1, maia_notworrying = -1, asi_pc = 1, phq4_total = 1)
K4_rows <- KC[score %in% R5_43][, survives := sign(d_va) == SIGN_43[score] & p_holm < .05 & abs(d_va) >= .15]
K4 <- sum(K4_rows$survives)

# K practice MIMIC
g_cur <- fifelse(M$practice_group == "current", 1L, fifelse(M$practice_group == "never", 0L, NA_integer_))
DM <- DAT[!is.na(g_cur), AVF]; DM$g <- g_cur[!is.na(g_cur)]
fp <- sf2b_try(sf2b_sem(c(two_syn(SPEC$forward), "Acc ~ bA*g", "Val ~ bV*g", "dp := bV - bA"), DM, ordered = AVF))
K_PRACTICE <- if (sf2b_failed(fp)) list(converged = FALSE, error = sf2b_msg(fp)) else
  list(converged = TRUE, b_access = pe_row(fp, "bA"), b_valuing = pe_row(fp, "bV"), difference = pe_row(fp, "dp"))

keying_verdict <- if (identical(K1, "distinct") && (K3 || K4 >= 2)) "facets survive without reversed wording" else
  if (identical(K1, "not distinct")) "keying accounts for the separation" else "partly"

# ---- Part O: each facet with FFMQ Observing ---------------------------------------------------------------
o1 <- function(spec) { sp <- SPEC[[spec]]
  syn <- c(two_syn(sp, "Obs"), fac("Obs", OBS), "Acc ~~ r_ao*Obs", "Val ~~ r_vo*Obs", "d_aovo := r_ao - r_vo")
  f <- sf2b_try(sf2b_sem(syn, DAT, ordered = c(sp$items, OBS)))
  if (sf2b_failed(f)) return(list(converged = FALSE, error = sf2b_msg(f)))
  ra <- pe_row(f, "r_ao"); rv <- pe_row(f, "r_vo")
  list(converged = TRUE, improper = improper(f), fit = sf2b_fit_stats(f),
       r_access_observing = ra, class_access = rc_class(ra$est, ra$lower, ra$upper),
       r_valuing_observing = rv, class_valuing = rc_class(rv$est, rv$lower, rv$upper),
       r_access_valuing = pe_row(f, "r_av"), access_minus_valuing = pe_row(f, "d_aovo")) }
O1 <- list(ten = o1("ten"), forward = o1("forward"))
OC <- RES[with_observing == TRUE & converged == TRUE]
OC[, `:=`(p_holm_ao = p.adjust(p_ao, "holm"), p_holm_vo = p.adjust(p_vo, "holm")), by = spec]
O2 <- OC[, .(spec, label, r_access, r_valuing, r_observing, d_ao, d_ao_lower, d_ao_upper, p_holm_ao, d_vo, d_vo_lower, d_vo_upper, p_holm_vo)]
O2_flags <- OC[, .(access_parts = list(label[p_holm_ao < .05 & abs(d_ao) >= .15]), valuing_parts = list(label[p_holm_vo < .05 & abs(d_vo) >= .15])), by = spec]

# ---- write ------------------------------------------------------------------------------------------------
num <- function(DT) { cols <- names(DT)[vapply(DT, is.numeric, TRUE)]; DT[, (cols) := lapply(.SD, signif, 6), .SDcols = cols]; DT }
fwrite(num(copy(KC)), sf2b_out("44_keying_criteria.csv"))
fwrite(num(copy(O2)), sf2b_out("44_observing_criteria.csv"))
out <- list(label = "exploratory, specified 12 December 2026 after 43's results, before 44's real run; not registered",
  statements_forward = list(access = ACCF, valuing = VALF),
  keying = list(models = K_MODELS, latent_r = k_r, one_vs_two = k_lrt, added_value = K_PR, practice = K_PRACTICE,
                r5_43_measures = K4_rows[, .(label, r_access, r_valuing, d_va, d_va_lower, d_va_upper, p_holm, survives)],
                rules = list(K1 = K1, K2 = K2, K3_access = K_PR$access$adds_value, K3_valuing = K_PR$valuing$adds_value, K4_count = K4),
                verdict = keying_verdict),
  observing = list(O1 = O1, O2_parts = O2_flags,
                   n_models = nrow(RES[with_observing == TRUE]), converged = sum(RES[with_observing == TRUE]$converged)),
  minutes = round(as.numeric(difftime(Sys.time(), T0, units = "mins")), 2))
write_json(out, sf2b_out("44_keying_observing.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null")

f3 <- function(x) if (is.null(x) || is.na(x$est)) "NA" else sprintf("%.3f [%.3f, %.3f]", x$est, x$lower, x$upper)
sf2b_log("K forward-only: CFI one ", K_MODELS$KF1$cfi.scaled, ", two ", K_MODELS$KF2$cfi.scaled, "; LRT p ", signif(k_lrt$p, 3), "; K2 ", K2)
sf2b_log("K1 r(Access, Valuing) ", f3(k_r), " -> ", K1)
sf2b_log(sprintf("K3 PRMSE Access %.3f vs %.3f; Valuing %.3f vs %.3f", K_PR$access$prmse_subscore, K_PR$access$prmse_total,
                 K_PR$valuing$prmse_subscore, K_PR$valuing$prmse_total))
for (i in seq_len(nrow(K4_rows))) sf2b_log(sprintf("K4 %s: d %.3f [%.3f, %.3f], Holm p %.3g -> %s", K4_rows$label[i], K4_rows$d_va[i],
                                                   K4_rows$d_va_lower[i], K4_rows$d_va_upper[i], K4_rows$p_holm[i], K4_rows$survives[i]))
if (isTRUE(K_PRACTICE$converged)) sf2b_log("K practice: Valuing - Access ", f3(K_PRACTICE$difference))
sf2b_log("KEYING VERDICT: ", keying_verdict)
for (s in names(O1)) if (isTRUE(O1[[s]]$converged)) sf2b_log("O1 ", s, ": r(Access, Observing) ", f3(O1[[s]]$r_access_observing), " (", O1[[s]]$class_access,
  "); r(Valuing, Observing) ", f3(O1[[s]]$r_valuing_observing), " (", O1[[s]]$class_valuing, "); Access - Valuing ", f3(O1[[s]]$access_minus_valuing))
for (i in seq_len(nrow(O2_flags))) sf2b_log("O2 ", O2_flags$spec[i], ": Access parts from Observing on: ",
  paste(unlist(O2_flags$access_parts[i]), collapse = ", "), " | Valuing parts on: ", paste(unlist(O2_flags$valuing_parts[i]), collapse = ", "))
sf2b_log(sum(RES$converged), " of ", nrow(RES), " criterion models converged")
