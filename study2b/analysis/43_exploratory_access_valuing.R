# 43: Access vs Valuing in Study 2b, out of sample. NOT REGISTERED.
#
# Exploratory, specified 12 December 2026 (two independent reviews of the manuscript's
# one-factor justification), BEFORE this script was run on the real data. The decision
# rules below are fixed here and pushed to the public repository before the real run, so
# the commit that adds this file time-stamps them.
#
# The question. Study 1 found Access and Valuing as separate factors; on the trial's ten
# Access + Valuing statements a two-factor model fit better than one (latent r .60;
# 1/12_access_valuing.R). Study 2a found the same ten correlated .79 [.74, .85] with two
# factors again fitting better than one, neither well (2a/25). Study 2b administered all
# ten in Study 1's wording (D$av10: eight at the end of the session, sf6_36 = sf2b_02 and
# sf6_44 = sf2b_11 on the scale page) but scored only their composite (01, trial_av10).
# This fits 2a/25's models to them in a sample in which no Access-Valuing model has been
# fitted, and adds what the reviews asked for.
#
# Statements (Study 1's keys): Access = sf6_35 (R), sf6_36 (R), sf6_9, sf6_8, sf6_7;
# Valuing = sf6_12, sf6_18, sf6_11, sf6_27, sf6_44 (R). Reversed statements enter unrecoded.
# Settings as every 2b model (sf2b_sem): ordinal, WLSMV, theta, pairwise; the agreement
# factor RI loads 1 on all ten (unrecoded), variance free, uncorrelated with every factor.
#
# Models
#   M1  one content factor + RI                                         (2a/25's "one")
#   M2  Access and Valuing, correlated + RI                             (2a/25's "two")
#   M3  bifactor: G on all ten + Access-specific + Valuing-specific, all orthogonal, + RI
#   M4  M2 + a residual covariance between the two scale-page statements (sf6_36, sf6_44):
#       position check (eight were given at the end of the session, two on the scale page)
#   M5  one content factor + a reversed-wording factor W on the three reversed statements
#       + RI, no Access/Valuing split: can "Access" be told apart from keying?
#   M6  the SFS-7's factor with Access and Valuing, all correlated + RI on every statement;
#       sf6_36 IS sf2b_02, an SFS-7 statement, so it stays in the SFS-7 and Access has four
#   C   criterion contrasts: M2 + each measure of SF2B_PREDICTED (its own factor, or a
#       single-indicator factor for single items; maia_12's loading bounded as in 10),
#       d = r(Valuing, x) - r(Access, x), delta-method 95% CI, Holm across measures; plus
#       current vs never practitioners as a MIMIC (Access, Valuing ~ group, residual
#       variances 1), d = b(Valuing) - b(Access)
#   P   added value of observed subscores (Haberman, 2008): PRMSE of each keyed subscore
#       mean (its alpha) against PRMSE of the ten-statement total for that subscore's
#       true score; complete cases on the ten
#
# Fit-rule components reported for every model (H1's rule, 03): scaled CFI >= .95; the
# largest |residual correlation| <= .10; the unbiased SRMR close-fit test not rejected.
#
# DECISION RULES (fixed 12 December 2026, before the real run)
#   R1  distinctness of the two factors, by M2's latent r and its 95% CI upper bound
#       (Ronkko & Cho, 2022, the paper's ceiling): upper < .80 "distinct";
#       .80 <= upper < .90 "marginal"; upper >= .90 "not distinct".
#   R2  fit: two factors preferred over one only if the scaled difference test M1 vs M2 is
#       significant (p < .05) AND CFI(M2) - CFI(M1) >= .010 (at N = 720 the test alone
#       will almost always be significant).
#   R3  essential unidimensionality, from M3 if it converges to a proper solution:
#       ECV >= .70 and omega_h >= .70 and both specific omega_hs < .20
#       (conventions after Rodriguez, Reise & Haviland, 2016; PUC here is fixed at 25/45 = .56).
#   R4  added value: a subscore adds value only if its PRMSE exceeds the total's.
#   R5  a facet distinction worth reporting: any criterion with Holm p < .05 and
#       |d| >= .15 (the smallest contrast of interest in the Study 2b preregistration).
#   R6  keying: if CFI(M2) - CFI(M5) < .005, report that Access cannot be separated from
#       reversed wording in these statements.
#   Overall, reported as one of three, by the first that applies:
#     "two facets"   R1 distinct AND (R4 adds value for at least one subscore OR R5 met)
#     "one score"    R1 not distinct OR R3 met OR (R4 neither adds value AND R5 not met)
#     "mixed"        otherwise; report each rule's result without a summary verdict
#
# Run from the repo root: SF2B_MODE=real Rscript study2b/analysis/43_exploratory_access_valuing.R
# Writes output/<mode>/43_fit.csv, 43_criteria.csv and 43_access_valuing.json: aggregates only.

packages <- c("jsonlite", "data.table", "lavaan", "psych")
for (p in packages) library(p, character.only = TRUE, quietly = TRUE, verbose = FALSE)

source("study2b/analysis/config.R")
source("study2b/analysis/sf2b_models.R")
T0 <- Sys.time()
A <- readRDS(sf2b_derived("sf2b")); D <- A$defs; M <- A$meta; S <- A$scores
stopifnot(identical(M$participant, S$participant))

ACC <- c("sf6_35", "sf6_36", "sf6_9", "sf6_8", "sf6_7")
VAL <- c("sf6_12", "sf6_18", "sf6_11", "sf6_27", "sf6_44")
AV <- c(ACC, VAL)
REV <- c("sf6_35", "sf6_36", "sf6_44")
stopifnot(setequal(names(D$av10), AV), setequal(D$av10_reversed, REV))
key <- setNames(ifelse(AV %in% REV, -1, 1), AV)

# The ten statements, named in Study 1's ids, exactly as 01 builds trial_av10.
X <- cbind(A$end_raw, sf2b_02 = A$scale_raw[, "sf2b_02"], sf2b_11 = A$scale_raw[, "sf2b_11"])[, unname(D$av10)]
colnames(X) <- names(D$av10)
X <- X[, AV]
SF7 <- setdiff(D$sf8, "sf2b_07")
stopifnot("sf2b_02" %in% SF7, D$av10[["sf6_36"]] == "sf2b_02")

DAT <- as.data.frame(cbind(X, A$scale_raw[, setdiff(SF7, "sf2b_02"), drop = FALSE]))
DAT$sf2b_02 <- A$scale_raw[, "sf2b_02"]
for (k in names(A$val_items)) if (k != "past_week") DAT <- cbind(DAT, A$val_items[[k]])
SINGLE <- c("lifesat", "crit_pause_days", "crit_notice_first", "crit_outdoors", "engaged_pause")
for (v in SINGLE) DAT[[v]] <- S[[v]]
rownames(DAT) <- NULL

# ---- syntax ------------------------------------------------------------------------------------------
st <- function(items) paste0("start(", ifelse(items %in% REV, -.6, .6), ")*", items, collapse = " + ")
fac <- function(name, items) c(paste0(name, " =~ NA*", items[1], " + ", st(items)), paste0(name, " ~~ 1*", name))
ri <- function(items, facs) c(paste0("RI =~ ", paste0("1*", items, collapse = " + ")), "RI ~~ RI",
                              paste0("RI ~~ ", paste0("0*", facs, collapse = " + ")))
SYN <- list(
  M1 = c(fac("SF", AV), ri(AV, "SF")),
  M2 = c(fac("Acc", ACC), fac("Val", VAL), "Acc ~~ r_av*Val", ri(AV, c("Acc", "Val"))),
  M3 = c(fac("G", AV), fac("sA", ACC), fac("sV", VAL), "G ~~ 0*sA + 0*sV", "sA ~~ 0*sV", ri(AV, c("G", "sA", "sV"))),
  M5 = c(fac("SF", AV), paste0("W =~ NA*", REV[1], " + ", paste(REV, collapse = " + ")), "W ~~ 1*W", "W ~~ 0*SF",
         ri(AV, c("SF", "W"))))
SYN$M4 <- c(SYN$M2, "sf6_36 ~~ sf6_44")
ACC4 <- setdiff(ACC, "sf6_36")
M6_ITEMS <- c(SF7, ACC4, VAL)
SYN$M6 <- c(paste0("S7 =~ NA*", SF7[1], " + ", paste0("start(", ifelse(SF7 %in% D$reversed, -.6, .6), ")*", SF7, collapse = " + ")),
            "S7 ~~ 1*S7", fac("Acc", ACC4), fac("Val", VAL),
            "S7 ~~ r_sa*Acc", "S7 ~~ r_sv*Val", "Acc ~~ r_av*Val", "d_sv_sa := r_sv - r_sa",
            ri(M6_ITEMS, c("S7", "Acc", "Val")))
ORD <- list(M1 = AV, M2 = AV, M3 = AV, M4 = AV, M5 = AV, M6 = M6_ITEMS)

# ---- fit-rule components and helpers ------------------------------------------------------------------
rule <- function(f, items) {
  rr <- tryCatch(lavResiduals(f, type = "cor.bentler", summary = TRUE), error = function(e) NULL)
  if (is.null(rr)) return(list(max_residual = NA_real_, closefit_p = NA_real_))
  R <- rr$cov[items, items]; R[upper.tri(R, TRUE)] <- NA
  list(max_residual = max(abs(R), na.rm = TRUE), usrmr = unname(rr$summary["usrmr", "cor"]),
       closefit_p = unname(rr$summary["usrmr.closefit.pvalue", "cor"]))
}
improper <- function(f) {
  s <- lavInspect(f, "std"); out <- character()
  if (any(abs(s$lambda) >= 1)) out <- c(out, "standardized loading >= 1")
  if (any(diag(lavInspect(f, "est")$theta) < 0)) out <- c(out, "negative residual variance")
  ev <- min(eigen(lavInspect(f, "cov.lv"), symmetric = TRUE, only.values = TRUE)$values)
  if (ev <= 0) out <- c(out, "latent covariance matrix not positive definite")
  out
}
keyed_sum_ok <- function(f, lv, items, rev) { L <- lavInspect(f, "std")$lambda
  sum(L[items, lv] * ifelse(items %in% rev, -1, 1)) > 0 }
pe_row <- function(f, lab) { pe <- parameterEstimates(f); x <- pe[pe$label == lab, ]
  if (!nrow(x)) return(list(est = NA_real_, se = NA_real_, lower = NA_real_, upper = NA_real_, p = NA_real_))
  list(est = x$est[1], se = x$se[1], lower = x$ci.lower[1], upper = x$ci.upper[1], p = x$pvalue[1]) }

FIT <- lapply(names(SYN), function(m) sf2b_try(sf2b_sem(SYN[[m]], DAT, ordered = ORD[[m]])))
names(FIT) <- names(SYN)
MODELS <- lapply(names(FIT), function(m) {
  f <- FIT[[m]]
  if (sf2b_failed(f)) return(list(model = m, converged = FALSE, error = sf2b_msg(f)))
  r <- rule(f, ORD[[m]]); fs <- sf2b_fit_stats(f)
  c(list(model = m, converged = TRUE, improper = improper(f)), fs, r,
    list(rule_cfi = isTRUE(fs$cfi.scaled >= SF2B$h1_cfi), rule_residual = isTRUE(r$max_residual <= SF2B$h1_resid),
         rule_closefit = isTRUE(r$closefit_p > SF2B$h1_closefit_alpha)))
})
names(MODELS) <- names(FIT)
ok <- function(m) isTRUE(MODELS[[m]]$converged)
for (m in c("M2", "M4", "M6")) if (ok(m)) {
  for (lv in c("Acc", "Val")) { its <- if (m == "M6" && lv == "Acc") ACC4 else if (lv == "Acc") ACC else VAL
    if (!keyed_sum_ok(FIT[[m]], lv, its, REV)) stop(m, ": ", lv, " is not oriented as keyed") } }

# ---- R1, R2, R6: the latent correlation, one vs two, keying ---------------------------------------------
r_av <- if (ok("M2")) pe_row(FIT$M2, "r_av") else NULL
lrt <- if (ok("M1") && ok("M2")) tryCatch({ t <- lavTestLRT(FIT$M1, FIT$M2)
  list(chisq_diff = t[2, "Chisq diff"], df_diff = t[2, "Df diff"], p = t[2, "Pr(>Chisq)"]) },
  error = function(e) list(error = conditionMessage(e))) else NULL
cfi <- function(m) if (ok(m)) MODELS[[m]]$cfi.scaled else NA_real_
R1 <- if (is.null(r_av)) NA_character_ else if (r_av$upper < .80) "distinct" else if (r_av$upper < .90) "marginal" else "not distinct"
R2 <- isTRUE(lrt$p < .05) && isTRUE(cfi("M2") - cfi("M1") >= .010)
R6 <- isTRUE(cfi("M2") - cfi("M5") < .005)

# ---- R3: bifactor indices --------------------------------------------------------------------------------
bif <- list(computed = FALSE)
if (ok("M3") && !length(MODELS$M3$improper)) {
  L <- lavInspect(FIT$M3, "std")$lambda[AV, ]; Th <- diag(lavInspect(FIT$M3, "std")$theta)[AV]
  g <- L[, "G"] * key; a <- L[ACC, "sA"] * key[ACC]; v <- L[VAL, "sV"] * key[VAL]; rI <- L[, "RI"] * key
  ecv <- sum(g^2) / (sum(g^2) + sum(a^2) + sum(v^2))
  tot <- sum(g)^2 + sum(a)^2 + sum(v)^2 + sum(rI)^2 + sum(Th)
  om_hs <- function(its, s) { gg <- sum(g[its]); ss <- sum(s); rr <- sum(rI[its])
    ss^2 / (gg^2 + ss^2 + rr^2 + sum(Th[its])) }
  bif <- list(computed = TRUE, ecv = ecv, omega_total = (sum(g)^2 + sum(a)^2 + sum(v)^2) / tot, omega_h = sum(g)^2 / tot,
              omega_hs_access = om_hs(ACC, a), omega_hs_valuing = om_hs(VAL, v), puc = 25 / 45,
              note = "agreement (RI) counted as error, as content omega everywhere in 2b")
  if (sum(g) < 0) bif$note <- paste(bif$note, "; G not oriented as keyed")
} else if (ok("M3")) bif <- list(computed = FALSE, note = paste("M3 improper:", paste(MODELS$M3$improper, collapse = "; ")))
R3 <- isTRUE(bif$computed) && isTRUE(bif$ecv >= .70 && bif$omega_h >= .70 && bif$omega_hs_access < .20 && bif$omega_hs_valuing < .20)

# ---- R4: added value of subscores (Haberman) ------------------------------------------------------------
K <- X; storage.mode(K) <- "double"; K[, REV] <- 7 - K[, REV]
K <- K[complete.cases(K), , drop = FALSE]
prmse <- function(its) {
  s <- rowMeans(K[, its]); x <- rowMeans(K)
  a_s <- psych::alpha(K[, its], warnings = FALSE)$total$raw_alpha
  vs <- var(s); vx <- var(x); cvt <- cov(s, x) - (1 - a_s) * vs * (length(its) / length(AV))
  # x = mean of ten = (5/10) s + (5/10) other: the error of s enters x weighted by 5/10.
  p_x <- cvt^2 / (a_s * vs * vx)
  list(n = nrow(K), alpha = a_s, prmse_subscore = a_s, prmse_total = p_x, adds_value = a_s > p_x)
}
PR <- list(access = prmse(ACC), valuing = prmse(VAL))
R4_any <- PR$access$adds_value || PR$valuing$adds_value
R4_none <- !PR$access$adds_value && !PR$valuing$adds_value

# ---- R5: criterion contrasts -----------------------------------------------------------------------------
score_items <- sf2b_score_items(D)
crit_one <- function(x) {
  base <- SYN$M2
  if (x %in% SINGLE) {
    syn <- c(base, paste0("L_", x, " =~ 1*", x), paste0(x, " ~~ 0*", x), paste0("L_", x, " ~~ 1*L_", x),
             paste0("Acc ~~ ra*L_", x), paste0("Val ~~ rv*L_", x), paste0("RI ~~ 0*L_", x), "d := rv - ra")
    ord <- c(AV, x)
  } else {
    syn <- c(base, sf2b_validity_syntax(x, D, ri = FALSE), paste0("RI ~~ 0*", x))
    syn <- sub(paste0("^S ~~ r_", x, "\\*", x, "$"), paste0("Acc ~~ ra*", x, "\nVal ~~ rv*", x), syn)
    syn <- c(syn, "d := rv - ra")
    if ("maia_12" %in% score_items[[x]]) syn <- c(syn, "maia_notworrying =~ l_maia12*maia_12", "l_maia12^2 < 9")
    ord <- unique(c(AV, score_items[[x]]))
  }
  f <- sf2b_try(sf2b_sem(syn, DAT, ordered = ord))
  if (sf2b_failed(f)) return(data.table(score = x, converged = FALSE, note = sf2b_msg(f)))
  if (!(x %in% SINGLE) && length(sf2b_orientation_v(f, x))) return(data.table(score = x, converged = FALSE, note = "not oriented as keyed"))
  ra <- pe_row(f, "ra"); rv <- pe_row(f, "rv"); d <- pe_row(f, "d")
  data.table(score = x, converged = TRUE, note = if (length(improper(f))) paste(improper(f), collapse = "; ") else "",
             r_access = ra$est, r_access_lower = ra$lower, r_access_upper = ra$upper,
             r_valuing = rv$est, r_valuing_lower = rv$lower, r_valuing_upper = rv$upper,
             d = d$est, d_lower = d$lower, d_upper = d$upper, p = d$p)
}
# validity factor orientation (sf2b_orientation also checks S, which these models do not have)
sf2b_orientation_v <- function(fit, x) { L <- lavInspect(fit, "std")$lambda; its <- score_items[[x]]
  rv <- unlist(lapply(D$validity, `[[`, "reverse"))
  if (sum(L[its, x] * ifelse(its %in% rv, -1, 1)) <= 0) x else character() }
CRIT <- SF2B_PREDICTED$score
sf2b_log("criterion contrasts: ", length(CRIT), " measures on ", SF2B$cores, " workers")
CR <- rbindlist(sf2b_par_lapply(CRIT, crit_one, data = list(SYN = SYN, DAT = DAT, D = D, AV = AV, SINGLE = SINGLE,
  score_items = score_items, pe_row = pe_row, improper = improper, sf2b_orientation_v = sf2b_orientation_v)), fill = TRUE)
CR[converged == TRUE, p_holm := p.adjust(p, "holm")]
CR <- merge(CR, SF2B_PREDICTED[, .(score, label)], by = "score", sort = FALSE)

# practice: MIMIC on current vs never
g_cur <- fifelse(M$practice_group == "current", 1L, fifelse(M$practice_group == "never", 0L, NA_integer_))
keep <- !is.na(g_cur)
DM <- DAT[keep, AV]; DM$g <- g_cur[keep]
syn_p <- c(sub("^Acc ~~ 1\\*Acc$", "Acc ~~ 1*Acc", SYN$M2), "Acc ~ bA*g", "Val ~ bV*g", "dp := bV - bA")
fp <- sf2b_try(sf2b_sem(syn_p, DM, ordered = AV))
PRACTICE <- if (sf2b_failed(fp)) list(converged = FALSE, error = sf2b_msg(fp)) else
  list(converged = TRUE, n_current = sum(DM$g == 1), n_never = sum(DM$g == 0),
       b_access = pe_row(fp, "bA"), b_valuing = pe_row(fp, "bV"), difference = pe_row(fp, "dp"),
       note = "coefficients in residual-SD units of each factor (residual variance fixed at 1), as 07's MIMIC")

R5 <- nrow(CR[converged == TRUE & p_holm < .05 & abs(d) >= .15]) > 0

# ---- verdict ---------------------------------------------------------------------------------------------
verdict <- if (identical(R1, "distinct") && (R4_any || R5)) "two facets" else
  if (identical(R1, "not distinct") || R3 || (R4_none && !R5)) "one score" else "mixed"

# ---- write -----------------------------------------------------------------------------------------------
fit_tab <- rbindlist(lapply(MODELS, function(x) as.data.table(x[setdiff(names(x), "improper")])), fill = TRUE)
fit_tab[, improper := vapply(MODELS, function(x) paste(x$improper, collapse = "; "), "")]
fwrite(fit_tab, sf2b_out("43_fit.csv"))
num <- function(DT) { cols <- names(DT)[vapply(DT, is.numeric, TRUE)]; DT[, (cols) := lapply(.SD, signif, 6), .SDcols = cols]; DT }
fwrite(num(copy(CR)), sf2b_out("43_criteria.csv"))
m6 <- if (ok("M6")) list(r_sfs7_access = pe_row(FIT$M6, "r_sa"), r_sfs7_valuing = pe_row(FIT$M6, "r_sv"),
                          difference = pe_row(FIT$M6, "d_sv_sa"), r_access_valuing = pe_row(FIT$M6, "r_av")) else list(converged = FALSE)
out <- list(
  label = "exploratory, specified 12 December 2026 before the real run; not registered",
  n = nrow(DAT), statements = list(access = ACC, valuing = VAL, reversed = REV, scale_page = c("sf6_36", "sf6_44")),
  models = MODELS, latent_r_access_valuing = r_av, one_vs_two = lrt,
  bifactor = bif, added_value = PR, practice = PRACTICE, sfs7_with_access_and_valuing = m6,
  criteria = list(n = nrow(CR), converged = sum(CR$converged), meeting_R5 = CR[converged == TRUE & p_holm < .05 & abs(d) >= .15, label]),
  rules = list(R1_distinctness = R1, R2_two_preferred_on_fit = R2, R3_essentially_unidimensional = R3,
               R4_access_adds_value = PR$access$adds_value, R4_valuing_adds_value = PR$valuing$adds_value,
               R5_facet_difference = R5, R6_access_not_separable_from_keying = R6),
  verdict = verdict,
  minutes = round(as.numeric(difftime(Sys.time(), T0, units = "mins")), 2))
write_json(out, sf2b_out("43_access_valuing.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null")

f3 <- function(x) if (is.null(x) || is.na(x$est)) "NA" else sprintf("%.3f [%.3f, %.3f]", x$est, x$lower, x$upper)
sf2b_log("M1 CFI ", cfi("M1"), "; M2 CFI ", cfi("M2"), "; M5 CFI ", cfi("M5"), "; LRT p ", signif(lrt$p, 3))
sf2b_log("R1 latent r(Access, Valuing) ", f3(r_av), " -> ", R1)
if (isTRUE(bif$computed)) sf2b_log(sprintf("R3 ECV %.3f, omega_h %.3f, omega_hs Access %.3f, Valuing %.3f -> %s",
                                           bif$ecv, bif$omega_h, bif$omega_hs_access, bif$omega_hs_valuing, R3)) else sf2b_log("R3 not computed: ", bif$note)
sf2b_log(sprintf("R4 PRMSE Access %.3f vs total %.3f; Valuing %.3f vs total %.3f",
                 PR$access$prmse_subscore, PR$access$prmse_total, PR$valuing$prmse_subscore, PR$valuing$prmse_total))
sf2b_log("R5 criteria meeting the rule: ", if (R5) paste(out$criteria$meeting_R5, collapse = ", ") else "none",
         " (", sum(CR$converged), " of ", nrow(CR), " models converged)")
if (isTRUE(PRACTICE$converged)) sf2b_log("practice: Valuing - Access ", f3(PRACTICE$difference))
if (ok("M6")) sf2b_log("SFS-7 with Access ", f3(m6$r_sfs7_access), ", with Valuing ", f3(m6$r_sfs7_valuing))
sf2b_log("R6 Access not separable from keying: ", R6, "; VERDICT: ", verdict)
