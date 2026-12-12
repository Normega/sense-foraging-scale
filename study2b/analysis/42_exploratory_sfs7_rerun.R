# 42: the SFS-7 rerun of Study 2b tests that had been run only on the SFS-8.
#     NOT REGISTERED. Exploratory, specified 12 December 2026 (Duality of Science review
#     of the manuscript, v3nf; Norm's request), after every registered result had been seen.
#
# The SFS-7 is the 8 without U4 (sf2b_07), scored as everywhere else: the mean after
# reverse-scoring, when at least 6 of the 7 are answered (40_exploratory_sfs7_norms.R).
# Each block below is the registered code with the form swapped and nothing else changed,
# so every difference between the two rows is the dropped statement. The SFS-8 is rerun
# beside it in the same code as a reproduction check against the registered outputs.
#
#   H5a  (06) three hierarchical regressions (life satisfaction, PHQ-4, PSS-4): step 1 age,
#        gender, the five FFMQ-15 facets and the eight Brief MAIA-2 subscales; step 2 the
#        form. Supported for an outcome when delta R^2 >= .02 and the step-2 F is significant
#        after Holm across the three.
#   H5b  (06) proportional-odds regression of practice frequency, with spirituality and
#        religiosity added at step 1; the form per SD at step 2; LR test.
#   H3d  (04) the multiple correlation of the form's factor with the four H2 neighbours
#        in one model, R = sqrt(r' Sigma^-1 r), with the registered bootstrap (2,000
#        resamples, seed_boot, percentile CI, failed resamples left out and counted).
#        The registered rule: the CI's upper bound below .80. The H3d model holds Brief
#        MAIA-2 Noticing only, not maia_12, so decision 46's bound does not apply (10).
#   H4   (05) Spearman's rho of the observed form with past-week pause days and with the
#        engaged pause, Holm across the two (the abstract's missing observed SFS-7 rho).
#
# SF2B_BOOT sets the resamples (registered 2,000). Writes output/<mode>/42_*.csv and
# 42_sfs7_rerun.json: aggregates only.

packages <- c("jsonlite", "data.table", "lavaan", "MASS", "parallel")
for (p in packages) library(p, character.only = TRUE, quietly = TRUE, verbose = FALSE)

source("study2b/analysis/config.R")
source("study2b/analysis/sf2b_models.R")
T0 <- Sys.time()
A <- readRDS(sf2b_derived("sf2b")); D <- A$defs; M <- A$meta; S <- A$scores
stopifnot(identical(M$participant, S$participant))
U4 <- "sf2b_07"
stopifnot(U4 %in% D$sf8)
D$sf7 <- setdiff(D$sf8, U4)
S[, sf7 := sf2b_score(A$scale_raw, D$sf7, D$reversed, need = 6L)]
FORMS <- c("sf7", "sf8")

# ---- H5: incremental validity (06, form swapped) --------------------------------------------
FFMQ <- SF2B_MEASURES$ffmq; MAIA <- SF2B_MEASURES$maia
base <- data.table(age = M$age, gender = factor(M$gender3, levels = c("man", "woman", "other")),
                   spiritual = M$spiritual, religious = M$religious, freq_code = M$freq_code)
base <- cbind(base, S[, c(FFMQ, MAIA, FORMS, "lifesat", "phq4_total", "pss4"), with = FALSE])

h5a <- function(form) {
  rows <- rbindlist(lapply(c("lifesat", "phq4_total", "pss4"), function(y) {
    d <- base[, c(y, "age", "gender", FFMQ, MAIA, form), with = FALSE]; d <- d[complete.cases(d)]
    d[, gender := droplevels(gender)]
    m1 <- lm(reformulate(c("age", if (nlevels(d$gender) > 1) "gender", FFMQ, MAIA), y), data = d)
    m2 <- update(m1, as.formula(paste(". ~ . +", form)))
    a <- anova(m1, m2)
    co <- summary(m2)$coefficients[form, ]
    data.table(outcome = y, n = nrow(d), r2_step1 = summary(m1)$r.squared, r2_step2 = summary(m2)$r.squared,
               delta_r2 = summary(m2)$r.squared - summary(m1)$r.squared, F = a$F[2], df1 = a$Df[2], df2 = a$Res.Df[2],
               p = a$`Pr(>F)`[2], b = co[["Estimate"]], beta = co[["Estimate"]] * sd(d[[form]]) / sd(d[[y]]))
  }))
  rows[, p_holm := p.adjust(p, "holm")]
  rows[, supported := delta_r2 >= SF2B$h5_delta_r2 & p_holm < .05]
  rows
}
h5b <- function(form) {
  d <- base[, c("freq_code", "age", "gender", "spiritual", "religious", FFMQ, MAIA, form), with = FALSE]; d <- d[complete.cases(d)]
  d[, `:=`(gender = droplevels(gender), freq = factor(freq_code, levels = 0:4, ordered = TRUE))]
  d[, freq := droplevels(freq)]
  z <- function(x) (x - mean(x)) / sd(x)
  d[, x := z(get(form))]
  f1 <- reformulate(c("age", if (nlevels(d$gender) > 1) "gender", "spiritual", "religious", FFMQ, MAIA), "freq")
  m1 <- MASS::polr(f1, data = d, Hess = TRUE); m2 <- MASS::polr(update(f1, . ~ . + x), data = d, Hess = TRUE)
  lr <- 2 * (as.numeric(logLik(m2)) - as.numeric(logLik(m1)))
  co <- coef(summary(m2))["x", ]
  m0 <- MASS::polr(freq ~ 1, data = d)
  mcf <- function(m) 1 - as.numeric(logLik(m)) / as.numeric(logLik(m0))
  data.table(n = nrow(d), coef_per_sd = co[["Value"]], se = co[["Std. Error"]], odds_ratio_per_sd = exp(co[["Value"]]),
             or_lower = exp(co[["Value"]] - qnorm(.975) * co[["Std. Error"]]), or_upper = exp(co[["Value"]] + qnorm(.975) * co[["Std. Error"]]),
             lr_chisq = lr, p = pchisq(lr, 1, lower.tail = FALSE), mcfadden_r2_step1 = mcf(m1), mcfadden_r2_step2 = mcf(m2),
             supported = co[["Value"]] > 0 && pchisq(lr, 1, lower.tail = FALSE) < .05)
}
H5A <- rbindlist(lapply(FORMS, function(f) cbind(form = f, h5a(f))))
H5B <- rbindlist(lapply(FORMS, function(f) cbind(form = f, h5b(f))))

# ---- H4: observed rho with the two pause criteria (05, form swapped) -----------------------
h4 <- function(form) {
  a <- sf2b_r_ci(S[[form]], S$crit_pause_days, "spearman")
  b <- sf2b_r_ci(S[[form]], S$engaged_pause, "spearman")
  holm <- p.adjust(c(a$p, b$p), "holm")
  list(pause_days = c(a, p_holm = holm[1]), engaged_pause = c(b, p_holm = holm[2]))
}
H4 <- setNames(lapply(FORMS, h4), FORMS)

# ---- H3d: multiple correlation with the four neighbours (04, form swapped) -----------------
score_items <- sf2b_score_items(D)
DAT <- as.data.frame(A$scale_raw)
for (k in names(A$val_items)) if (k != "past_week") DAT <- cbind(DAT, A$val_items[[k]])
rownames(DAT) <- NULL
h3d_model <- function(form) {
  items <- D[[form]]
  list(syn = c(sf2b_scale_syntax(items), sf2b_validity_syntax(SF2B_H2, D, ri_free = FALSE)),
       ord = unique(c(items, unlist(score_items[SF2B_H2]))), items = items)
}
mult_r <- function(C) { r <- C["S", SF2B_H2]; Sig <- C[SF2B_H2, SF2B_H2]
  v <- tryCatch(drop(t(r) %*% solve(Sig, r)), error = function(e) NA_real_); if (is.na(v) || v < 0) NA_real_ else sqrt(v) }
h3d_point <- function(form) {
  m <- h3d_model(form)
  f <- sf2b_try(sf2b_sem(m$syn, DAT, ordered = m$ord))
  if (sf2b_failed(f)) return(list(converged = FALSE, error = sf2b_msg(f)))
  bad <- sf2b_orientation(f, m$items, SF2B_H2, D)
  C <- lavInspect(f, "cor.lv")
  list(converged = TRUE, orientation_bad = bad, R = mult_r(C), r_with_each = as.list(C["S", SF2B_H2]), fit = sf2b_fit_stats(f))
}
H3D <- setNames(lapply(FORMS, h3d_point), FORMS)

B <- SF2B$boot_h3d
idx <- sf2b_boot_indices(nrow(DAT), B, SF2B$seed_boot)   # the registered resamples, the same for both forms
m7 <- h3d_model("sf7")
sf2b_log("H3d bootstrap (SFS-7): ", B, " resamples on ", SF2B$cores, " workers")
boot7 <- unlist(sf2b_par_lapply(idx, function(ix) {
  f <- sf2b_try(sf2b_sem(m7$syn, DAT[ix, , drop = FALSE], ordered = m7$ord, fast = TRUE))
  if (sf2b_failed(f)) return(NA_real_)
  C <- lavInspect(f, "cor.lv"); r <- C["S", h2]; Sig <- C[h2, h2]
  v <- tryCatch(drop(t(r) %*% solve(Sig, r)), error = function(e) NA_real_)
  if (is.na(v) || v < 0) NA_real_ else sqrt(v)
}, data = list(m7 = m7, DAT = DAT, h2 = SF2B_H2)))
ci7 <- unname(quantile(boot7, c(.025, .975), na.rm = TRUE))
H3D$sf7$bootstrap <- list(resamples = B, failed = sum(is.na(boot7)), lower = ci7[1], upper = ci7[2],
                          holds = isTRUE(ci7[2] < .80), rule = "bootstrap 95% CI upper bound < .80 (H3d, as registered for the 8)")

# ---- outputs (aggregates only) ---------------------------------------------------------------
num <- function(DT) { cols <- names(DT)[vapply(DT, is.numeric, TRUE)]; DT[, (cols) := lapply(.SD, signif, 6), .SDcols = cols]; DT }
fwrite(num(copy(H5A)), sf2b_out("42_h5a.csv")); fwrite(num(copy(H5B)), sf2b_out("42_h5b.csv"))
fwrite(data.table(resample = seq_along(boot7), R = boot7), sf2b_out("42_h3d_bootstrap_sf7.csv"))
out <- list(
  label = "exploratory, specified 12 December 2026; not registered",
  n_scored = list(sf7 = sum(!is.na(S$sf7)), sf8 = sum(!is.na(S$sf8))),
  H5a = list(sf7 = list(holds = any(H5A[form == "sf7", supported]), rows = H5A[form == "sf7"]),
             sf8_reproduction = list(holds = any(H5A[form == "sf8", supported]), rows = H5A[form == "sf8"])),
  H5b = list(sf7 = H5B[form == "sf7"], sf8_reproduction = H5B[form == "sf8"]),
  H3d = H3D, H4 = H4,
  minutes = round(as.numeric(difftime(Sys.time(), T0, units = "mins")), 2))
write_json(out, sf2b_out("42_sfs7_rerun.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null")
sf2b_log("H5a SFS-7: ", paste(sprintf("%s dR2 %.4f p_holm %.3g", H5A[form == "sf7", outcome], H5A[form == "sf7", delta_r2], H5A[form == "sf7", p_holm]), collapse = "; "))
sf2b_log("H5b SFS-7: OR/SD ", signif(H5B[form == "sf7", odds_ratio_per_sd], 4), ", p ", signif(H5B[form == "sf7", p], 3))
sf2b_log("H3d SFS-7: R ", signif(H3D$sf7$R, 4), " [", signif(ci7[1], 4), ", ", signif(ci7[2], 4), "], failed ", sum(is.na(boot7)),
         "; SFS-8 reproduction R ", signif(H3D$sf8$R, 4))
sf2b_log("H4 SFS-7: rho pause days ", signif(H4$sf7$pause_days$r, 4), "; engaged pause ", signif(H4$sf7$engaged_pause$r, 4))
