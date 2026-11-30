# 24: the 7 (and the 8) under Study 2b's H1 model and rule, in Study 2a's answers.
# EXPLORATORY, NOT REGISTERED.
#
# Not part of either filed registration (osf.io/vt7gn, osf.io/d4a5u). Specified on 30
# November 2026 (decision party on the simulated peer review, card ED9), after every
# registered analysis of 2a and 2b, 2b's 10-35 and the retest had been seen. The 7 (the 8
# without U4, sf2b_07) is the recommended form; this describes it in the sample its
# statements were chosen from.
#
# IN-SAMPLE, SO OPTIMISTIC. The 8 was selected on these 500 participants' answers (09, 12,
# 17-21; U4 swapped in on 2 November from these data), so every fit, loading and
# reliability below is flattered by that selection. Study 2b's fits are the honest ones.
#
# Each 2b statement is mapped to its 2a column by sf2a_id in study2b/materials/
# sf2b-scale.json (checked against the source ids and the keying of 2a's definition, and
# against 34's mapping). The same answers, the same 1-6 scale; the 2a wording is 2b's (34
# checked it).
#   H1   sf2b_h1() from study2b/analysis/sf2b_models.R, unchanged, on 2a's raw answers to
#        the form: one content factor (variance 1, loadings free) plus the random-intercept
#        agreement factor (loadings 1 on the unrecoded statements, variance free,
#        uncorrelated with S). It returns fit, the largest absolute residual correlation
#        (cor.bentler) and its pair, the omega and loading changes when that residual is
#        freed, the uSRMR close-fit test, content omega (2b's formula: agreement and
#        residuals count as error) and the three rule components (CFI >= .95; local fit:
#        largest residual <= .10, or freeing it moves omega < .03 and every loading
#        < .05; close fit p > .05). The thresholds are 2b's config.R values.
#   omega_G  for comparison with 21: the content share of the keyed sum from 12's G model
#        of all 58 statements (21's set_omega, unchanged). This is the ".84" reported for
#        the 8 in the manuscript plan (21_forms.csv omega_content .838); 2b's formula on
#        the form's own model gives a different number, and both are written.
#   alpha    coefficient alpha of the keyed answers (21's alpha_fast: pairwise covariances).
#   loadings standardized content loadings, keyed; the minimum.
# Settings as 2b's H1: ordinal items, WLSMV, theta, missing = "pairwise",
# conditional.x = FALSE (sf2b_sem). Writes aggregates only:
#   output/real/24_sfs7_fit.csv, 24_loadings.csv, 24_exploratory_sfs7_fit.json
# Run from the repo root:  SF2A_MODE=real Rscript study2a/analysis/24_exploratory_sfs7_fit.R

# Set Up ---------
## Load libraries ---------
packages <- c("jsonlite", "data.table", "lavaan")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
for (thispack in packages) {
  library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE)
}

## Settings: 2a's data, 2b's H1 functions ---------
source("study2a/analysis/config.R")
source("study2a/analysis/sf2a_models.R")
stopifnot(SF2A$mode == "real")
# 2b's model helpers and thresholds (sf2b_h1, sf2b_omega, SF2B$h1_*); its mode is not used.
source("study2b/analysis/config.R")
source("study2b/analysis/sf2b_models.R")
T0 <- Sys.time()
A <- readRDS(sf2a_derived("sf2a")); def <- A$definition; X <- A$items_raw; K <- A$items_keyed
F12 <- readRDS(sf2a_derived("followup12"))

## The 2b statements in 2a's columns ---------
s2b <- fromJSON("study2b/materials/sf2b-scale.json", simplifyVector = FALSE)
meta <- rbindlist(lapply(s2b$items, function(i) data.table(item = i$id, source = i$source, sf2a_id = i$sf2a_id %||% NA_character_,
                                                         reversed = isTRUE(i$reverse_keyed))))
I8 <- unlist(s2b$scoring$sf8); U4 <- "sf2b_07"
FORMS <- list(sf8 = I8, sf7 = setdiff(I8, U4))
stopifnot(length(FORMS$sf7) == 7, U4 %in% I8, meta[item == U4, source] == "U4")
id2a <- setNames(meta$sf2a_id, meta$item)[I8]
stopifnot(!anyNA(id2a), all(id2a %in% def$items),
          identical(unname(def$source[id2a]), meta$source[match(I8, meta$item)]),          # same statement
          identical(unname(id2a %in% def$reversed), meta$reversed[match(I8, meta$item)]))  # same keying
REV <- meta[reversed == TRUE, item]
X8 <- as.matrix(X[, unname(id2a)]); colnames(X8) <- I8; storage.mode(X8) <- "double"
K8 <- as.matrix(K[, unname(id2a)]); colnames(K8) <- I8
stopifnot(all(X8 %in% c(1:6, NA)))

## 21's comparison quantities, unchanged ---------
L <- lavInspect(F12$G, "std")$lambda[def$items, c("G", "RI", "W")]; s_all <- ifelse(def$items %in% def$reversed, -1, 1)
if (sum(s_all * L[, "G"]) < 0) L[, "G"] <- -L[, "G"]
set_omega <- function(set) { s <- ifelse(set %in% def$reversed, -1, 1); l <- L[set, , drop = FALSE]
  g <- sum(s * l[, "G"])^2; a <- sum(s * l[, "RI"])^2; w <- sum(s * l[, "W"])^2; e <- sum(1 - rowSums(l^2))
  c(content = g / (g + a + w + e), agreement = a / (g + a + w + e)) }
alpha_fast <- function(Z) { S <- cov(Z, use = "pairwise.complete.obs"); k <- ncol(S); k / (k - 1) * (1 - sum(diag(S)) / sum(S)) }

## H1 on each form ---------
fit_rows <- list(); load_rows <- list(); H <- list()
for (fm in names(FORMS)) {
  items <- FORMS[[fm]]
  h <- sf2b_h1(X8[, items], items, REV); H[[fm]] <- h
  stopifnot(h$converged)
  fs <- h$stats; ld <- h$loadings
  if (sum(ld$keyed_content) < 0) stop("content factor not oriented as keyed: ", fm)
  og <- set_omega(unname(id2a[items]))
  fit_rows[[fm]] <- data.table(form = fm, k = length(items), n = lavInspect(h$fit, "nobs"),
    chisq = fs$chisq.scaled, df = fs$df, p = fs$pvalue.scaled, cfi = fs$cfi.scaled, tli = fs$tli.scaled,
    rmsea = fs$rmsea.scaled, rmsea_lo = fs$rmsea.ci.lower.scaled, rmsea_hi = fs$rmsea.ci.upper.scaled, srmr = fs$srmr,
    max_residual = h$max_residual, max_residual_pair = h$max_residual_pair, d_omega = h$d_omega, d_lambda = h$d_lambda,
    usrmr = h$usrmr, usrmr_lo = h$usrmr_ci[1], usrmr_hi = h$usrmr_ci[2], closefit_p = h$closefit_p,
    cfi_ok = h$cfi_ok, local_ok = h$local_ok, close_ok = h$close_ok, h1_rule_met = h$supported,
    omega_h1 = h$omega, omega_G = og[["content"]], agreement_share_G = og[["agreement"]], alpha = alpha_fast(K8[, items]),
    min_keyed_loading = min(ld$keyed_content), min_loading_item = ld$item[which.min(ld$keyed_content)],
    max_keyed_loading = max(ld$keyed_content), ri_variance = h$ri_variance, ri_p = h$ri_p, ri_share = h$ri_share)
  load_rows[[fm]] <- cbind(form = fm, ld[, .(item, source = meta$source[match(item, meta$item)], sf2a_id = id2a[item],
                                             reversed = item %in% REV, keyed_content, agreement, residual_variance)])
}
fits <- rbindlist(fit_rows); loads <- rbindlist(load_rows)

## Write ---------
num <- function(DT, k = 4) { cols <- names(DT)[vapply(DT, is.numeric, TRUE)]; DT[, (cols) := lapply(.SD, function(x) round(x, k)), .SDcols = cols]; DT }
fwrite(num(copy(fits)), sf2a_out("24_sfs7_fit.csv")); fwrite(num(copy(loads)), sf2a_out("24_loadings.csv"))
write_json(list(
  analysis = "24: the 7 and the 8 under Study 2b's H1 model and rule in Study 2a's answers. EXPLORATORY, NOT REGISTERED (neither osf.io/vt7gn nor osf.io/d4a5u includes it); specified 30 November 2026 after every registered analysis had been seen (decision party on the simulated peer review, card ED9). In-sample: the statements were selected on these data, so fit is optimistic.",
  mapping = as.list(id2a), h1_thresholds = list(cfi = SF2B$h1_cfi, resid = SF2B$h1_resid, d_omega = SF2B$h1_d_omega,
                                                 d_lambda = SF2B$h1_d_lambda, closefit_alpha = SF2B$h1_closefit_alpha),
  omega_note = "omega_h1 is 2b's formula on the form's own H1 model (sf2b_omega); omega_G is 21's content share from 12's G model of all 58 statements (the .838 in 21_forms.csv for the 8).",
  fit = num(copy(fits)), loadings = num(copy(loads)),
  minutes = round(as.numeric(difftime(Sys.time(), T0, units = "mins")), 1)),
  sf2a_out("24_exploratory_sfs7_fit.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null")
print(t(num(copy(fits), 3)))
print(num(copy(loads), 3))
sf2a_log("24 done in ", round(as.numeric(difftime(Sys.time(), T0, units = "mins")), 1), " min")
