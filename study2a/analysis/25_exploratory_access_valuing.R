# 25: the Access-Valuing latent correlation of 13, written to a file.
# EXPLORATORY, NOT REGISTERED.
#
# Not part of the filed registration (osf.io/vt7gn). Specified on 30 November 2026
# (decision party on the simulated peer review, card EO1), after every registered analysis
# of 2a and 2b had been seen. 13_access_valuing.R (exploratory, 31 October 2026) printed
# the latent correlation of Study 1's Access and Valuing factors in 2a, .793 [.738, .847],
# and wrote no file; 22_report_data.R carries it (and 13's CFIs, .943 two factors, .911
# one) as typed constants, and the manuscript plan cites it as .79. This refits 13's models
# unchanged and writes them.
#
# The trial's 10-statement Access + Valuing form in Study 1 wording: four statements in the
# scale (sf2a_01, 02, 03, 27 = sf6_9, sf6_36, sf6_35, sf6_44), six at the end of the
# session. Access = sf6_35, sf6_36, sf6_9, sf6_8, sf6_7; Valuing = sf6_12, sf6_18, sf6_11,
# sf6_27, sf6_44 (sf6_35, sf6_36 and sf6_44 reverse-keyed, entered unrecoded).
#   two factors  Access and Valuing (variances 1, loadings free, correlated) plus the
#                random-intercept agreement factor (loadings 1 on all ten, variance free,
#                uncorrelated with both); the Access-Valuing covariance is the latent
#                correlation, with its Wald 95% CI
#   one factor   one content factor plus the same agreement factor
#   test         lavTestLRT(one, two), the scaled difference test
#   observed     Pearson r of the keyed subscale means (13's: 7 - x on the reversed three)
# Settings as 13 (sf2a_sem): ordinal items, WLSMV, theta, missing = "pairwise"; no
# covariates, so conditional.x does not arise. Writes aggregates only:
#   output/real/25_access_valuing.csv, 25_fit.csv, 25_exploratory_access_valuing.json
# Run from the repo root:  SF2A_MODE=real Rscript study2a/analysis/25_exploratory_access_valuing.R

# Set Up ---------
## Load libraries ---------
packages <- c("jsonlite", "data.table", "lavaan")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
for (thispack in packages) {
  library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE)
}

## Settings: 13's data and models, unchanged ---------
source("study2a/analysis/config.R")
source("study2a/analysis/sf2a_models.R")
stopifnot(SF2A$mode == "real")
T0 <- Sys.time()
A <- readRDS(sf2a_derived("sf2a"))
X <- cbind(A$items_raw[, c("sf2a_01", "sf2a_02", "sf2a_03", "sf2a_27")], A$end)
colnames(X)[1:4] <- c("sf6_9", "sf6_36", "sf6_35", "sf6_44")
acc <- c("sf6_35", "sf6_36", "sf6_9", "sf6_8", "sf6_7"); val <- c("sf6_12", "sf6_18", "sf6_11", "sf6_27", "sf6_44")
it <- c(acc, val); X <- as.data.frame(X[, it])
REV <- c("sf6_35", "sf6_36", "sf6_44")
ri <- c(paste0("RI =~ ", paste0("1*", it, collapse = " + ")), "RI ~~ RI")
m2 <- c(paste0("Acc =~ NA*", paste(acc, collapse = " + ")), paste0("Val =~ NA*", paste(val, collapse = " + ")),
        "Acc ~~ 1*Acc", "Val ~~ 1*Val", "Acc ~~ r_av*Val", ri, "RI ~~ 0*Acc + 0*Val")
m1 <- c(paste0("SF =~ NA*", paste(it, collapse = " + ")), "SF ~~ 1*SF", ri, "RI ~~ 0*SF")

## Fit ---------
f2 <- sf2a_sem(m2, X, ordered = it); f1 <- sf2a_sem(m1, X, ordered = it)
stopifnot(lavInspect(f2, "converged"), lavInspect(f1, "converged"))
# Both factors oriented as keyed (the correlation's sign depends on it).
Ls <- lavInspect(f2, "std")$lambda; k <- ifelse(it %in% REV, -1, 1); names(k) <- it
# 13's free-loading factors take their sign from the first statement, and Access's first
# (sf6_35) is reverse-keyed, so lavaan returns Access reversed and the covariance as -.793
# (13 printed it so; 22 types it in as +.793). Each factor is put back in its keyed
# direction here: the estimate and CI are multiplied by the product of the two signs.
sgn <- c(Acc = sign(sum(Ls[acc, "Acc"] * k[acc])), Val = sign(sum(Ls[val, "Val"] * k[val])))
stopifnot(all(sgn != 0)); flip <- prod(sgn)
FI <- c("ntotal", "chisq.scaled", "df", "pvalue.scaled", "cfi.scaled", "tli.scaled", "rmsea.scaled",
        "rmsea.ci.lower.scaled", "rmsea.ci.upper.scaled", "srmr")
fits <- rbind(data.table(model = "two factors (Access, Valuing) + RI", t(fitMeasures(f2, FI))),
              data.table(model = "one factor + RI", t(fitMeasures(f1, FI))))
pe <- as.data.table(parameterEstimates(f2))[label == "r_av"]
ci <- sort(c(pe$ci.lower, pe$ci.upper) * flip)
pe[, `:=`(est = est * flip, ci.lower = ci[1], ci.upper = ci[2])]
lrt <- lavTestLRT(f1, f2)
K <- X; for (v in REV) K[[v]] <- 7 - K[[v]]
sa <- rowMeans(K[, acc], na.rm = TRUE); sv <- rowMeans(K[, val], na.rm = TRUE)
ok <- complete.cases(sa, sv); ct <- cor.test(sa[ok], sv[ok])
av <- data.table(quantity = c("latent r, Access-Valuing (two factors + RI)", "observed r, keyed subscale means"),
                 n = c(lavInspect(f2, "ntotal"), sum(ok)), est = c(pe$est, unname(ct$estimate)), se = c(pe$se, NA_real_),
                 ci_lower = c(pe$ci.lower, ct$conf.int[1]), ci_upper = c(pe$ci.upper, ct$conf.int[2]))
lrt_out <- data.table(chisq_diff = lrt[2, "Chisq diff"], df_diff = lrt[2, "Df diff"], p = lrt[2, "Pr(>Chisq)"])
loads <- data.table(item = it, factor = ifelse(it %in% acc, "Access", "Valuing"), reversed = it %in% REV,
                    keyed_content = ifelse(it %in% acc, Ls[it, "Acc"] * sgn[["Acc"]], Ls[it, "Val"] * sgn[["Val"]]) * k[it], agreement = Ls[it, "RI"])

## Write ---------
num <- function(DT, d = 4) { cols <- names(DT)[vapply(DT, is.numeric, TRUE)]; DT[, (cols) := lapply(.SD, function(x) round(x, d)), .SDcols = cols]; DT }
fwrite(num(copy(av)), sf2a_out("25_access_valuing.csv")); fwrite(num(copy(fits)), sf2a_out("25_fit.csv"))
write_json(list(
  analysis = "25: 13's Access-Valuing latent correlation, refitted unchanged and written. EXPLORATORY, NOT REGISTERED (osf.io/vt7gn does not include it); specified 30 November 2026 after every registered analysis had been seen (decision party on the simulated peer review, card EO1).",
  source = "13_access_valuing.R (printed only); 22_report_data.R types it in as s2a_r = .793 [.738, .847], s2a_cfi2 = .943, s2a_cfi1 = .911.",
  access_valuing = num(copy(av)), fit = num(copy(fits)), lrt_one_vs_two = num(copy(lrt_out)),
  orientation = "lavaan returns Access reversed (its first statement, sf6_35, is reverse-keyed): raw covariance -.793; reported in the keyed direction.",
  raw_factor_signs = as.list(sgn), loadings = num(copy(loads)),
  minutes = round(as.numeric(difftime(Sys.time(), T0, units = "mins")), 1)),
  sf2a_out("25_exploratory_access_valuing.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null")
print(num(copy(av), 3)); print(num(copy(fits), 3)); print(num(copy(lrt_out), 4)); print(num(copy(loads), 3))
sf2a_log("25 done in ", round(as.numeric(difftime(Sys.time(), T0, units = "mins")), 1), " min")
