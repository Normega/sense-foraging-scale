# 06: R5, the vignettes (Section 5, R5).
#
#   R5a  lm(T2 observed 8 ~ arm + T1 observed 8); the arm coefficient (no-vignette minus
#        vignette) over the T1 SD; equivalence when its 90% CI lies within +/-0.20 (two
#        one-sided tests at alpha .05 each).
#   R5b  a two-group model of the 8 at T2 (vignette vs no-vignette arm): configural,
#        thresholds, loadings by H8's rule with partial invariance (sf2b_run_mg,
#        unchanged). Holds when the loadings step holds, fully or partially.
#   reported  the H1 rule's fit in each arm; the arm difference in the 8's ICC with its
#        bootstrap CI (computed in 02); the arm difference in the agreement factor's mean.
# PREREG readings:
#   - R5a's SD is the T1 observed 8's SD over the participants in the model (both arms);
#     the arm is coded 1 = no vignettes, 0 = vignettes, so a positive d means higher scores
#     without the vignettes.
#   - the agreement factor's mean difference comes from 24's means model (sfr_means_syntax):
#     the loadings-step model (with R5b's releases) plus every latent-response intercept
#     fixed at 0, S's and RI's means free in the no-vignette arm. Only when R5b holds.

# Set Up ---------
## Load libraries ---------
packages <- c("jsonlite", "data.table", "lavaan", "psych", "irr", "MASS")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
for (thispack in packages) {
  library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE)
}

source("study2b/retest/analysis/config.R")
P <- readRDS(sfr_derived("prepared")); D <- P$defs; SC <- P$scores; I8 <- D$sf8
T0 <- Sys.time()

## R5a ---------
r5a <- sfr_tost(SC$sf8_t2, SC$arm01, SC$sf8_t1)
sfr_log(sprintf("R5a: d %.3f, 90%% CI [%.3f, %.3f], TOST p %.4f -> %s", r5a$d, r5a$ci90[1], r5a$ci90[2], r5a$p_tost,
                if (r5a$equivalent) "equivalent" else "not shown equivalent"))

## R5b ---------
arm <- P$meta$arm
inv <- sf2b_run_mg(P$scale_t2, I8, arm, "R5b arms (T2)")
if (!"noninvariant" %in% names(inv$table)) inv$table[, noninvariant := NA]
last <- tail(inv$table, 1)
r5b_holds <- grepl("^loadings", last$step) && isTRUE(!last$noninvariant)
num <- function(DT, k = 4) { cols <- names(DT)[vapply(DT, is.numeric, TRUE)]; DT[, (cols) := lapply(.SD, function(x) round(x, k)), .SDcols = cols]; DT }
fwrite(num(copy(inv$table)), sfr_out("06_r5b_invariance.csv"))
if (!is.null(inv$merges)) fwrite(inv$merges, sfr_out("06_r5b_merges.csv"))

## Reported: H1 in each arm; agreement mean ---------
h1_arm <- lapply(c(vignettes = "vignettes", no_vignettes = "no_vignettes"), function(a) {
  h <- sf2b_h1(P$scale_t2[arm == a, , drop = FALSE], I8, D$reversed)
  if (!h$converged) return(list(converged = FALSE, error = h$error))
  list(converged = TRUE, n = sum(arm == a), supported = h$supported, cfi = h$stats$cfi.scaled, rmsea = h$stats$rmsea.scaled,
       max_residual = h$max_residual, closefit_p = h$closefit_p, omega = h$omega) })
ri_mean <- list(computed = FALSE, note = "R5b did not hold; means not compared")
if (r5b_holds) {
  keep <- !is.na(arm)
  mg <- sf2b_merge_sparse(P$scale_t2[keep, I8, drop = FALSE], arm[keep])
  ncat <- apply(mg$X, 2, function(x) length(unique(x[!is.na(x)])))
  d <- as.data.frame(mg$X); d$.group <- as.character(arm[keep]); d <- d[order(d$.group), ]
  n <- as.integer(table(d$.group)); labs <- names(table(d$.group))
  syn <- c(sfr_means_syntax(I8, ncat, inv$free),
           sprintf("dS := mS_g2 / sqrt((%d + %d * vS_g2) / %d)", n[1], n[2], sum(n)),
           sprintf("dR := mR_g2 / sqrt((%d * vR_g1 + %d * vR_g2) / %d)", n[1], n[2], sum(n)))
  fm <- sf2b_try(sf2b_sem(syn, d, I8, group = ".group", auto.fix.first = FALSE, control = list(iter.max = 3000)))
  if (!sf2b_failed(fm)) {
    pe <- as.data.table(parameterEstimates(fm))
    g <- function(l) { x <- pe[label == l][1]; list(est = x$est, se = x$se, lower = x$ci.lower, upper = x$ci.upper) }
    ri_mean <- list(computed = TRUE, reference = labs[1], group = labs[2], n = as.list(setNames(n, labs)),
                    RI_mean_difference = g("mR_g2"), RI_d = g("dR"), S_mean_difference = g("mS_g2"), S_d = g("dS"),
                    fit = sf2b_fit_stats(fm), released = inv$free)
  } else ri_mean <- list(computed = FALSE, note = paste("means model failed:", sf2b_msg(fm)))
}
r1 <- if (file.exists(sfr_derived("r1"))) readRDS(sfr_derived("r1"))$arm_difference_icc_8 else NULL

dec <- list(
  R5a = c(list(test = "arm coefficient (no-vignette minus vignette) / T1 SD: 90% CI within +/-0.20"), r5a[setdiff(names(r5a), "equivalent")],
          list(holds = r5a$equivalent)),
  R5b = list(test = "the 8 at T2 invariant across arms through the loadings step (H8 rule, partial allowed)", holds = r5b_holds,
             groups = inv$groups, released = inv$free,
             steps = inv$table[, .(step, released, converged, cfi, rmsea, d_cfi, d_rmsea, noninvariant)]),
  reported = list(h1_by_arm = h1_arm, icc_arm_difference = r1, agreement_mean = ri_mean),
  minutes = round(as.numeric(difftime(Sys.time(), T0, units = "mins")), 2))
write_json(dec, sfr_out("06_r5_decision.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null")
saveRDS(dec, sfr_derived("r5"))
print(num(copy(inv$table))[, .(step, released, converged, cfi, rmsea, d_cfi, d_rmsea)])
sfr_log("R5b: ", if (r5b_holds) "holds" else "does not hold")
