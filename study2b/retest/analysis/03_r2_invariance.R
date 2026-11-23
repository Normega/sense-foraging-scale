# 03: R2, longitudinal invariance of the 8 (Section 5, R2), and the latent retest
# correlation of S reported under R1.
#
#   model     two occasions of the 8: S1 and S2 correlate freely; RI1 and RI2 load 1 on
#             their occasion's unrecoded statements, correlated with each other,
#             orthogonal to S1 and S2; each statement's residuals correlate across
#             occasions (sfr_long_syntax in sfr_models.R)
#   steps     configural, thresholds, loadings (Wu & Estabrook 2016), H8's rule (non-
#             invariant when delta scaled CFI < -.010 AND delta scaled RMSEA > .015), up
#             to four items released, best CFI first; categories with fewer than five
#             answers at either occasion merged toward the centre
#   R2        holds when the loadings step holds (fully or partially), vignette arm
#   reported  the same in both arms pooled
# PREREG: the latent retest correlation of S is S1 ~~ S2 (standardized) in the last
# step that held (the loadings step when R2 holds), with its delta-method 95% CI.

# Set Up ---------
## Load libraries ---------
packages <- c("jsonlite", "data.table", "lavaan", "psych", "irr", "MASS")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
for (thispack in packages) {
  library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE)
}

source("study2b/retest/analysis/config.R")
P <- readRDS(sfr_derived("prepared")); D <- P$defs; I8 <- D$sf8
T0 <- Sys.time()

runs <- list(vignettes = P$meta$arm == "vignettes", pooled = rep(TRUE, nrow(P$meta)))
RES <- sfr_par_lapply(names(runs), function(k) {
  w <- runs[[k]]
  sfr_run_long(P$scale_t1[w, I8, drop = FALSE], P$scale_t2[w, I8, drop = FALSE], I8, paste0("R2 ", k))
}, data = list(runs = runs, P = P, I8 = I8), cores = min(2L, SF2B$cores))
names(RES) <- names(runs)
steps <- rbindlist(lapply(names(RES), function(k) cbind(sample = k, RES[[k]]$table)), fill = TRUE)
num <- function(DT, k = 4) { cols <- names(DT)[vapply(DT, is.numeric, TRUE)]; DT[, (cols) := lapply(.SD, function(x) round(x, k)), .SDcols = cols]; DT }
fwrite(num(copy(steps)), sfr_out("03_r2_invariance.csv"))
mer <- rbindlist(lapply(RES, `[[`, "merges"), fill = TRUE)
if (nrow(mer)) fwrite(mer, sfr_out("03_r2_merges.csv"))

out <- lapply(RES, function(r) list(n = r$n, holds_through_loadings = r$holds_through_loadings, last_step_held = r$last_step_held,
                                    released = r$free, latent_retest_r = as.list(r$latent_retest_r),
                                    steps = r$table[, .(step, released, converged, cfi, rmsea, d_cfi, d_rmsea,
                                                        noninvariant = if ("noninvariant" %in% names(r$table)) noninvariant else NA)]))
dec <- list(R2 = c(list(test = "vignette arm: the 8 invariant across occasions through the loadings step (H8 rule, partial allowed)",
                        holds = isTRUE(RES$vignettes$holds_through_loadings)), out$vignettes),
            pooled = out$pooled, minutes = round(as.numeric(difftime(Sys.time(), T0, units = "mins")), 2))
write_json(dec, sfr_out("03_r2_decision.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null")
saveRDS(dec, sfr_derived("r2"))
print(num(copy(steps))[, .(sample, step, released, converged, cfi, rmsea, d_cfi, d_rmsea)])
sfr_log("R2: ", if (dec$R2$holds) "holds" else "does not hold", "; latent retest r (vignette arm) ",
        round(RES$vignettes$latent_retest_r[["est"]], 3), " [", round(RES$vignettes$latent_retest_r[["lower"]], 3), ", ",
        round(RES$vignettes$latent_retest_r[["upper"]], 3), "]")
