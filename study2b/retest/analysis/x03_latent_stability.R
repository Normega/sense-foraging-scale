# x03: latent retest correlations of the scale (the 7 and the 8) and of FFMQ Observing, and
# their difference. EXPLORATORY, NOT REGISTERED.
#
# Not part of the filed registration (osf.io/cjgv8) and not in its list of reported
# analyses. Specified on 30 November 2026 (decision party on the simulated peer review,
# card ED5), after every registered analysis of the follow-up (and x01, x02) had been seen.
# The observed ICCs (02_icc.csv, pooled) are the 7 .77 [.71, .81] and Observing .52 [.42,
# .60]. Reviewers noted that Observing has three items, so its lower ICC may be test length
# (Spearman-Brown to seven items gives about .72). Norm's rule: the paper keeps "more
# stable" only if Observing's latent retest correlation is lower than the scale's.
#
# The scale's latent retest correlation already reported is R2's: S1 ~~ S2 at the loadings
# step of 03_r2_invariance.R, the 8, vignette arm .818 [.751, .885] (03_r2_decision.json,
# 09_decisions.csv; pooled .838 [.792, .884]). That is the ".82" of the plan.
#
# Model (one per form and sample): R2's two-occasion model at its loadings step
# (sfr_long_syntax in sfr_models.R, unchanged: S1, S2 on the form's statements; RI1, RI2
# load 1 on their occasion's unrecoded statements, correlated with each other, orthogonal to
# S; thresholds and loadings equal across occasions, T2 latent-response intercepts and
# residual variances free, S2's variance free; each statement's residuals correlated across
# occasions), plus the same two-occasion structure for Observing's three items (O1 at the
# first occasion, inside the full FFMQ-15; O2 at the second, alone): thresholds and
# loadings equal across occasions, T2 intercepts and residual variances free, O2's variance
# free, each item's residuals correlated across occasions. O1 and O2 are orthogonal to RI1
# and RI2 (Observing is on another response scale; the agreement factor loads only on the
# scale's statements); S1, S2, O1, O2 correlate freely. Defined parameters:
#   rS := cov(S1, S2) / sqrt(var S2)   (var S1 = 1)
#   rO := cov(O1, O2) / sqrt(var O2)   (var O1 = 1)
#   d  := rS - rO, with its delta-method 95% CI.
# Beside it: each part fitted alone (the scale's model is exactly 03's; for the 8 it must
# reproduce 03's latent retest r), and Observing's own invariance sequence (configural,
# thresholds, loadings; H8's rule; no releases, reported only).
# Identification: three ordinal items per occasion with equal loadings and thresholds.
# Checked per fit: degrees of freedom, every free parameter with a finite SE, the
# parameter covariance matrix's smallest eigenvalue relative to its largest, a second fit
# from lavaan's "simple" starts (same fmin and same rS, rO = identified), lavaan's
# post.check (negative variances), and every standardized factor correlation inside [-1, 1].
# Settings as registered: ordinal items, WLSMV, theta, missing = "pairwise",
# conditional.x = FALSE (sf2b_sem). Sparse categories (< 5 answers at either occasion)
# merged toward the centre, the same merge at both occasions (sfr_merge_sparse_long; the
# centre is 3.5 for the 1-6 scale and 3 for Observing's 1-5).
# Samples: pooled (n = 296), vignette arm (147), no-vignette arm (149).
# Bootstrap: percentile 95% CI of rS, rO and d, the joint model refitted in each resample
# of people (merges redone in each), for every form and sample; SFR_X03_BOOT resamples
# (default 1000), seed 2026113005. A resample whose fit fails or is improper (a
# standardized correlation outside [-1, 1]) is left out and counted.
# Writes aggregates only:
#   output/real/x03_latent_stability.csv     rS, rO, d (delta method and bootstrap), fit, checks
#   output/real/x03_observing_invariance.csv Observing's invariance steps, per sample
#   output/real/x03_merges.csv               categories merged
#   output/real/x03_latent_stability.json
# Run from the repo root:  SFR_MODE=real Rscript study2b/retest/analysis/x03_latent_stability.R

# Set Up ---------
## Load libraries ---------
packages <- c("jsonlite", "data.table", "lavaan")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
for (thispack in packages) {
  library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE)
}

## Settings ---------
source("study2b/retest/analysis/config.R")
stopifnot(SFR$mode == "real")
T0 <- Sys.time()
P <- readRDS(sfr_derived("prepared")); D <- P$defs
I8 <- D$sf8; I7 <- setdiff(I8, SFR$u4); OB <- SFR$observing
FORMS <- list(sfs8 = I8, sfs7 = I7)
stopifnot(identical(rownames(P$scale_t1), rownames(P$obs_t1)), identical(rownames(P$scale_t2), rownames(P$obs_t2)),
          identical(rownames(P$scale_t1), rownames(P$scale_t2)), identical(colnames(P$obs_t1), OB), identical(colnames(P$obs_t2), OB))
SAMPLES <- list(pooled = rep(TRUE, nrow(P$meta)), vignettes = P$meta$arm == "vignettes", no_vignettes = P$meta$arm == "no_vignettes")
B <- as.integer(Sys.getenv("SFR_X03_BOOT", "1000"))
SEED <- 2026113005

## Syntax ---------
# Observing's two-occasion block: sfr_long_syntax's structure without the agreement factor.
obs_long_syntax <- function(items, ncat, step) {
  lev <- match(step, SF2B_INV_STEPS)
  v <- function(i, t) paste0(i, "_", t)
  s <- character()
  for (t in 1:2) {
    terms <- vapply(items, function(i) paste0(if (lev >= 3) paste0("lo_", i) else paste0("lo_", i, "_", t), "*", v(i, t)), "")
    s <- c(s, paste0("O", t, " =~ ", paste(terms, collapse = " + ")))
  }
  for (i in items) {
    thr_eq <- lev >= 2
    for (t in 1:2) for (k in seq_len(ncat[[i]] - 1))
      s <- c(s, paste0(v(i, t), " | ", if (thr_eq) paste0("to_", i, "_", k) else paste0("to_", i, "_", t, "_", k), "*t", k))
    can_free <- thr_eq && ncat[[i]] >= 3
    s <- c(s, paste0(v(i, 1), " ~ 0*1"), paste0(v(i, 1), " ~~ 1*", v(i, 1)),
           paste0(v(i, 2), if (can_free) " ~ NA*1" else " ~ 0*1"),
           paste0(v(i, 2), if (can_free) " ~~ NA*" else " ~~ 1*", v(i, 2)),
           paste0(v(i, 1), " ~~ ", v(i, 2)))
  }
  c(s, "O1 ~~ 1*O1", if (lev >= 3) "O2 ~~ NA*O2 + vO2*O2" else "O2 ~~ 1*O2 + vO2*O2", "O1 ~~ cO*O2", "O1 ~ 0*1", "O2 ~ 0*1")
}
# The scale's block: 03's syntax at the loadings step, with S2's variance labelled.
scale_long_syntax <- function(items, ncat) {
  s <- strsplit(sfr_long_syntax(items, ncat, "loadings"), "\n", fixed = TRUE)[[1]]
  w <- which(s == "S2 ~~ NA*S2"); stopifnot(length(w) == 1); s[w] <- "S2 ~~ NA*S2 + vS2*S2"
  stopifnot(sum(s == "S1 ~~ rS*S2") == 1)
  s
}
joint_syntax <- function(items, ncatS, ncatO, part = c("joint", "scale", "obs")) {
  part <- match.arg(part)
  sS <- scale_long_syntax(items, ncatS); sO <- obs_long_syntax(OB, ncatO, "loadings")
  defS <- "rS_std := rS / sqrt(vS2)"; defO <- "rO_std := cO / sqrt(vO2)"
  switch(part,
    scale = c(sS, defS),
    obs   = c(sO, defO),
    joint = c(sS, sO, "S1 ~~ O1", "S1 ~~ O2", "S2 ~~ O1", "S2 ~~ O2",
              "RI1 ~~ 0*O1", "RI1 ~~ 0*O2", "RI2 ~~ 0*O1", "RI2 ~~ 0*O2",
              defS, defO, "d_SO := rS_std - rO_std"))
}

## Data for one sample and form ---------
# Rows: anyone with at least one answer to the form at both occasions (03's rule) or to
# Observing at both occasions; pairwise missing does the rest.
build <- function(w, items) {
  S1 <- P$scale_t1[w, items, drop = FALSE]; S2 <- P$scale_t2[w, items, drop = FALSE]
  O1 <- P$obs_t1[w, OB, drop = FALSE]; O2 <- P$obs_t2[w, OB, drop = FALSE]
  okS <- rowSums(!is.na(S1)) > 0 & rowSums(!is.na(S2)) > 0
  okO <- rowSums(!is.na(O1)) > 0 & rowSums(!is.na(O2)) > 0
  ok <- okS | okO
  list(S1 = S1[ok, , drop = FALSE], S2 = S2[ok, , drop = FALSE], O1 = O1[ok, , drop = FALSE], O2 = O2[ok, , drop = FALSE],
       n = sum(ok), n_scale = sum(okS[ok]), n_obs = sum(okO[ok]))
}
merged <- function(b, items) {
  mS <- sfr_merge_sparse_long(b$S1, b$S2)
  mO <- sfr_merge_sparse_long(b$O1, b$O2, centre = 3)
  ncat <- function(m, its) setNames(vapply(its, function(i) { x <- c(m$X1[, i], m$X2[, i]); length(unique(x[!is.na(x)])) }, 0), its)
  d <- data.frame(mS$X1, mS$X2, mO$X1, mO$X2)
  names(d) <- c(paste0(items, "_1"), paste0(items, "_2"), paste0(OB, "_1"), paste0(OB, "_2"))
  rownames(d) <- NULL
  list(d = d, ncatS = ncat(mS, items), ncatO = ncat(mO, OB), log = rbind(mS$log, mO$log))
}
ord_of <- function(items, part) switch(part,
  scale = c(paste0(items, "_1"), paste0(items, "_2")), obs = c(paste0(OB, "_1"), paste0(OB, "_2")),
  joint = c(paste0(items, "_1"), paste0(items, "_2"), paste0(OB, "_1"), paste0(OB, "_2")))

fit_part <- function(m, items, part, fast = FALSE, start = NULL) {
  ord <- ord_of(items, part)
  a <- list(joint_syntax(items, m$ncatS, m$ncatO, part), m$d[, ord], ord, fast = fast, auto.fix.first = FALSE,
            control = list(iter.max = 3000))
  if (!is.null(start)) a$start <- start
  sf2b_try(do.call(sf2b_sem, a))
}

## Checks on one fit ---------
# Standardized factor correlations (from the model-implied latent covariance matrix) and
# the defined parameters; properness and identification diagnostics.
latent_cor <- function(f) { V <- lavInspect(f, "cov.lv"); cov2cor(V) }
checks <- function(f, f_simple) {
  V <- tryCatch(lavInspect(f, "vcov"), error = function(e) NULL)
  free_se_ok <- !is.null(V) && all(is.finite(diag(V))) && all(diag(V) > 0)
  ev <- if (is.null(V)) NA_real_ else eigen(V, symmetric = TRUE, only.values = TRUE)$values
  R <- latent_cor(f); off <- R[upper.tri(R)]
  th <- lavInspect(f, "theta"); neg_resid <- names(which(diag(th) < 0))
  lv <- diag(lavInspect(f, "cov.lv")); neg_lv <- names(which(lv < 0))
  defd <- function(x, lab) { if (sf2b_failed(x)) return(NA_real_); p <- parameterEstimates(x); p$est[p$label == lab][1] }
  list(df = fitMeasures(f, "df")[[1]], free_parameters = fitMeasures(f, "npar")[[1]],
       all_se_finite = free_se_ok, vcov_min_eig_rel = as.character(signif(min(ev) / max(abs(ev)), 3)),
       post_check = isTRUE(suppressWarnings(lavInspect(f, "post.check"))),
       negative_residual_variances = paste(neg_resid, collapse = " "), negative_factor_variances = paste(neg_lv, collapse = " "),
       max_abs_factor_cor = max(abs(off)), improper_cor = any(abs(off) > 1),
       simple_start_converged = !sf2b_failed(f_simple),
       simple_start_fmin_gap = if (sf2b_failed(f_simple)) NA_real_ else abs(fitMeasures(f, "fmin")[[1]] - fitMeasures(f_simple, "fmin")[[1]]),
       simple_start_rS_gap = abs(defd(f, "rS_std") - defd(f_simple, "rS_std")),
       simple_start_rO_gap = abs(defd(f, "rO_std") - defd(f_simple, "rO_std")))
}
get_def <- function(f, lab) {
  pe <- parameterEstimates(f); x <- pe[pe$label == lab & pe$op == ":=", ]
  if (!nrow(x)) return(c(est = NA_real_, se = NA_real_, lower = NA_real_, upper = NA_real_))
  c(est = x$est, se = x$se, lower = x$ci.lower, upper = x$ci.upper)
}

## Fit: every form, sample and part ---------
ROWS <- list(); MERGES <- list(); OBSINV <- list(); CHECKS <- list(); FITS <- list()
for (s in names(SAMPLES)) for (fm in names(FORMS)) {
  items <- FORMS[[fm]]; b <- build(SAMPLES[[s]], items); m <- merged(b, items)
  if (nrow(m$log)) MERGES[[paste(s, fm)]] <- cbind(sample = s, form = fm, m$log)
  for (part in c("joint", "scale", "obs")) {
    if (part == "obs" && fm != "sfs8") next   # Observing alone does not depend on the form
    f <- fit_part(m, items, part)
    fsimp <- if (sf2b_failed(f)) f else fit_part(m, items, part, start = "simple")
    key <- paste(s, fm, part)
    if (sf2b_failed(f)) {
      sfr_log("x03 FAILED: ", key, ": ", sf2b_msg(f))
      ROWS[[key]] <- data.table(sample = s, form = if (part == "obs") "observing" else fm, model = part, n = b$n, converged = FALSE, error = sf2b_msg(f))
      next
    }
    fs <- sf2b_fit_stats(f); ck <- checks(f, fsimp)
    rS <- get_def(f, "rS_std"); rO <- get_def(f, "rO_std"); dd <- get_def(f, "d_SO")
    ss <- standardizedSolution(f)
    # the standardized S1 ~~ S2 straight from lavaan (as 03 reports it), as a check on rS
    rS_ss <- if (part != "obs") ss$est.std[ss$lhs == "S1" & ss$op == "~~" & ss$rhs == "S2"] else NA_real_
    xc <- if (part == "joint") { R <- latent_cor(f); c(S1_O1 = R["S1", "O1"], S2_O2 = R["S2", "O2"], S1_O2 = R["S1", "O2"], S2_O1 = R["S2", "O1"]) } else rep(NA_real_, 4)
    ROWS[[key]] <- data.table(sample = s, form = if (part == "obs") "observing" else fm, model = part, n = b$n, n_scale_pairs = b$n_scale,
      n_obs_pairs = b$n_obs, converged = TRUE, error = "",
      rS = rS[["est"]], rS_se = rS[["se"]], rS_lower = rS[["lower"]], rS_upper = rS[["upper"]], rS_check_std_solution = rS_ss,
      rO = rO[["est"]], rO_se = rO[["se"]], rO_lower = rO[["lower"]], rO_upper = rO[["upper"]],
      d = dd[["est"]], d_se = dd[["se"]], d_lower = dd[["lower"]], d_upper = dd[["upper"]],
      cor_S1_O1 = xc[[1]], cor_S2_O2 = xc[[2]], cor_S1_O2 = xc[[3]], cor_S2_O1 = xc[[4]],
      chisq = fs$chisq.scaled, df = fs$df, cfi = fs$cfi.scaled, tli = fs$tli.scaled, rmsea = fs$rmsea.scaled,
      rmsea_lower = fs$rmsea.ci.lower.scaled, rmsea_upper = fs$rmsea.ci.upper.scaled, srmr = fs$srmr)
    CHECKS[[key]] <- cbind(sample = s, form = if (part == "obs") "observing" else fm, model = part, as.data.table(ck))
    if (part == "joint") FITS[[paste(s, fm)]] <- list(m = m, items = items)
  }
  # Observing's own invariance sequence (once per sample), reported only
  if (fm == "sfs8") {
    prev <- NULL; held <- NULL
    for (st in SF2B_INV_STEPS) {
      ord <- ord_of(items, "obs")
      a <- list(obs_long_syntax(OB, m$ncatO, st), m$d[, ord], ord, auto.fix.first = FALSE, control = list(iter.max = 3000))
      if (inherits(held, "lavaan")) a$start <- held
      f <- sf2b_try(do.call(sf2b_sem, a))
      if (sf2b_failed(f) && !is.null(a$start)) { a$start <- NULL; f <- sf2b_try(do.call(sf2b_sem, a)) }
      fs <- sf2b_fit_stats(f)
      r <- data.table(sample = s, step = st, converged = !sf2b_failed(f), error = sf2b_msg(f), n = b$n, chisq = fs$chisq.scaled, df = fs$df,
                      cfi = fs$cfi.scaled, rmsea = fs$rmsea.scaled, srmr = fs$srmr,
                      d_cfi = if (!is.null(prev)) round(fs$cfi.scaled - prev$cfi, 4) else NA_real_,
                      d_rmsea = if (!is.null(prev)) round(fs$rmsea.scaled - prev$rmsea, 4) else NA_real_)
      r[, noninvariant := if (is.null(prev)) NA else (!converged | (!is.na(d_cfi) & d_cfi < SF2B$inv_d_cfi & d_rmsea > SF2B$inv_d_rmsea))]
      lr <- if (!is.null(held) && !sf2b_failed(f)) sf2b_try(lavTestLRT(held, f)) else NULL
      r[, `:=`(chisq_diff = if (is.data.frame(lr)) lr[2, "Chisq diff"] else NA_real_, df_diff = if (is.data.frame(lr)) lr[2, "Df diff"] else NA_real_,
               p_diff = if (is.data.frame(lr)) lr[2, "Pr(>Chisq)"] else NA_real_)]
      OBSINV[[paste(s, st)]] <- r
      if (sf2b_failed(f)) break
      held <- f; prev <- list(cfi = fs$cfi.scaled, rmsea = fs$rmsea.scaled)
    }
  }
}
RES <- rbindlist(ROWS, fill = TRUE); CHK <- rbindlist(CHECKS, fill = TRUE)

## The 8's scale-only model must reproduce 03's latent retest r ---------
r03 <- read_json(sfr_out("03_r2_decision.json"))
rep03 <- c(vignettes = RES[sample == "vignettes" & form == "sfs8" & model == "scale"]$rS - r03$R2$latent_retest_r$est,
           pooled = RES[sample == "pooled" & form == "sfs8" & model == "scale"]$rS - r03$pooled$latent_retest_r$est)
sfr_log("x03: the 8 alone vs 03's latent retest r, differences ", paste(names(rep03), signif(rep03, 3), collapse = ", "))

## Bootstrap (joint model, every form and sample) ---------
boot_one <- function(job) {
  w <- which(SAMPLES[[job$sample]]); set.seed(job$seed)
  out <- matrix(NA_real_, job$B, 4, dimnames = list(NULL, c("rS", "rO", "d", "improper")))
  for (bb in seq_len(job$B)) {
    ix <- w[sample.int(length(w), length(w), replace = TRUE)]
    S1 <- P$scale_t1[ix, job$items, drop = FALSE]; S2 <- P$scale_t2[ix, job$items, drop = FALSE]
    O1 <- P$obs_t1[ix, OB, drop = FALSE]; O2 <- P$obs_t2[ix, OB, drop = FALSE]
    ok <- (rowSums(!is.na(S1)) > 0 & rowSums(!is.na(S2)) > 0) | (rowSums(!is.na(O1)) > 0 & rowSums(!is.na(O2)) > 0)
    b <- list(S1 = S1[ok, , drop = FALSE], S2 = S2[ok, , drop = FALSE], O1 = O1[ok, , drop = FALSE], O2 = O2[ok, , drop = FALSE])
    m <- sf2b_try(merged(b, job$items))
    if (inherits(m, "error")) next
    f <- fit_part(m, job$items, "joint", fast = TRUE)
    if (sf2b_failed(f)) next
    pe <- parameterEstimates(f, se = FALSE)
    g <- function(l) pe$est[pe$label == l & pe$op == ":="][1]
    R <- sf2b_try(latent_cor(f))
    out[bb, ] <- c(g("rS_std"), g("rO_std"), g("d_SO"), if (inherits(R, "error")) 1 else as.numeric(any(abs(R[upper.tri(R)]) > 1)))
  }
  out
}
# Chunks of 25 resamples; each chunk's seed is drawn here, so results do not depend on scheduling.
set.seed(SEED)
JOBS <- list()
for (s in names(SAMPLES)) for (fm in names(FORMS)) {
  nch <- ceiling(B / 25); seeds <- sample.int(.Machine$integer.max, nch)
  for (k in seq_len(nch)) JOBS[[length(JOBS) + 1]] <- list(sample = s, form = fm, items = FORMS[[fm]], seed = seeds[k],
                                                          B = min(25L, B - 25L * (k - 1L)))
}
sfr_log("x03: bootstrap, ", B, " resamples x ", length(FORMS) * length(SAMPLES), " form-samples on ", SF2B$cores, " workers")
BT <- sfr_par_lapply(JOBS, boot_one, data = list(P = P, OB = OB, SAMPLES = SAMPLES, merged = merged, fit_part = fit_part,
                                                 joint_syntax = joint_syntax, scale_long_syntax = scale_long_syntax,
                                                 obs_long_syntax = obs_long_syntax, ord_of = ord_of, latent_cor = latent_cor))
BOOT <- rbindlist(lapply(seq_along(JOBS), function(k) {
  x <- BT[[k]]; if (inherits(x, "error") || !is.matrix(x)) return(NULL)
  data.table(sample = JOBS[[k]]$sample, form = JOBS[[k]]$form, x)
}))
saveRDS(BOOT, sfr_derived("x03_boot"))   # resample estimates (aggregates of resamples; no participant rows)
BSUM <- BOOT[, {
  okk <- is.finite(rS) & is.finite(rO) & is.finite(d) & improper %in% 0
  q <- function(v) unname(quantile(v[okk], c(.025, .975)))
  .(boot_requested = B, boot_returned = .N, boot_failed = sum(!is.finite(d)), boot_improper = sum(is.finite(d) & improper %in% 1), boot_used = sum(okk),
    rS_boot_lower = q(rS)[1], rS_boot_upper = q(rS)[2], rO_boot_lower = q(rO)[1], rO_boot_upper = q(rO)[2],
    d_boot_lower = q(d)[1], d_boot_upper = q(d)[2], share_d_le_0 = mean(d[okk] <= 0))
}, by = .(sample, form)]
RES <- merge(RES, cbind(BSUM, model = "joint"), by = c("sample", "form", "model"), all.x = TRUE, sort = FALSE)

## Reference: observed ICCs and Spearman-Brown (from 02_icc.csv; not refitted) ---------
ICC <- fread(sfr_out("02_icc.csv"))[measure %in% c("sf8", "sf7", "obs")]
sb <- function(r, k) k * r / (1 + (k - 1) * r)
ICC[, `:=`(obs_sb_to_7 = NA_real_, obs_sb_to_8 = NA_real_)]
ICC[measure == "obs", `:=`(obs_sb_to_7 = sb(icc, 7 / 3), obs_sb_to_8 = sb(icc, 8 / 3))]

## Norm's rule ---------
J <- RES[model == "joint"]
RULE <- J[, .(sample, form, n, rS, rO, d, d_lower, d_upper, d_boot_lower, d_boot_upper,
              observing_lower = rO < rS, ci_excludes_0_delta = d_lower > 0, ci_excludes_0_boot = d_boot_lower > 0)]

## Write ---------
num <- function(DT, k = 4) { DT <- copy(DT); cols <- names(DT)[vapply(DT, is.numeric, TRUE)]; DT[, (cols) := lapply(.SD, function(x) round(x, k)), .SDcols = cols]; DT }
fwrite(num(RES), sfr_out("x03_latent_stability.csv"))
fwrite(num(rbindlist(OBSINV, fill = TRUE)), sfr_out("x03_observing_invariance.csv"))
if (length(MERGES)) fwrite(rbindlist(MERGES, fill = TRUE), sfr_out("x03_merges.csv"))
write_json(list(
  status = "EXPLORATORY, NOT REGISTERED (osf.io/cjgv8 does not include it); specified 30 November 2026 (card ED5) after every registered analysis had been seen.",
  reported_scale_latent_r = list(source = "03_r2_decision.json (R2, loadings step, the 8)", vignettes = r03$R2$latent_retest_r, pooled = r03$pooled$latent_retest_r),
  reproduces_03 = as.list(rep03),
  rule = "Keep 'more stable' only if Observing's latent retest correlation is lower than the scale's (Norm, 30 November 2026).",
  rule_table = num(RULE), results = num(RES), checks = num(CHK), observing_invariance = num(rbindlist(OBSINV, fill = TRUE)),
  observed_icc = num(ICC[, .(sample, measure, n, icc, lower, upper, obs_sb_to_7, obs_sb_to_8)]),
  bootstrap = list(resamples = B, seed = SEED), lavaan = as.character(packageVersion("lavaan")),
  minutes = round(as.numeric(difftime(Sys.time(), T0, units = "mins")), 1)),
  sfr_out("x03_latent_stability.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null")
print(num(RES)[, .(sample, form, model, n, rS, rS_lower, rS_upper, rO, rO_lower, rO_upper, d, d_lower, d_upper, d_boot_lower, d_boot_upper, cfi, rmsea)])
print(num(CHK))
print(num(rbindlist(OBSINV, fill = TRUE)))
print(num(RULE))
sfr_log("x03: done in ", round(as.numeric(difftime(Sys.time(), T0, units = "mins")), 1), " min")
