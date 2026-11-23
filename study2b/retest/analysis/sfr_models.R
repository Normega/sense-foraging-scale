# Model helpers for the follow-up. Every SEM goes through Study 2b's sf2b_sem(): ordinal
# items, WLSMV, theta parameterization, missing = "pairwise", conditional.x = FALSE.

# Set Up ---------
## Load libraries ---------
packages <- c("data.table", "lavaan", "psych", "irr")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
for (thispack in packages) {
  library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE)
}

# ---- ICC(A,1): two-way, absolute agreement, single measurement (McGraw & Wong 1996, case 2A) ----
# Its 95% CI is the F-based interval of McGraw & Wong (their Table 7, ICC(A,1)), the one
# psych::ICC reports for ICC2 and irr::icc for twoway/agreement/single. sfr_icc() computes
# it from the two-way ANOVA and checks it against both packages (stop if they differ).
sfr_icc_core <- function(Y, conf = .95) {
  Y <- Y[complete.cases(Y), , drop = FALSE]; n <- nrow(Y); k <- ncol(Y)
  gm <- mean(Y); rm <- rowMeans(Y); cm <- colMeans(Y)
  ssr <- k * sum((rm - gm)^2); ssc <- n * sum((cm - gm)^2); sst <- sum((Y - gm)^2); sse <- sst - ssr - ssc
  msr <- ssr / (n - 1); msc <- ssc / (k - 1); mse <- sse / ((n - 1) * (k - 1))
  icc <- (msr - mse) / (msr + (k - 1) * mse + k / n * (msc - mse))
  a <- k * icc / (n * (1 - icc)); b <- 1 + k * icc * (n - 1) / (n * (1 - icc))
  v <- (a * msc + b * mse)^2 / ((a * msc)^2 / (k - 1) + (b * mse)^2 / ((n - 1) * (k - 1)))
  alpha <- 1 - conf
  Fl <- qf(1 - alpha / 2, n - 1, v); Fu <- qf(1 - alpha / 2, v, n - 1)
  lower <- n * (msr - Fl * mse) / (Fl * (k * msc + (k * n - k - n) * mse) + n * msr)
  upper <- n * (Fu * msr - mse) / (k * msc + (k * n - k - n) * mse + n * Fu * msr)
  list(n = n, icc = icc, lower = lower, upper = upper, msr = msr, msc = msc, mse = mse, df2 = v)
}
sfr_icc <- function(x1, x2, check = TRUE) {
  Y <- cbind(x1, x2); Y <- Y[complete.cases(Y), , drop = FALSE]
  if (nrow(Y) < 5) return(list(n = nrow(Y), icc = NA_real_, lower = NA_real_, upper = NA_real_))
  r <- sfr_icc_core(Y)
  if (check) {
    ir <- irr::icc(Y, model = "twoway", type = "agreement", unit = "single", conf.level = .95)
    ps <- suppressMessages(suppressWarnings(psych::ICC(Y, lmer = FALSE)))$results
    ps <- ps[ps$type == "ICC2", ]
    d <- max(abs(c(r$icc - ir$value, r$lower - ir$lbound, r$upper - ir$ubound,
                   r$icc - ps$ICC, r$lower - ps$`lower bound`, r$upper - ps$`upper bound`)))
    r$check_irr_psych_max_abs_diff <- d
    if (!is.finite(d) || d > 1e-6) stop("ICC(A,1): own computation, irr::icc and psych::ICC disagree by ", signif(d, 3))
  }
  sdp <- sqrt((var(Y[, 1]) + var(Y[, 2])) / 2)
  # PREREG: SEM = SD x sqrt(1 - ICC) with SD the two occasions' pooled SD
  # (sqrt of the mean of the two variances); smallest detectable change 1.96 x sqrt(2) x SEM.
  r$sd_pooled <- sdp; r$sem <- sdp * sqrt(1 - r$icc); r$sdc <- 1.96 * sqrt(2) * r$sem
  r$mean_t1 <- mean(Y[, 1]); r$mean_t2 <- mean(Y[, 2]); r$pearson <- cor(Y[, 1], Y[, 2])
  r
}
sfr_icc_fast <- function(x1, x2) { ok <- !is.na(x1) & !is.na(x2); if (sum(ok) < 5) NA_real_ else sfr_icc_core(cbind(x1[ok], x2[ok]))$icc }

# ---- single-indicator factor of one statement ---------------------------------------------------
# PREREG: a statement entered as a single-indicator factor (R4a, R3's validity
# correlations) is Study 2b's single-item form (loading 1, residual variance 0, factor
# variance 1), and, being an unrecoded statement of the same response format, it also
# carries the agreement factor's fixed loading of 1. The factor is therefore the
# statement's latent response net of agreement; it is uncorrelated with RI.
sfr_single_syntax <- function(item, name, ri = TRUE) c(
  paste0(name, " =~ 1*", item), paste0(item, " ~~ 0*", item), paste0(name, " ~~ 1*", name),
  if (ri) paste0("RI =~ 1*", item), paste0("RI ~~ 0*", name))   # without ri: still uncorrelated with RI

# Standardized loading in theta parameterization, single group, S variance 1, RI
# orthogonal to S, residual variance 1: l / sqrt(l^2 + var(RI) + 1).
sfr_std_def <- function(lab, vri = "vri") sprintf("std_%s := %s / sqrt(%s^2 + %s + 1)", lab, lab, lab, vri)

# The H1 model with labelled loadings and RI variance (for defined parameters).
sfr_scale_syntax_lab <- function(items) c(
  paste0("S =~ ", paste0("NA*", items[1], " + ", paste0("l_", items, "*", items, collapse = " + "))),
  "S ~~ 1*S", paste0("RI =~ ", paste0("1*", items, collapse = " + ")), "RI ~~ vri*RI", "S ~~ 0*RI")

# ---- parallel map (as sf2b_par_lapply, with this file's config sourced on the workers) ----------
sfr_par_lapply <- function(X, FUN, data = list(), cores = SF2B$cores) {
  env <- list2env(data, parent = globalenv())
  for (nm in names(data)) if (is.function(data[[nm]])) { f <- data[[nm]]; environment(f) <- env; assign(nm, f, envir = env) }
  environment(FUN) <- env
  if (cores <= 1 || length(X) < 2) return(lapply(X, FUN))
  cl <- parallel::makeCluster(min(cores, length(X)))
  on.exit(parallel::stopCluster(cl))
  ev <- Sys.getenv(); ev <- ev[grepl("^(SFR_|SF2B_)", names(ev))]; ev[["SF2B_CORES"]] <- "1"
  parallel::clusterCall(cl, function(wd, env) { setwd(wd); do.call(Sys.setenv, as.list(env)); NULL }, getwd(), as.list(ev))
  parallel::clusterEvalQ(cl, { suppressMessages(source("study2b/retest/analysis/config.R")); NULL })
  parallel::parLapplyLB(cl, X, FUN)
}

# ---- R2: two-occasion invariance (Wu & Estabrook 2016, theta) ---------------------------------------
# Items at T1 are named <item>_1, at T2 <item>_2. Sparse categories: a category with
# fewer than 5 answers at EITHER occasion is merged with its neighbour toward the centre,
# the same merge at both occasions (Section 5, R2), then renumbered 1..m jointly.
sfr_merge_sparse_long <- function(X1, X2, min_n = SF2B$min_category_n, centre = 3.5) {
  log <- list()
  for (j in colnames(X1)) {
    a <- X1[, j]; b <- X2[, j]
    repeat {
      cats <- sort(unique(c(a[!is.na(a)], b[!is.na(b)])))
      if (length(cats) <= 2) break
      cnt <- pmin(tabulate(match(a, cats), length(cats)), tabulate(match(b, cats), length(cats)))
      sparse <- cats[cnt < min_n]
      if (!length(sparse)) break
      c0 <- sparse[which.max(abs(sparse - centre))]
      into <- if (c0 < centre) min(cats[cats > c0]) else max(cats[cats < c0])
      log[[length(log) + 1]] <- data.table(item = j, category = c0, merged_into = into)
      a[!is.na(a) & a == c0] <- into; b[!is.na(b) & b == c0] <- into
    }
    lv <- sort(unique(c(a[!is.na(a)], b[!is.na(b)])))
    X1[, j] <- match(a, lv); X2[, j] <- match(b, lv)
  }
  list(X1 = X1, X2 = X2, log = rbindlist(log))
}

# Steps as H8's (sf2b_inv_syntax), with occasions in place of groups:
#   configural  per-occasion loadings and thresholds; latent-response intercepts 0 and
#               residual variances 1 at both occasions; S1, S2 means 0, variances 1
#   thresholds  + thresholds equal; T2 intercepts and residual variances free (items with
#               3+ categories)
#   loadings    + loadings equal; S2's variance free
# Always: S1 ~~ S2 free; RI1 and RI2 load 1 on their occasion's (unrecoded) statements,
# variances free, correlated with each other, orthogonal to S1 and S2, means 0; each
# statement's residuals correlate across occasions. `free`: items released (partial).
sfr_long_syntax <- function(items, ncat, step, free = list()) {
  lev <- match(step, SF2B_INV_STEPS)
  v <- function(i, t) paste0(i, "_", t)
  s <- character()
  for (t in 1:2) {
    terms <- vapply(items, function(i) {
      lab <- if (lev >= 3 && !(i %in% free$loadings)) paste0("l_", i) else paste0("l_", i, "_", t)
      paste0(lab, "*", v(i, t)) }, "")
    s <- c(s, paste0("S", t, " =~ ", paste(terms, collapse = " + ")),
           paste0("RI", t, " =~ ", paste0("1*", v(items, t), collapse = " + ")))
  }
  for (i in items) {
    thr_eq <- lev >= 2 && !(i %in% free$thresholds)
    for (t in 1:2) for (k in seq_len(ncat[[i]] - 1))
      s <- c(s, paste0(v(i, t), " | ", if (thr_eq) paste0("t_", i, "_", k) else paste0("t_", i, "_", t, "_", k), "*t", k))
    can_free <- thr_eq && ncat[[i]] >= 3
    s <- c(s, paste0(v(i, 1), " ~ 0*1"), paste0(v(i, 1), " ~~ 1*", v(i, 1)),
           paste0(v(i, 2), if (can_free) " ~ NA*1" else " ~ 0*1"),
           paste0(v(i, 2), if (can_free) " ~~ NA*" else " ~~ 1*", v(i, 2)),
           paste0(v(i, 1), " ~~ ", v(i, 2)))
  }
  s <- c(s, "S1 ~~ 1*S1", if (lev >= 3) "S2 ~~ NA*S2" else "S2 ~~ 1*S2", "S1 ~~ rS*S2", "S1 ~ 0*1", "S2 ~ 0*1",
         "RI1 ~~ RI1", "RI2 ~~ RI2", "RI1 ~~ RI2", "RI1 ~ 0*1", "RI2 ~ 0*1",
         "RI1 ~~ 0*S1", "RI1 ~~ 0*S2", "RI2 ~~ 0*S1", "RI2 ~~ 0*S2")
  paste(s, collapse = "\n")
}

# The H8 procedure (sf2b_run_mg's logic, unchanged) over occasions: each step judged
# against the previous one (non-invariant when delta scaled CFI < -.010 AND delta scaled
# RMSEA > .015); a non-invariant step releases, one at a time, the item whose release
# gives the best CFI, up to SF2B$partial_max_free. Returns the steps, the releases and
# the latent retest correlation of S (S1 ~~ S2 as a correlation) at the last step held.
sfr_run_long <- function(X1, X2, items, label) {
  ok <- rowSums(!is.na(X1[, items, drop = FALSE])) > 0 & rowSums(!is.na(X2[, items, drop = FALSE])) > 0
  mg <- sfr_merge_sparse_long(X1[ok, items, drop = FALSE], X2[ok, items, drop = FALSE])
  ncat <- setNames(vapply(items, function(i) length(unique(c(mg$X1[, i], mg$X2[, i])[!is.na(c(mg$X1[, i], mg$X2[, i]))])), 0), items)
  d <- data.frame(mg$X1, mg$X2); names(d) <- c(paste0(items, "_1"), paste0(items, "_2"))
  ord <- names(d)
  fit_one <- function(step, free, start = NULL) {
    a <- list(sfr_long_syntax(items, ncat, step, free), d, ord, auto.fix.first = FALSE, control = list(iter.max = 3000))
    if (inherits(start, "lavaan")) a$start <- start
    f <- sf2b_try(do.call(sf2b_sem, a))
    if (sf2b_failed(f) && !is.null(a$start)) { a$start <- NULL; f <- sf2b_try(do.call(sf2b_sem, a)) }
    f
  }
  row <- function(f, st, released, prev) {
    fs <- sf2b_fit_stats(f)
    data.table(analysis = label, step = st, released = paste(released, collapse = " "), converged = !sf2b_failed(f),
               error = sf2b_msg(f), n = sum(ok), chisq = fs$chisq.scaled, df = fs$df, cfi = fs$cfi.scaled, rmsea = fs$rmsea.scaled,
               srmr = fs$srmr, d_cfi = if (!is.null(prev)) round(fs$cfi.scaled - prev$cfi, 4) else NA_real_,
               d_rmsea = if (!is.null(prev)) round(fs$rmsea.scaled - prev$rmsea, 4) else NA_real_)
  }
  noninv <- function(r) !r$converged | (!is.na(r$d_cfi) & r$d_cfi < SF2B$inv_d_cfi & r$d_rmsea > SF2B$inv_d_rmsea)
  rS <- function(f) { if (!inherits(f, "lavaan") || sf2b_failed(f)) return(c(NA, NA, NA))
    ss <- standardizedSolution(f); x <- ss[ss$lhs == "S1" & ss$op == "~~" & ss$rhs == "S2", ]
    c(x$est.std, x$ci.lower, x$ci.upper) }
  sf2b_log("longitudinal invariance: ", label, " (n = ", sum(ok), ")")
  res <- list(); free <- list(thresholds = character(), loadings = character()); prev <- NULL; prev_fit <- NULL
  held <- NULL; held_step <- NA_character_
  for (st in SF2B_INV_STEPS) {
    f <- fit_one(st, free, prev_fit); r <- row(f, st, character(), prev)
    if (st == "configural") { res[[1]] <- r; if (!r$converged) break; prev_fit <- f; held <- f; held_step <- st
      fs <- sf2b_fit_stats(f); prev <- list(cfi = fs$cfi.scaled, rmsea = fs$rmsea.scaled); next }
    r[, noninvariant := noninv(r)]; res[[length(res) + 1]] <- r
    if (isTRUE(r$noninvariant)) {
      released <- character()
      repeat {
        if (length(released) >= SF2B$partial_max_free) break
        cand <- setdiff(items, c(released, free[[st]]))
        cf <- vapply(cand, function(i) { fr <- free; fr[[st]] <- c(fr[[st]], released, i)
          f2 <- fit_one(st, fr, prev_fit); if (sf2b_failed(f2)) NA_real_ else fitMeasures(f2, "cfi.scaled")[[1]] }, 0)
        if (all(is.na(cf))) break
        released <- c(released, cand[which.max(cf)])
        fr <- free; fr[[st]] <- c(fr[[st]], released); f <- fit_one(st, fr, prev_fit)
        r <- row(f, paste0(st, " (partial)"), released, prev); r[, noninvariant := noninv(r)]
        res[[length(res) + 1]] <- r
        if (!isTRUE(r$noninvariant)) break
      }
      free[[st]] <- c(free[[st]], released)
      if (isTRUE(r$noninvariant)) break
    }
    prev_fit <- f; held <- f; held_step <- tail(res, 1)[[1]]$step
    fs <- sf2b_fit_stats(f); prev <- list(cfi = fs$cfi.scaled, rmsea = fs$rmsea.scaled)
  }
  tab <- rbindlist(res, fill = TRUE)
  last <- tail(tab, 1)
  holds <- grepl("^loadings", last$step) && isTRUE(!last$noninvariant)
  list(table = tab, free = free, holds_through_loadings = holds, n = sum(ok), last_step_held = held_step,
       latent_retest_r = setNames(rS(held), c("est", "lower", "upper")),
       merges = if (nrow(mg$log)) cbind(analysis = label, mg$log) else NULL)
}

# ---- R5: the agreement factor's mean by arm -----------------------------------------------------------
# 24's means model (study2b/analysis/24_exploratory_invariance_race.R, means_syntax), for
# two groups: the loadings-step syntax with every latent-response intercept fixed at 0,
# S's and RI's means free in group 2, their variances labelled. Reported, not tested.
sfr_means_syntax <- function(items, ncat, free) {
  G <- 2
  syn <- strsplit(sf2b_inv_syntax(items, ncat, G, "loadings", free), "\n", fixed = TRUE)[[1]]
  g0 <- function(x) paste0("c(", paste(x, collapse = ", "), ")")
  for (i in items) { w <- which(startsWith(syn, paste0(i, " ~ "))); stopifnot(length(w) == 1); syn[w] <- paste0(i, " ~ c(0, 0)*1") }
  rep_line <- function(pattern, new) { w <- grep(pattern, syn); stopifnot(length(w) == 1); syn[w] <<- new }
  lab <- function(p) g0(paste0(p, "_g", seq_len(G)))
  rep_line("^S ~ c[(].*[*]1$", paste0("S ~ c(0, NA)*1 + ", lab("mS"), "*1"))
  rep_line("^S ~~ c[(].*[*]S$", paste0("S ~~ c(1, NA)*S + ", lab("vS"), "*S"))
  rep_line("^RI ~ c[(].*[*]1$", paste0("RI ~ c(0, NA)*1 + ", lab("mR"), "*1"))
  rep_line("^RI ~~ c[(].*[*]RI$", paste0("RI ~~ ", lab("vR"), "*RI"))
  syn
}

# ---- R5a: equivalence (two one-sided tests at alpha .05 each = the 90% CI) ----------------------------
sfr_tost <- function(y2, arm01, y1, bound = SFR$r5a_bound) {
  d <- data.table(y2 = y2, g = arm01, y1 = y1)[complete.cases(data.table(y2, arm01, y1))]
  m <- lm(y2 ~ g + y1, data = d)
  co <- summary(m)$coefficients["g", ]; dfr <- m$df.residual
  sd1 <- sd(d$y1)
  est <- co[["Estimate"]] / sd1; se <- co[["Std. Error"]] / sd1
  ci90 <- est + c(-1, 1) * qt(.95, dfr) * se
  p_lower <- pt((est + bound) / se, dfr, lower.tail = FALSE)   # H0: delta <= -bound
  p_upper <- pt((est - bound) / se, dfr, lower.tail = TRUE)    # H0: delta >= +bound
  list(n = nrow(d), n_arm1 = sum(d$g == 1), n_arm0 = sum(d$g == 0), coef_raw = co[["Estimate"]], se_raw = co[["Std. Error"]],
       sd_t1 = sd1, d = est, se_d = se, ci90 = ci90, ci95 = est + c(-1, 1) * qt(.975, dfr) * se,
       p_tost_lower = p_lower, p_tost_upper = p_upper, p_tost = max(p_lower, p_upper),
       slope_t1 = coef(m)[["y1"]], equivalent = ci90[1] > -bound && ci90[2] < bound)
}
