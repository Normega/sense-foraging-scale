# 38: the 8's, the 7's and FFMQ Observing's validity correlations with BIDR self-deceptive
# enhancement partialled out, and the scale-minus-Observing difference.
# EXPLORATORY, NOT REGISTERED.
#
# Not part of the filed registration (osf.io/d4a5u) and not in its list of exploratory
# analyses. Specified on 30 November 2026 (decision party on the simulated peer review,
# card ED4), after every registered analysis, 10-35 and the retest had been seen. 32
# partialled SDE out of the 8's correlations (sensory discomfort rose to .099, body
# anxiety to .191); this asks whether FFMQ Observing, the nearest neighbour, does the same
# once SDE is partialled from both, and whether the 7 (the 8 without U4) differs.
#
# One model per form (the 8, the 7) and measure: 32's model for that measure (the H1 model
# on the form, the BIDR SDE factor on its items, the measure's factors; Brief MAIA-2 with
# decision 46's bound) with the FFMQ Observing factor added, on its three FFMQ-15 items as
# 04 and 26 define it (for the FFMQ it is already there). Every validity factor (SDE and
# Observing included) correlates freely with S and with every other validity factor, and
# not with the agreement factor (04, 26, 32). Labels: r_<x> = cor(S, x), o_<x> =
# cor(Observing, x), q_<x> = cor(SDE, x), r_bidr_sde = cor(S, SDE), o_bidr_sde =
# cor(Observing, SDE). Defined parameters, each with its delta-method 95% CI:
#   p_<x>  := (r_<x> - r_bidr_sde * q_<x>) / sqrt((1 - r_bidr_sde^2) * (1 - q_<x>^2))
#   po_<x> := (o_<x> - o_bidr_sde * q_<x>) / sqrt((1 - o_bidr_sde^2) * (1 - q_<x>^2))
#   dp_<x> := p_<x> - po_<x>      (the scale minus Observing, both SDE-partialled)
#   d_<x>  := r_<x> - o_<x>       (the same difference unpartialled, as 26)
# and, in the FFMQ model, the scale's SDE-partialled correlation with Observing itself. Holm
# over the dp_ differences of each form (one family per form). Single items (life
# satisfaction, the past-week items, the engaged pause) as single-indicator factors (04).
# The BIDR block is left out (SDE would be partialled from itself); IM gets a model of its
# own, as in 32. Observing's partial correlations come from each form's model, so they
# differ between the 8's and the 7's rows only by estimation.
# Settings as registered: ordinal items, WLSMV, theta, missing = "pairwise",
# conditional.x = FALSE. Writes aggregates only:
#   output/real/38_partial.csv, 38_fit.csv, 38_exploratory_sde_partial_observing.json
# Run from the repo root:  SF2B_MODE=real Rscript study2b/analysis/38_exploratory_sde_partial_observing.R

# Set Up ---------
## Load libraries ---------
packages <- c("jsonlite", "data.table", "lavaan")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
for (thispack in packages) {
  library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE)
}

## Settings: 04's data, nothing fitted (as 26 and 32) ---------
source("study2b/analysis/config.R")
source("study2b/analysis/sf2b_models.R")
stopifnot(SF2B$mode == "real")
T0 <- Sys.time()
ex04 <- parse("study2b/analysis/04_validity.R", keep.source = FALSE)
first_fit <- which(vapply(ex04, function(e) grepl("^sf2b_log\\(\"fitting", deparse(e)[1]), TRUE))
stopifnot(length(first_fit) == 1)
for (i in seq_len(first_fit - 1)) eval(ex04[[i]], envir = globalenv())
stopifnot(exists("DAT"), exists("score_items"), !exists("RES"))

U4 <- "sf2b_07"
FORMS <- list(sf8 = D$sf8, sf7 = setdiff(D$sf8, U4))
stopifnot(length(FORMS$sf7) == 7)
SDE <- "bidr_sde"; OBS <- "ffmq_observing"; MAIA_BOUND <- 9
SINGLE_CRIT <- c("lifesat", "crit_pause_days", "crit_notice_first", "crit_outdoors", "engaged_pause")
BLOCKS <- SF2B_MEASURES[setdiff(names(SF2B_MEASURES), "bidr")]
BLOCKS$bidr_im <- "bidr_im"
KEY <- c("spsq_sd", "asi_pc")   # the criteria card ED4 names first
partial_lines <- function(x) c(
  sprintf("p_%s := (r_%s - r_%s * q_%s) / sqrt((1 - r_%s^2) * (1 - q_%s^2))", x, x, SDE, x, SDE, x),
  sprintf("po_%s := (o_%s - o_%s * q_%s) / sqrt((1 - o_%s^2) * (1 - q_%s^2))", x, x, SDE, x, SDE, x),
  sprintf("dp_%s := p_%s - po_%s", x, x, x),
  sprintf("d_%s := r_%s - o_%s", x, x, x))
CHOICES <- list(
  models = "32's model for each measure (the form's H1 model, the BIDR SDE factor, the measure's factors) with the FFMQ Observing factor added on its three FFMQ-15 items (the FFMQ model already holds it). SDE and Observing correlate freely with S and with every validity factor, and not with the agreement factor.",
  forms = "The 8 (D$sf8) and the 7 (the 8 without U4, sf2b_07), each in its own models; Observing's rows come from each form's models.",
  partial = "First-order partial correlation of latent correlations, a defined parameter with its delta-method 95% CI; the difference dp = p(scale) - p(Observing) likewise.",
  maia = "Brief MAIA-2 with decision 46's bound (l_maia12^2 < 9 on maia_12, as 10, 13, 15, 26 and 32).",
  single = "Single items as single-indicator factors with no residual variance (04).",
  bidr = "The BIDR block is left out; IM in a model of its own (as 32).",
  holm = "Holm over the dp differences of every criterion except Observing itself, within each form.")

## Models ---------
model_of <- function(t) {
  items <- FORMS[[t$form]]
  syn <- sf2b_scale_syntax(items); ord <- items
  base <- c(SDE, OBS)
  if (!is.null(t$single)) {
    v <- t$single
    syn <- c(syn, sf2b_validity_syntax(base, D),
             paste0("L_", v, " =~ 1*", v), paste0(v, " ~~ 0*", v), paste0("L_", v, " ~~ 1*L_", v),
             paste0("S ~~ r_", v, "*L_", v), paste0("RI ~~ 0*L_", v),
             paste0(OBS, " ~~ o_", v, "*L_", v), paste0(SDE, " ~~ q_", v, "*L_", v),
             paste0(OBS, " ~~ o_", SDE, "*", SDE), partial_lines(v))
    return(list(syn = syn, ord = unique(c(ord, unlist(score_items[base]), v)), crit = v, scores = base))
  }
  scores <- unique(c(base, t$scores)); crit <- setdiff(scores, base)
  syn <- c(syn, sf2b_validity_syntax(scores, D), paste0(OBS, " ~~ o_", SDE, "*", SDE))
  if ("maia_notworrying" %in% scores) syn <- c(syn, "maia_notworrying =~ l_maia12*maia_12", sprintf("l_maia12^2 < %s", MAIA_BOUND))
  syn <- c(syn, paste0(OBS, " ~~ o_", crit, "*", crit), paste0(SDE, " ~~ q_", crit, "*", crit), unlist(lapply(crit, partial_lines)))
  # The scale's own SDE-partialled correlation with Observing (FFMQ model only, where Observing is a criterion of 32)
  if (OBS %in% t$scores) syn <- c(syn, sprintf("p_%s := (r_%s - r_%s * o_%s) / sqrt((1 - r_%s^2) * (1 - o_%s^2))", OBS, OBS, SDE, SDE, SDE, SDE))
  list(syn = syn, ord = unique(c(ord, unlist(score_items[scores]))), crit = crit, scores = scores)
}
TASKS <- unlist(lapply(names(FORMS), function(fm) c(
  lapply(names(BLOCKS), function(b) list(form = fm, block = b, scores = BLOCKS[[b]], single = NULL)),
  lapply(SINGLE_CRIT, function(v) list(form = fm, block = v, scores = character(), single = v)))), recursive = FALSE)
run_task <- function(t) {
  m <- model_of(t)
  f <- sf2b_try(sf2b_sem(m$syn, DAT, ordered = m$ord))
  if (sf2b_failed(f)) return(list(task = t, ok = FALSE, error = sf2b_msg(f)))
  bad <- sf2b_orientation(f, FORMS[[t$form]], m$scores, D)
  if (length(bad)) return(list(task = t, ok = FALSE, error = paste("not oriented as keyed:", paste(bad, collapse = ", "))))
  pe <- as.data.table(parameterEstimates(f))
  g <- function(l, w = "est") { x <- pe[label == l][[w]]; if (length(x)) x[1] else NA_real_ }
  row <- function(x) data.table(form = t$form, block = t$block, criterion = x,
    r_scale = g(paste0("r_", x)), r_obs = g(paste0("o_", x)), r_sde_x = g(paste0("q_", x)),
    r_scale_sde = g(paste0("r_", SDE)), r_obs_sde = g(paste0("o_", SDE)),
    p_scale = g(paste0("p_", x)), p_scale_lo = g(paste0("p_", x), "ci.lower"), p_scale_hi = g(paste0("p_", x), "ci.upper"),
    p_obs = g(paste0("po_", x)), p_obs_lo = g(paste0("po_", x), "ci.lower"), p_obs_hi = g(paste0("po_", x), "ci.upper"),
    diff_partial = g(paste0("dp_", x)), diff_partial_lo = g(paste0("dp_", x), "ci.lower"), diff_partial_hi = g(paste0("dp_", x), "ci.upper"),
    diff_partial_p = g(paste0("dp_", x), "pvalue"),
    diff_raw = g(paste0("d_", x)), diff_raw_lo = g(paste0("d_", x), "ci.lower"), diff_raw_hi = g(paste0("d_", x), "ci.upper"))
  out <- rbindlist(lapply(m$crit, row))
  if (OBS %in% m$scores && OBS %in% t$scores) {
    # The scale with Observing itself: Observing has no "Observing" column.
    out <- rbind(out, data.table(form = t$form, block = t$block, criterion = OBS,
      r_scale = g(paste0("r_", OBS)), r_sde_x = g(paste0("o_", SDE)), r_scale_sde = g(paste0("r_", SDE)), r_obs_sde = g(paste0("o_", SDE)),
      p_scale = g(paste0("p_", OBS)), p_scale_lo = g(paste0("p_", OBS), "ci.lower"), p_scale_hi = g(paste0("p_", OBS), "ci.upper")), fill = TRUE)
  }
  list(task = t, ok = TRUE, r = out, fit = c(list(form = t$form, block = t$block), sf2b_fit_stats(f)))
}
sf2b_log("fitting ", length(TASKS), " models")
RES <- sf2b_par_lapply(TASKS, run_task, data = list(DAT = DAT, D = D, FORMS = FORMS, SDE = SDE, OBS = OBS, MAIA_BOUND = MAIA_BOUND,
                                                    score_items = score_items, model_of = model_of, partial_lines = partial_lines))
for (r in Filter(function(r) !r$ok, RES)) sf2b_log("FAILED: ", r$task$form, " ", r$task$block, ": ", r$error)
pr <- rbindlist(lapply(Filter(function(r) r$ok, RES), `[[`, "r"), fill = TRUE)
pr[criterion != OBS, diff_partial_p_holm := p.adjust(diff_partial_p, "holm"), by = form]
pr <- merge(pr, SF2B_PREDICTED[, .(criterion = score, label)], by = "criterion", all.x = TRUE, sort = FALSE)
pr[is.na(label), label := criterion]
pr[, key := criterion %in% KEY]
setcolorder(pr, c("form", "block", "criterion", "label", "key"))
setorder(pr, form, block, criterion)
fits <- rbindlist(lapply(Filter(function(r) r$ok, RES), `[[`, "fit"), fill = TRUE)

## Write ---------
num <- function(DT, k = 4) { cols <- names(DT)[vapply(DT, is.numeric, TRUE)]; DT[, (cols) := lapply(.SD, function(x) round(x, k)), .SDcols = cols]; DT }
fwrite(num(copy(pr)), sf2b_out("38_partial.csv")); fwrite(fits, sf2b_out("38_fit.csv"))
write_json(list(
  analysis = "38: the 8's, the 7's and FFMQ Observing's validity correlations with BIDR SDE partialled out, and their difference. EXPLORATORY, NOT REGISTERED (osf.io/d4a5u does not include it); specified 30 November 2026 after every registered analysis and 10-35 were seen (decision party on the simulated peer review, card ED4).",
  choices = CHOICES, key_criteria = KEY, n = nrow(DAT),
  partial = num(copy(pr)), failed = lapply(Filter(function(r) !r$ok, RES), function(r) list(form = r$task$form, block = r$task$block, error = r$error)),
  minutes = round(as.numeric(difftime(Sys.time(), T0, units = "mins")), 1)),
  sf2b_out("38_exploratory_sde_partial_observing.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null")
print(num(copy(pr), 3)[, .(form, criterion, r_scale, r_obs, p_scale, p_scale_lo, p_scale_hi, p_obs, p_obs_lo, p_obs_hi,
                           diff_partial, diff_partial_lo, diff_partial_hi, diff_partial_p_holm)], nrows = 100)
sf2b_log("38 done in ", round(as.numeric(difftime(Sys.time(), T0, units = "mins")), 1), " min")
