# 09: every registered decision on one line (09_decisions.csv), the numbers behind them
# (09_report_retest.json, aggregates only) and a markdown summary (09_summary.md).
# When the interval sensitivity run exists (output/<tag>_in_window/), its decisions are
# reported beside the primary ones.

# Set Up ---------
## Load libraries ---------
packages <- c("dplyr", "jsonlite", "data.table", "lavaan", "psych", "irr", "MASS")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
for (thispack in packages) {
  library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE)
}

source("study2b/retest/analysis/config.R")
stopifnot(!SFR$in_window)
rd <- function(f, tag = SFR$tag) { p <- sfr_out(f, tag = tag); if (file.exists(p)) fromJSON(p, simplifyVector = FALSE) else NULL }
f <- function(x, d = 3) if (is.null(x) || length(x) == 0 || (length(x) == 1 && is.na(x))) "NA" else formatC(as.numeric(x), format = "f", digits = d)
ci <- function(l, u) sprintf("[%s, %s]", f(l), f(u))
yn <- function(x) if (isTRUE(x)) "holds" else "does not hold"

decisions_of <- function(tag) {
  r1 <- rd("02_r1_decision.json", tag); r2 <- rd("03_r2_decision.json", tag); r3 <- rd("04_r3_decision.json", tag)
  r4 <- rd("05_r4_decision.json", tag); r5 <- rd("06_r5_decision.json", tag)
  if (any(vapply(list(r1, r2, r3, r4, r5), is.null, TRUE))) return(NULL)
  last_step <- function(steps) { s <- steps[[length(steps)]]; sprintf("%s: CFI %s, RMSEA %s (delta CFI %s, delta RMSEA %s)%s", s$step, f(s$cfi), f(s$rmsea),
                                                                     f(s$d_cfi), f(s$d_rmsea), if (nzchar(s$released %||% "")) paste0("; released ", s$released) else "") }
  a <- r4$R4a$models
  rows <- list(
    list("R1", "ICC(A,1) of the 8, vignette arm: 95% lower bound >= .70", yn(r1$R1$holds),
         sprintf("ICC %s %s, n %s; SEM %s, SDC %s", f(r1$R1$icc), ci(r1$R1$lower, r1$R1$upper), r1$R1$n, f(r1$R1$sem), f(r1$R1$sdc))),
    list("R2", "the 8 invariant across occasions through loadings, vignette arm", yn(r2$R2$holds),
         paste0(last_step(r2$R2$steps), sprintf("; latent retest r %s %s", f(r2$R2$latent_retest_r$est), ci(r2$R2$latent_retest_r$lower, r2$R2$latent_retest_r$upper)))),
    list("R3", "replacement rule (decision rule)", r3$R3$outcome,
         if (is.null(r3$R3$chosen)) sprintf("eligible: %s", paste(unlist(r3$R3$eligible), collapse = ", ")) else
           sprintf("chosen %s (%s), by %s; eligible: %s", r3$R3$chosen_label, r3$R3$chosen, r3$R3$decided_by, paste(unlist(r3$R3$eligible), collapse = ", "))),
    list("R4a", "C9 more positive than the 8 with ASI-3 PC and SPSQ-SF SD (both CIs above 0)", yn(r4$R4a$holds),
         paste(vapply(names(a), function(x) sprintf("%s: d %s %s", x, f(a[[x]]$difference$est), ci(a[[x]]$difference$lower, a[[x]]$difference$upper)), ""), collapse = "; ")),
    list("R4b", "C10 keyed loading lower bound > .40 and above C9's", yn(r4$R4b$holds),
         sprintf("C10 %s %s, C9 %s, difference %s %s", f(r4$R4b$keyed_c10$est), ci(r4$R4b$keyed_c10$lower, r4$R4b$keyed_c10$upper), f(r4$R4b$keyed_c9$est),
                 f(r4$R4b$difference$est), ci(r4$R4b$difference$lower, r4$R4b$difference$upper))),
    list("R4c", "C9 predicted by FFMQ Observing net of S (CI above 0)", yn(r4$R4c$holds),
         sprintf("b %s %s; standardized %s", f(r4$R4c$b_observing$est), ci(r4$R4c$b_observing$lower, r4$R4c$b_observing$upper), f(r4$R4c$std_observing$est))),
    list("R5a", "arm difference in the T2 8, adjusted for T1: 90% CI within +/-0.20", yn(r5$R5a$holds),
         sprintf("d %s, 90%% CI %s, TOST p %s, n %s", f(r5$R5a$d), ci(r5$R5a$ci90[[1]], r5$R5a$ci90[[2]]), signif(r5$R5a$p_tost, 3), r5$R5a$n)),
    list("R5b", "the 8 at T2 invariant across arms through loadings", yn(r5$R5b$holds), last_step(r5$R5b$steps)))
  dplyr::bind_rows(lapply(rows, function(r) data.frame(hypothesis = r[[1]], test = r[[2]], result = r[[3]], estimate = r[[4]])))
}

dec <- decisions_of(SFR$tag)
if (is.null(dec)) stop("a decision file is missing in ", sfr_out(""), ": run 01-06 first")
sens_tag <- paste0(SFR$tag, "_in_window")
sens <- decisions_of(sens_tag)
if (!is.null(sens)) dec <- dplyr::left_join(dec, dplyr::rename(dplyr::select(sens, hypothesis, result, estimate),
                                                              result_in_window = result, estimate_in_window = estimate), by = "hypothesis")
fwrite(as.data.table(dec), sfr_out("09_decisions.csv"))

flow <- fread(sfr_out("01_flow.csv"))
r1 <- rd("02_r1_decision.json"); r3 <- rd("04_r3_decision.json")
report <- list(study = "Sense Foraging Study 2b follow-up (retest)", mode = SFR$mode, data = SFR$data, tag = SFR$tag,
               written = format(Sys.time(), "%Y-%m-%d %H:%M"),
               software = list(R = R.version.string, lavaan = as.character(packageVersion("lavaan")), psych = as.character(packageVersion("psych")),
                               irr = as.character(packageVersion("irr"))),
               flow = flow, decisions = dec, sensitivity_in_window = if (!is.null(sens)) list(tag = sens_tag, flow = fread(sfr_out("01_flow.csv", tag = sens_tag))) else NULL,
               r1 = r1, r2 = rd("03_r2_decision.json"), r3 = r3, r4 = rd("05_r4_decision.json"), r5 = rd("06_r5_decision.json"))
if (SFR$mode == "permuted") report$note <- "PERMUTED: every item's answers shuffled across participants; every estimate is noise by construction."
write_json(report, sfr_out("09_report_retest.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null")

## Markdown summary ---------
md_table <- function(df) {
  df <- as.data.frame(df); esc <- function(x) gsub("|", "\\|", as.character(x), fixed = TRUE)
  c(paste0("| ", paste(names(df), collapse = " | "), " |"), paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
    apply(df, 1, function(r) paste0("| ", paste(esc(r), collapse = " | "), " |")))
}
cand <- dplyr::bind_rows(lapply(r3$candidates, function(x) data.frame(
  candidate = x$label, keyed_loading = f(x$keyed_loading), agreement = f(x$agreement_loading), pna = f(x$pna_share), top_5_6 = f(x$top_share),
  resid_7 = f(x$max_resid_with_seven), resid_pss4 = f(x$max_resid_pss4), resid_asi = f(x$max_resid_asi_pc),
  h1 = if (isTRUE(x$h1_supported)) "yes" else "no", vignettes = f(x$loading_vignettes), no_vignettes = f(x$loading_no_vignettes),
  eligible = if (isTRUE(x$eligible)) "yes" else "no", failed = x$failed_criteria %||% "")))
icc <- dplyr::bind_rows(lapply(r1$icc_table, function(x) data.frame(sample = x$sample, measure = x$label, n = x$n, icc = f(x$icc),
                                                                    ci95 = ci(x$lower, x$upper), sem = f(x$sem), sdc = f(x$sdc))))
md <- c(sprintf("# Study 2b follow-up: decisions (%s)", SFR$tag), "",
        sprintf("Written %s. Mode `%s`, data `%s`.%s", report$written, SFR$mode, SFR$data,
                if (SFR$mode == "permuted") " **Permuted: every estimate below is noise by construction.**" else if (SFR$mode == "simulated") " **Simulated data.**" else ""),
        "", "## Sample", "", md_table(flow), "", "## Decisions", "", md_table(dec), "",
        "## R1: ICC(A,1) by arm and measure", "", md_table(icc), "",
        sprintf("8 minus Observing (vignette arm): %s %s, %s resamples.", f(r1$difference_8_minus_observing$vignettes$estimate),
                ci(r1$difference_8_minus_observing$vignettes$ci[[1]], r1$difference_8_minus_observing$vignettes$ci[[2]]), r1$difference_8_minus_observing$vignettes$resamples), "",
        "## R3: every candidate", "", md_table(cand), "",
        if (!is.null(r3$chosen)) sprintf("Chosen %s: omega %s, alpha %s, agreement share of the observed score %s, observed r with the registered 8 %s, latent r with FFMQ Observing %s %s.",
                                         r3$chosen$label, f(r3$chosen$omega), f(r3$chosen$alpha), f(r3$chosen$agreement_share_observed),
                                         f(r3$chosen$observed_r_with_registered_8), f(r3$chosen$latent_r_with_ffmq_observing$r),
                                         ci(r3$chosen$latent_r_with_ffmq_observing$lower, r3$chosen$latent_r_with_ffmq_observing$upper)) else "No replacement named.",
        "", if (!is.null(sens)) sprintf("Sensitivity (intervals outside 14-21 days left out): columns `result_in_window` and `estimate_in_window`; outputs in `output/%s/`.", sens_tag) else
          "Sensitivity run (SFR_IN_WINDOW=1) not found.")
writeLines(md, sfr_out("09_summary.md"), useBytes = TRUE)
print(as.data.table(dec)[, .(hypothesis, result, estimate)])
sfr_log("report: ", sfr_out("09_summary.md"))
