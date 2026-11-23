# Sense Foraging Study 2b follow-up (retest): analysis pipeline (R)

The analysis the follow-up's preregistration specifies (`study2b/retest/preregistration_draft.md`, Section 5; once filed on OSF, OSF governs): retest reliability of the 8 (R1), its invariance across the two occasions (R2), the replacement rule for U4 (R3), motive (R4a–c) and the vignette arms (R5a–b). Written and checked on simulated data before any follow-up data exist. Every place where the registration allows more than one reading carries a comment starting `PREREG:`, listed at the end.

Study 2b's own code is reused, not copied: `config.R` sources `study2b/analysis/config.R` and `sf2b_models.R`, so every model setting (ordinal, WLSMV, theta, `missing = "pairwise"`, `conditional.x = FALSE`; S variance 1; RI loadings fixed 1 on every unrecoded statement, variance free, orthogonal to S and to validity factors), the H1 rule (`sf2b_h1`), the validity specification (`sf2b_validity_syntax`), the H8 invariance procedure (`sf2b_run_mg`) and the scoring rule (`sf2b_score`) are Study 2b's.

## Data (never in this repo)

- **Where:** `SFR_DATA_DIR` (default `F:/radlab_data/sf_study2b_retest`), local and unsynced: `raw/` (the follow-up's export; `simulated_t2*.json`), `sim_t1/` (Study 2b's simulated world, simulated runs only), `derived/` (R objects per tag), `output/<tag>/`.
- **T1** is Study 2b's prepared object, read through Study 2b's own `config.R`: `sf2b_derived("sf2b")` under `SF2B_DATA_DIR` (real mode: Study 2b's folder, default `F:/radlab_data/sf_study2b`, mode `real`; permuted mode: Study 2b's `permuted` object). Its exclusions are Study 2b's: only its analysable participants have T1 rows. Joined on the participant code (the follow-up lands in the same 2b enrollment).
- **T2, real:** `01_prepare.R`'s `sfr_read_real_t2()` is a **stub that stops**: the export format is not known yet. It must return the rows the simulator writes: one `session` row per participant (`participant`, `is_test`, `arm`, `t1_started_at`, `t2_started_at`, `session_completed`) and one `questionnaire` row per submission (`participant`, `slug`, `received_at`, `resubmission_of`, `responses`). The export therefore has to carry both sessions' start times.
- **Instrument ids** (`config.R`, checked by `sfr_check_materials()` against `study2b/materials/`; a mismatch stops the run, a missing file stops a real run): `sf2b-retest-candidates` (`sfr_01`–`sfr_10`, C1–C9 reverse-keyed, C10 forward; check `sfr_attn_disagree`, correct value 2), `sf2b-ffmq-observing` (`ffmq_01`, `ffmq_06`, `ffmq_11`), `sf2b-retest-practice` (`sfrp_change`: no / started / stopped / changed_freq). The scale at T2 is `sf2b-scale`, unchanged. The arm and both sessions' start times are expected on the session record (the export's shape is not yet fixed).

## Modes (`SFR_MODE`)

| Mode | Data | Tag (`output/<tag>/`) |
|---|---|---|
| `simulated` | T1 = Study 2b's simulator, run into `sim_t1/`; T2 from known values (`00_simulate.R`) | `simulated`; with `SFR_ARM_EFFECT=0.4`, `simulated_arm0.4` |
| `permuted` | every item's answers (T1 scale, every T1 validity measure, T2 scale, candidates with their "Prefer not to answer", T2 Observing) shuffled across the participants who answered that questionnaire; arm, dates, checks and exclusions real. `SFR_DATA=real` (default, the soft launch) or `simulated` | `permuted`, `permuted_sim` |
| `real` | the answers. **Only after the registration is filed** | `real` |

`SFR_IN_WINDOW=1` is the registered sensitivity analysis (intervals outside 14–21 days left out), tag `<tag>_in_window`; `run_all.R` runs it after the primary run, and `09_report.R` reports both.

## Steps (`run_all.R`, from the repo root)

```
SFR_MODE=simulated Rscript study2b/retest/analysis/run_all.R
SFR_MODE=simulated SFR_ARM_EFFECT=0.4 Rscript study2b/retest/analysis/run_all.R
SFR_MODE=permuted SFR_DATA=simulated Rscript study2b/retest/analysis/run_all.R
```

0. **`00_simulate`** (simulated only). T1: Study 2b's `00_simulate.R` and `01_prepare.R`, unchanged, into `sim_t1/` (built once; `SFR_SIM_REBUILD=1` rebuilds). T2 from the 2b simulator's own latent scores: S2 = ρ_S·S1 + …, agreement .70, each statement's own part .40 (its T1 value drawn from its posterior given the T1 answer, so the joint distribution is exact); ρ_S calibrated so the 8's population ICC(A,1) is .80. 400 invited from completed 2b sessions; 320 complete, 4 stop after the scale, 3 staff tests. Arm 1:1. Candidates: C2 strong (.78); C8 bad (.15, 92% answer 5–6); C6 8% "Prefer not to answer"; C7 carries .35 of the T1 PSS-4 factor; C9 = −.20 S2 + .35 ASI-3 PC + .30 SPSQ-SF SD + .30 FFMQ Observing; C10 .60. Intervals 14–21, 12% at 22–23. Planted mess: staff tests, returning 2b exclusions, both checks failed, one failed, a flagged resubmission, a later re-entry.
1. **`01_prepare`:** first complete submission per questionnaire (flagged resubmissions dropped first); exclusions (staff tests; not in Study 2b's analysable set; no T2 scale; both T2 checks failed, a check not reached is not a failure); flags (one check; interval outside 14–21); the permutation; scores (the 8, the 7, the 10 with Study 2b's rule; Observing the mean of three).
2. **`02_r1_icc`:** R1; ICC(A,1) with McGraw & Wong's F-based CI, computed from the two-way ANOVA and checked on every estimate against `irr::icc` and `psych::ICC` (stops if they differ); by arm and pooled; the 8, the 7, the 10, Observing; SEM, SDC; bootstraps (2,000) of the 8 − Observing difference and of the arm difference in the 8's ICC.
3. **`03_r2_invariance`:** R2, vignette arm and pooled; two-occasion model (S1 ~~ S2 free; RI1, RI2 correlated, orthogonal to S; residuals correlated across occasions); configural, thresholds, loadings by H8's rule with up to four releases; the latent retest correlation.
4. **`04_r3_replacement`:** R3; the six criteria for C1–C9 (and C10 and U4, reported); the tie-break; every candidate's latent correlations with every T1 validity measure and its loading in each arm; the chosen one's ω, α, agreement share, observed r with the 8 and latent r with FFMQ Observing. About 200 models in parallel.
5. **`05_r4_motive`:** R4a (delta-method difference of correlations, two models), R4b (defined standardized keyed loadings), R4c (C9 on S and Observing).
6. **`06_r5_arms`:** R5a (linear model, TOST, 90% CI within ±0.20), R5b (`sf2b_run_mg` by arm); H1 by arm; the agreement factor's mean by arm.
9. **`09_report`:** `09_decisions.csv` (one line per registered decision, with the sensitivity run's beside it), `09_report_retest.json` (aggregates only), `09_summary.md`.
99. **`99_check_recovery`** (simulated only): `99_recovery.csv`, pass or fail per planted truth.

## Validated

On simulated data, 21 November 2026 (seed 20261203; Study 2b's simulator at its seed 20261199; 2,000 resamples; 20 workers). 327 follow-up sessions, 314 analysable (154 vignette arm, 160 without).

- **Simulated, arm effect 0:** all 32 checks in `99_recovery.csv` pass. Every planted exclusion, flag and repeat submission handled as registered. R1: ICC .805 [.741, .854], population .798; own ICC equals `irr` and `psych` to 3e-16. R2 holds; latent retest r .928 [.876, .981], ρ_S .909. R3: C2 chosen (keyed loading .80, population .78); C6 (criterion 3), C7 (criterion 6, PSS-4 residual .27), C8 (criteria 2, 4) and C9 (criteria 2, 6) ineligible; candidate loadings within RMSE .038. R4a holds (ASI d .365 [.171, .559], population .367; SPSQ d .289 [.091, .488], population .267); R4b holds (C10 .588 [.495, .681], C9 .079); R4c holds (b .314 [.138, .491], population .302). R5a equivalent (d .022, 90% CI [−.107, .152]); R5b holds. The interval sensitivity run gives the same decisions.
- **Simulated, arm effect 0.4 SD:** R5a fails as it should (d .428, 90% CI [.303, .553]; the 95% CI covers .40). 31 of 32 checks: in this draw **C2 failed criterion 6 by sampling noise** (largest residual with an ASI-3 item .110 against the .10 cut), so C3 and C5 tied within .02 and tie-break 2 chose C5.
- **Permuted, on simulated data:** runs end to end (about 7 minutes; models on structureless data fail or wander, as expected; every failure is counted, none stops the run). R3 names no replacement; R1 ICC −.15.

**Criteria 5 and 6: cut raised from .10 to .15 (Norm, 23 November 2026).** At .10, residual correlations of clean candidate–item pairs (SD .059) let a clean candidate pass criterion 6's ten residuals about 38% of the time and criterion 5's seven about 51%; C1 and C4 (primary run) and C2 (arm run) failed by noise. Rerun at .15 on 23 November (same seeds, arm effect 0): 32 of 32 checks pass; C2 chosen; eligible C2, C3, C4, C5; normal-approximation pass rates for a clean candidate .89 (criterion 6) and .92 (criterion 5). C1 still failed criterion 6 (largest ASI-3 residual .162). Clean-pair residuals have mean about 0 for both measures (PSS-4 −.016, SD .049; ASI-3 −.007, SD .065), so this is chance, not a misspecification: with six ASI-3 items a clean candidate exceeds .15 about one time in eight.

## Readings of the preregistration (search the scripts for `PREREG:`)

- **Instrument ids (config).** As in the materials of 21 November 2026; the arm's and the session dates' field names on the export are still to be fixed (01's reader stub).
- **Permuted T1 (config).** A permuted run reads Study 2b's *permuted* prepared object, so it never holds real first-session answers, and shuffles again within the follow-up's sample.
- **No T2 scale (01).** Excluded and counted; Section 5 does not list it, but nothing can be analysed without it.
- **Interval (01).** Whole calendar days (UTC) between the two sessions' starts: 6 December after 15 November is day 21, inside the window (Section 3's stopping rule).
- **Study 2b's exclusions (01).** Anyone not in Study 2b's analysable set (its `meta`).
- **FFMQ Observing score (01).** Mean of its three items, Study 2b's 80% rule (all three answered).
- **ICC sample (02).** Each ICC uses the participants with both occasions' scores for that measure; in a bootstrap resample, each ICC of a difference uses that resample's complete pairs; the arm-difference bootstrap is stratified by arm.
- **SEM (02).** SD is the two occasions' pooled SD (square root of the mean of the two variances).
- **Latent retest correlation (03).** S1 ~~ S2, standardized, in the last step that held.
- **Longitudinal sparse categories (03).** Merged identically at both occasions when a category has fewer than five answers at either.
- **R3 criteria (04).** Criterion 3's denominator is everyone who submitted the candidates; criterion 4's those who answered Ci; bounds inclusive. Criteria 5–6 read `lavResiduals(type = "cor.bentler")` of the model as fitted; criterion 2 its point estimate. A model that fails counts as not met.
- **R3 tie-break (04).** "Agreement loading" is Ci's standardized RI loading in its set's model. Step 3 applies only when the smallest agreement loadings are within .02 of each other (an exact tie cannot happen). "Correlation with PSS-4" is Ci's latent correlation with the T1 PSS-4 factor.
- **Candidates' latent correlations (04) and R4a's C9 factor (05).** Study 2b's single-item form (loading 1, residual 0, variance 1), also loaded 1 by RI because it is an unrecoded statement, so the correlation is net of agreement. R4a without RI on C9 is reported beside it.
- **Agreement share of the observed score (04).** Study 2b's 25 observed metric (MLR on the 1–6 answers).
- **R4b (05).** Standardized keyed loadings as defined parameters (theta: l / √(l² + var(RI) + 1)); checked against `standardizedSolution`.
- **R4c (05).** The Observing factor of its three items alone; RI loads 1 on C9.
- **R5a (05).** Arm coded 1 = no vignettes; SD = T1 SD over the participants in the model, both arms.
- **Agreement mean by arm (06).** 24's means model (intercepts fixed 0; S and RI means free in the no-vignette arm), only when R5b holds.
- **Sensitivity (run_all).** The interval sensitivity analysis reruns R1–R5 in full.
