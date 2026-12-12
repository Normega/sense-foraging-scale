# Sense Foraging Study 2b follow-up (retest): analysis pipeline (R)

The analysis the follow-up's preregistration specifies (`study2b/retest/preregistration_draft.md`, Section 5; once filed on OSF, OSF governs): retest reliability of the 8 (R1), its invariance across the two occasions (R2), the replacement rule for U4 (R3), motive (R4a–c) and the vignette arms (R5a–b). Written and checked on simulated data before any follow-up data exist. Every place where the registration allows more than one reading carries a comment starting `PREREG:`, listed at the end.

Study 2b's own code is reused, not copied: `config.R` sources `study2b/analysis/config.R` and `sf2b_models.R`, so every model setting (ordinal, WLSMV, theta, `missing = "pairwise"`, `conditional.x = FALSE`; S variance 1; RI loadings fixed 1 on every unrecoded statement, variance free, orthogonal to S and to validity factors), the H1 rule (`sf2b_h1`), the validity specification (`sf2b_validity_syntax`), the H8 invariance procedure (`sf2b_run_mg`) and the scoring rule (`sf2b_score`) are Study 2b's.

## Data (never in this repo)

- **Where:** `SFR_DATA_DIR` (default `F:/radlab_data/sf_study2b_retest`), local and unsynced: `raw/` (the follow-up's export; `simulated_t2*.json`), `sim_t1/` (Study 2b's simulated world, simulated runs only), `derived/` (R objects per tag), `output/<tag>/`.
- **T1** is Study 2b's prepared object, read through Study 2b's own `config.R`: `sf2b_derived("sf2b")` under `SF2B_DATA_DIR` (real mode: Study 2b's folder, default `F:/radlab_data/sf_study2b`, mode `real`; permuted mode: Study 2b's `permuted` object). Its exclusions are Study 2b's: only its analysable participants have T1 rows. Joined on the participant code (the follow-up lands in the same 2b enrollment).
- **T2, pull:** `extract.sql`, read-only, through the Supabase CLI from the radlab checkout:
  `npx supabase db query --linked --output-format json -f <path>/extract.sql > F:/radlab_data/sf_study2b_retest/raw/extract_<date>.json`.
  The study and the two sessions are named once, in its `params` CTE (real: study `1864d663…`, retest session `8cadd1cd…`, first session `a6c21f35…`; arm node `sf2b_retest_vignettes`). One row per fact, `source` = `enrollment` (every enrollment: `is_test`, the first session's start), `schedule` (each retest schedule row: status, created, completed, the retest's start), `assignment` (the arm draw: arm, `draw_index`, `assigned_at`), `questionnaire` (every retest submission with `step_index`, `received_at`, `completed_at`, `resubmission_of`, `presentation_format` and the answers with `_order` and `_timing`), `step` (the retest's step timings). It never touches `external_identities` or any Prolific id; the first session's answers come from Study 2b's own pipeline.
- **T2, read:** `01_prepare.R`'s `sfr_read_real_t2()` (real, permuted and dryrun modes) reads `SFR_EXTRACT`, else the newest `raw/extract_*.json`, into the rows the simulator writes: one `session` row per **opened** retest (a step entered or a questionnaire submitted; scheduled-but-never-opened rows are counted, not analysed) and one `questionnaire` row per submission. Both sessions' starts follow Study 2b's definition (decision 45): the earliest step entry, the first session falling back to `enrolled_at`. "Prefer not to answer" is stored by the platform as the string `"pna"` (missing; counted per candidate). It writes `01_extract.csv` (enrollments, retest rows opened / never opened / completed, arm draws, draws made before the person's retest row existed, submissions, flagged resubmissions) and `01_unread.csv` (answers that are neither a number nor `"pna"`, and response keys not read; should be empty). It stops on two enrollments with one code, two retest rows or two draws for one person, an arm other than `vignettes` / `no_vignettes`, or a submission on no opened retest.
- **Instrument ids** (`config.R`, checked by `sfr_check_materials()` against `study2b/materials/`; a mismatch stops the run, a missing file stops a real run): `sf2b-retest-candidates` (`sfr_01`–`sfr_10`, C1–C9 reverse-keyed, C10 forward; check `sfr_attn_disagree`, correct value 2; presented positions 1–11 from `_order.positions`, kept as `cand_positions`), `sf2b-ffmq-observing` (`ffmq_01`, `ffmq_06`, `ffmq_11`), `sf2b-retest-practice` (`sfrp_change`: no / started / stopped / changed_freq, stored as `{option_id, value}`). The scale at T2 is `sf2b-scale`, unchanged.

## Modes (`SFR_MODE`)

| Mode | Data | Tag (`output/<tag>/`) |
|---|---|---|
| `simulated` | T1 = Study 2b's simulator, run into `sim_t1/`; T2 from known values (`00_simulate.R`) | `simulated`; with `SFR_ARM_EFFECT=0.4`, `simulated_arm0.4` |
| `permuted` | every item's answers (T1 scale, every T1 validity measure, T2 scale, candidates with their "Prefer not to answer", T2 Observing) shuffled across the participants who answered that questionnaire; arm, dates, checks and exclusions real. `SFR_DATA=real` (default, the soft launch) or `simulated` | `permuted`, `permuted_sim` |
| `real` | the answers. **Only after the registration is filed** | `real` |
| `dryrun` | `01_prepare.R` alone, on the staff dry-run study's extract (`SFR_EXTRACT`), with a small fake T1 (never Study 2b's data); staff tests kept so the join and exclusions run. `SFR_DATA_DIR` must be set and not under `radlab_data` | `dryrun` |

### Dry run (repeatable check of the real reader)

The retired staff dry-run study (`365bf0af…`, "Sense Foraging Study 2b retest (DRY RUN, staff only) (RETIRED)": retest session `471fe9f1…`, a stub entry session `117455e8…` standing in for the first session) has real platform rows. Swap the three ids in `params` and pull into scratch (never the repo, never `radlab_data`), then run 01 alone:

```
sed -e '/::uuid AS/ { s/1864d663-d01c-5d82-91f0-3047462470c3/365bf0af-5bf1-54e9-9011-fd4aa5427c02/; s/8cadd1cd-06be-527a-b3d8-f651d9930832/471fe9f1-282b-5695-910a-e1e7d015cb45/; s/a6c21f35-a786-5bec-93eb-aebbe16f15d8/117455e8-95b0-5352-871c-ddf49a9b14cc/ }' \
  study2b/retest/analysis/extract.sql > <scratch>/extract_dryrun.sql
(cd <radlab checkout> && npx supabase db query --linked --output-format json -f <scratch>/extract_dryrun.sql > <scratch>/extract_dryrun.json)
SFR_MODE=dryrun SFR_DATA_DIR=<scratch>/out SFR_EXTRACT=<scratch>/extract_dryrun.json Rscript study2b/retest/analysis/01_prepare.R
```

The fake T1 holds the vignette arm's codes and one code not in the follow-up, so the join runs both ways. On 23 November 2026 the extract held 28 rows (6 enrollments, 3 retest schedule rows, 4 arm draws, 7 submissions, 8 step rows) and 01 gave: 3 follow-up sessions (2 vignette arm, 1 not), 1 analysable (the vignette-arm completer), 1 excluded as not in T1 (the no-vignette starter), 1 excluded for no T2 scale (the vignette starter, who stopped after the vignettes); 3 enrollments with no retest row, 1 of whom completed the stub; `01_unread.csv` empty. The draws were made at the stub session, before any retest row existed (see `01_extract.csv`).

### Permuted check on the collected data (29 November 2026)

Study 2b's own permuted object (`F:/radlab_data/sf_study2b/derived/sf2b_permuted.rds`) dates from its 13 November soft launch and holds only the pilot, so a permuted run against it analyses only the 29 retest participants from the pilot. For a full-size check, a permuted Study 2b object was built from the complete 2b data in a separate folder, leaving Study 2b's files untouched:

```
(cd <radlab checkout> && npx supabase db query --linked --output-format json -f <repo>/study2b/analysis/extract.sql > F:/radlab_data/sf_study2b_permfull/raw/extract_20261129.json)   # strip a BOM if the shell adds one
SF2B_MODE=permuted SF2B_DATA_DIR=F:/radlab_data/sf_study2b_permfull Rscript study2b/analysis/01_prepare.R
SFR_MODE=permuted SF2B_DATA_DIR=F:/radlab_data/sf_study2b_permfull SFR_EXTRACT=F:/radlab_data/sf_study2b_retest/raw/extract_20261129.json Rscript study2b/retest/analysis/run_all.R
```

Result: runs end to end (about 4 minutes). 300 follow-up sessions, 4 excluded by Study 2b's exclusions, 296 analysable (147 vignette arm, 149 without), 1 flagged for one failed check, intervals 14–16 days, `01_unread.csv` empty. The extract also held one never-opened duplicate retest row (two rows made 52 ms apart by one join); 01 now counts it and analyses the opened row (a `PREREG:` reading). The real run reads `sf2b_real.rds`, Study 2b's primary object (every participant).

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

- **Instrument ids (config).** As in the materials of 21 November 2026.
- **Follow-up session (01, reader).** A retest schedule row counts once it was opened (a step entered or a questionnaire submitted); a row scheduled and never opened is counted in `01_extract.csv`, not in the flow. A never-opened second row beside an opened one (a double join request) is therefore counted, not analysed; two opened rows for one person stop the run.
- **Session starts (01, extract).** Study 2b's definition (decision 45) for both: the earliest step entry (`participant_step_timings.entered_at`, stamped by the participant's browser); the first session falls back to `enrolled_at`, the retest to its earliest submission.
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

## Exploratory, after the one real-mode run (29 November 2026; not registered)

- **`x01_c3_swap`:** the 8, the 7 and the 8 with C3 in U4's place, against FFMQ Observing (first occasion, inside the FFMQ-15; second occasion, alone), with a paired bootstrap of the difference (1,000 resamples). Swapping a statement barely moves the overlap (latent r .745 vs .734; same-occasion .864 vs .843).
- **`x02_selection_and_seven`:** (A) an optimism bootstrap (1,000 resamples) of the rule that favoured C3, R3 with criterion 4 set aside: C3's loading corrected for selection is .59 (apparent .60), but the rule picks C3 in only 22% of resamples (none in 53%). (B) Study 2b's H1 model and rule on the 7, the 8 and 8-C3 at both occasions: the 7 meets the rule at both (CFI .99; weakest loading .49), the 8 fails it at the second occasion (U4 loads .12). It also reads Study 2b's own fits of the 7 (n = 720) and the retest ICCs.
- Study 2b's **`35_exploratory_practice_moderation`** (in `study2b/analysis/`) uses Study 2b's sample only: practice as a moderator of the 7's and Observing's correlations.

`SFR_MODE=real Rscript study2b/retest/analysis/x02_selection_and_seven.R` (about 12 minutes on 20 workers).

## Exploratory, after the simulated peer review (30 November 2026; not registered)

- **`x03_latent_stability`** (card ED5): latent retest correlations of the scale and of FFMQ Observing in one model, and their difference. R2's two-occasion model at the loadings step (`sfr_long_syntax`, unchanged) plus the same two-occasion structure for Observing's three items (thresholds and loadings equal across occasions, orthogonal to the agreement factors); rS, rO and rS − rO as defined parameters (delta-method CI) and a 1,000-resample percentile bootstrap (resamples with a standardized factor correlation outside [−1, 1] left out and counted), for the 8 and the 7, pooled and by arm. The 8 alone reproduces 03's latent retest r (to 1e-7). Identification checked per fit (finite SEs, a second start from "simple" values reaching the same fmin and the same rS and rO, no negative variances); Observing is invariant across occasions through loadings in every sample. Pooled: the 8 .836 [.790, .882], Observing .698 [.587, .808], difference .138 (delta [.038, .238], bootstrap [.024, .263], 0.8% of resamples ≤ 0); the 7 .835, difference .137 (bootstrap [.023, .264]). Vignette arm: difference .121, delta [−.034, .277], bootstrap [−.040, .327] (91 of 1,000 resamples improper); no-vignette arm .156, bootstrap [.001, .345]. Observing's latent retest r (.70) is well above its observed ICC (.52), close to its Spearman-Brown projection to seven items (.72), but still below the scale's. Writes `x03_latent_stability.csv`, `x03_observing_invariance.csv`, `x03_merges.csv`, `x03_latent_stability.json` and `derived/x03_boot_real.rds` (resample estimates).
- **`x04_invariance_difftest`** (card ER11): the scaled chi-square difference test (`lavTestLRT`, lavaan's WLSMV default, Satorra 2000) at every step of R2 (vignette arm and pooled) and R5b, beside the registered delta CFI/RMSEA rule, for the 8 (reproduces 03's and 06's chi-squares) and the 7. No step is significant (p .14–.95); the rule passes at every step. Uses Study 2b's `39_exploratory_invariance_difftest.R` functions. Writes `x04_invariance_difftest.csv`, `x04_merges.csv` and `x04_invariance_difftest.json`.

- **`x05_under2min_sensitivity`** (OSF deviation note, section 4; manuscript plan, "run first", 30 November 2026): R1 and R5a without the follow-up sessions completed in under 2 minutes on the platform clock (the retest schedule row's `completed_at` minus 01's `t2_started_at`, read from the extract 01 read with 01's own `ts_parse`), using `sfr_icc` and `sfr_tost` unchanged, for the 8 and the 7; the full sample reproduces 02 and 06 exactly or the run stops. **The count differs from the note:** 5 of the 296 analysable participants took under 2 minutes (2 vignette arm, 3 not; fastest 83 s; median 453 s; none failed a check); the 50 s session is one of the 4 Study 2b's exclusions already leave out (6 under 2 minutes over all 300 opened sessions). No other clock tried gives 3 (the step log's own span gives 1). Without the 5 (n 291): R1, the 8 in the vignette arm .759 [.680, .821] (primary .755 [.676, .817]), pooled .749 [.693, .795] (.752); the 7 vignette .762 [.684, .823], pooled .761. R5a, the 8: d -.195, 90% CI [-.315, -.075] (primary -.184 [-.302, -.065]); the 7: -.154 [-.273, -.034] (primary -.148 [-.265, -.031]). No decision changes: R1 still does not reach its .70 lower bound, and R5a still does not show equivalence. Writes `x05_durations.csv` (counts by threshold, clock and arm), `x05_under2min_sensitivity.csv` and `x05_under2min_sensitivity.json` (unrounded).
- **`x06_sfs7_rerun`** (exploratory, added 12 December 2026, Duality of Science review of the manuscript): R4a–c (05) and R5a (06) with the SFS-7 (the 8 without U4, `sf7_t1`/`sf7_t2`), the registered code with the form swapped; the 8 is rerun beside it as a reproduction check, and on simulated data its R4 and R5a values match 05 and 06 exactly. R5a for the 7 should also reproduce x05's primary value (d −.148). Writes `x06_sfs7_rerun.json`. Not registered.

`SFR_MODE=real Rscript study2b/retest/analysis/x05_under2min_sensitivity.R` (seconds).

`SFR_MODE=real Rscript study2b/retest/analysis/x03_latent_stability.R` (about 22 minutes on 20 workers; `SFR_X03_BOOT` sets the resamples) and `SFR_MODE=real Rscript study2b/retest/analysis/x04_invariance_difftest.R` (under a minute).
