# Sense Foraging Scale, Study 2b follow-up: retest reliability and replacement statements for U4

FILED on OSF on 23 November 2026 as osf.io/cjgv8 (linked to osf.io/d4a5u). The filed registration is authoritative; this file is the text it was filed from, and the authors and invitation seed are given there.

## 1. Study information

### Title
Sense Foraging Scale, Study 2b follow-up: retest reliability and replacement statements for U4

### Authors
[AT FILING]

### Description
Study 2b (osf.io/d4a5u; n = 720, 13–15 November 2026) confirmed the structure of the 8-statement Sense Foraging Scale. One statement, U4 ("Even when I pause to take in what is around me, I react to stress the same way", reverse-keyed), loaded .18 on the content factor; it contributes little beyond balancing agreement (acquiescence) in the summed score. Retest reliability was not tested.

This follow-up invites a random sample of Study 2b's participants back 14–21 days after their first session. They answer the scale again, plus ten new statements written after Study 2b's results were seen. A random half see the nine vignettes before the scale, as in Study 2b; the other half see only the introduction. Its aims:

- **(a) Retest reliability** of the 8, and its measurement invariance across the two occasions. This is the main aim.
- **(b) A replacement for U4,** chosen among nine reverse-keyed candidates by a rule fixed here. The choice is provisional until a new sample confirms it.
- **(c) What separates sense foraging from FFMQ Observing.** A test of whether the motive for noticing (interest vs checking for a problem) does it.
- **(d) Administration without the vignettes.** Whether the 8's scores and structure are the same when the vignettes are left out.

### Hypotheses

- **R1. Retest reliability.** In the vignette arm, the observed score of the 8 has a retest ICC (two-way, absolute agreement, single measurement) whose 95% lower bound is at least .70. We expect .75–.85.
- **R2. Longitudinal invariance.** In the vignette arm, the 8's measurement model holds across the two occasions through the loadings step, judged by Study 2b's H8 rule (non-invariant when Δ scaled CFI < −.010 and Δ scaled RMSEA > .015), with partial invariance allowed as in H8.
- **R3. Replacement rule** (a decision rule, not a hypothesis). Section 5 gives it in full. Its outcome is one of: one candidate chosen, or none eligible.
- **R4. Motive.**
  - **R4a.** C9, scored toward vigilance (unreversed), correlates more positively than the 8 with ASI-3 Physical Concerns and with SPSQ-SF Sensory Discomfort (both from the first session). Holds when the difference's 95% CI is above 0 for both.
  - **R4b.** C10 (curious noticing) has a keyed content loading of at least .40 when added to the 8, and larger than C9's keyed content loading. Holds when C10's lower bound exceeds .40 and the difference's 95% CI is above 0.
  - **R4c.** Net of the 8's content factor, C9 (unreversed) is predicted by FFMQ Observing (first session). Holds when the coefficient's 95% CI is above 0.
- **R5. The vignettes.**
  - **R5a. Scores.** The 8's second-session observed score is equivalent across arms, adjusting for the first-session score: the standardized arm difference's 90% CI lies within ±0.20.
  - **R5b. Structure.** At the second session, the 8's measurement model is invariant across arms through the loadings step, by the H8 rule.

## 2. Design plan

### Study type
A repeated-measures follow-up of an existing sample, with a new questionnaire block and one randomized between-participants factor (vignettes shown or not).

### Blinding
Participants are not told that there are two arms. The analysis code is written and checked on simulated data before any follow-up data exist, run on the soft launch in permuted mode (each item's answers shuffled across participants), and run on the real answers once.

### Study design
One session, about 8 minutes in the vignette arm and 5–6 minutes in the other, 14–21 days after the participant's Study 2b session:

1. **The introduction:** Study 2b's three paragraphs on the two modes, unchanged, for everyone.
2. **The vignettes, vignette arm only:** Study 2b's nine vignettes (`sf2b-vignettes`), unchanged.
3. **The scale:** Study 2b's 13 statements and attention check (`sf2b-scale`), unchanged: same order, same two pages, response scale 1 Strongly disagree to 6 Strongly agree, no midpoint, "Prefer not to answer".
4. **The candidates** (`sf2b-retest-candidates`): ten statements (Appendix A) and one attention check, on one page, in a per-participant random order (recorded), with C9 and C10 at least four positions apart. Same response scale.
5. **FFMQ Observing:** the three Observing items of the FFMQ-15, unchanged in wording and response scale, on their own.
6. **Change since the first session:** one question on starting, stopping or changing a regular practice.
7. **Debrief.**

### Randomization
- **Arm:** 1:1 in seeded permuted blocks of four (two of each arm), drawn when the participant reaches the session's first step, in order of arrival. The draw is stable on reload and recorded with its time and position in the sequence. The seed is `sf2b-retest-2026-11-21` (`studies.design_seed`, set on the platform on 23 November 2026, before any participant was invited).
- **Candidates' order:** seeded per participant, stable on reload and recorded with the answers. C9 and C10 are kept at least four positions apart, and the attention check never comes first or last. Because of these constraints, the orders are not equally likely; each statement's position is recorded and can be modelled.
- **Invitation sample:** a simple random sample of approved Prolific submissions to Study 2b (main and pilot), drawn by script with a recorded seed.

## 3. Sampling plan

### Existing data
Study 2b's data exist and have been analysed (registered and exploratory analyses). The first-session data used here (the scale and every validity measure) come from that dataset. The ten candidate statements were written after Study 2b's results were seen, with the aim of replacing U4. No follow-up data exist at filing.

### Data collection procedures
- **Eligible to be invited:** Study 2b participants whose submission was approved on Prolific, pilot included.
- **Invitation:** 400 drawn at random (seed `[AT FILING]`) and invited through a Custom Allowlist on a new Prolific study that opens the follow-up session of the same Study 2b study on the same platform.
- **Pay:** £12.71 an hour, prorated on the vignette arm's soft-launch median completion time, the same reward in both arms, paid regardless of answers.

### Sample size
- **Invited and places:** 400 invited; places capped at 320.
- **Expected:** about 300 completions, about 150 per arm.

### Sample size rationale
- **R1 (vignette arm, n ≈ 150):** if the true ICC is .80, power to show a lower bound above .70 is about 80%; the 95% CI is about ±.06.
- **R3 and R4 (both arms, n ≈ 300):** standardized loadings have an SE of about .04, enough to separate candidates whose loadings differ by .10; a difference between dependent correlations of .30 and .15 is detectable at p < .05.
- **R5a:** with the first-session score as a covariate (expected r about .80), the SE of the standardized arm difference is about .07, giving about 80% power to show equivalence within ±0.20 when the true difference is 0.
- **R5b:** with about 150 per arm, the invariance test can miss small differences; this is stated as a limitation of the result.

### Stopping rule
Collection closes at 320 completions or at the end of 6 December 2026, whichever comes first. That date is day 21 for the main sample (session 15 November).

## 4. Variables

### Manipulated variables
Arm: the nine vignettes shown or not, after the introduction and before the scale.

### Measured variables
- **The 8, the 10 and the 13** at both occasions.
- **C1–C10** at the second occasion.
- **FFMQ Observing** at both occasions (within the full FFMQ-15 at the first, on its own at the second).
- **Every other Study 2b measure** at the first occasion only.
- **The practice-change question.**
- **Session dates.** The interval is in days between the two sessions' starts.

### Indices
- **The 8's observed score:** the mean after reverse-scoring (7 − x), with 7 of 8 answered (Study 2b's rule).
- **The 7:** the 8 without U4, 6 of 7 answered.
- **The 8 with U4 replaced** by candidate Ci: the same rule.
- **FFMQ Observing:** the mean of its three items.

## 5. Analysis plan

### Statistical models
Settings throughout are Study 2b's:
- items ordinal, WLSMV, theta parameterization, missing = "pairwise", conditional.x = FALSE;
- the agreement factor RI (loadings fixed at 1 on every unrecoded statement, variance free, orthogonal to the content factor S).

**R1 (vignette arm).**
- **The test:** ICC(A,1) on the observed score of the 8 at the two occasions, with its 95% CI (F-distribution).
- **Also reported, not tested:**
  - the same ICC in the no-vignette arm and in both arms pooled;
  - the same ICC for the 7, the 10 and FFMQ Observing;
  - SEM = SD × √(1 − ICC) and the smallest detectable change, 1.96 × √2 × SEM;
  - the difference between the 8's and Observing's ICC, with a 2,000-resample bootstrap CI (Observing's second answers were given outside the full FFMQ-15, which may lower its ICC);
  - the latent retest correlation of S from R2's model.

**R2 (vignette arm).**
- **Model:** a two-occasion model of the 8. S1 and S2 correlate freely. RI1 and RI2 load 1 on each occasion's unrecoded statements; they are correlated with each other and orthogonal to S1 and S2. Each statement's residuals correlate across occasions.
- **Steps:** configural, thresholds, loadings (Wu & Estabrook, 2016), judged by the H8 rule above, with up to four items released (best CFI first). Categories with fewer than five answers at either occasion are merged toward the centre.
- **Also reported:** the same model in both arms pooled.

**R3, the replacement rule (both arms).**
- **Model:** for each reverse-keyed candidate Ci (C1–C9), the H1 model is fitted to the second occasion's answers to the 8 with U4 replaced by Ci.
- **Ci is eligible when all of the following hold:**
  1. Study 2b's registered H1 rule holds for that set (osf.io/d4a5u, H1).
  2. Ci's keyed standardized content loading is at least .40.
  3. "Prefer not to answer" on Ci is at most 5%.
  4. The share answering 5 or 6 on Ci is between 15% and 85%.
  5. No residual correlation between Ci and any of the other seven exceeds .15 in absolute value.
  6. In models of the set plus the first occasion's PSS-4, and separately plus ASI-3 Physical Concerns, no residual correlation between Ci and an item of that measure exceeds .15 in absolute value. (The cut is .15 rather than .10 because, in simulations at n ≈ 300, residuals of truly unrelated pairs had an SD of about .06, so a .10 cut rejected a clean candidate more often than not.) This guards against a replacement that relates to stress through its wording, as U4 does.
- **Choosing among eligible candidates,** in order:
  1. the highest keyed content loading;
  2. within .02 of the highest, the smaller agreement loading;
  3. then the smaller absolute correlation with PSS-4.
- **If none is eligible:** no replacement is named.
- **Reported for every candidate:** the six criteria, its latent correlations with the first occasion's validity measures, and its loading in each arm.
- **Reported for the chosen one:** ω, α, the agreement share of the observed score, the observed r with the registered 8, and the latent r with FFMQ Observing.

**R4 (both arms).**
- **R4a:** one model per criterion, holding S (the 8 at the second occasion), C9 unreversed as a single-indicator factor, and the criterion's factor (first occasion, Study 2b's specification). The difference r(C9, x) − r(S, x) is a defined parameter with a delta-method CI.
- **R4b:** the H1 model of the 8 plus C9 and C10 (second occasion); the difference of their keyed loadings is a defined parameter.
- **R4c:** C9 unreversed regressed on S (second occasion) and on the FFMQ Observing factor (first occasion), in one model.

**R5 (arm comparison).**
- **R5a:** a linear model of the second-session observed score of the 8 on arm and the first-session observed score. The arm coefficient is standardized by the first-session SD; equivalence holds when its 90% CI lies within ±0.20 (two one-sided tests, α = .05 each).
- **R5b:** a two-group model of the 8 at the second session (vignette vs no-vignette arm), configural, thresholds, loadings, by the H8 rule with partial invariance allowed.
- **Also reported, not tested:** the H1 rule's fit in each arm; the arm difference in the 8's ICC with a bootstrap CI; the arm difference in the agreement factor's mean.

### Transformations
- **"Prefer not to answer"** is set to missing before anything else.
- **Reverse-keyed statements** are scored 7 − x for observed scores (the 8's, the 7's, the 8 with a replacement). In the factor models they enter unrecoded, with negative loadings, as in Study 2b; keyed loadings are reported with the sign reversed.
- **C9 for R4** enters unreversed (scored toward vigilance), as stated in R4a–c.
- **Scores** are the mean of the answered items, under the minimum-answered rules in Section 4. FFMQ Observing is the mean of its three items on its 1–5 scale, at both occasions.
- **Sparse categories:** in the ordinal models, a response category with fewer than five answers at either occasion (R2) or in either arm (R5b) is merged with its neighbour toward the centre, the same merge applied to both occasions or arms.
- **R5a's standardization:** the arm coefficient is divided by the SD of the first-session observed score of the 8.
- **Interval:** days between the starts of the two sessions (each session's first step entry, as in Study 2b), counted as whole calendar days (UTC dates).
- **Attention checks:** each is scored pass or fail against its instructed answer ("Agree" for Study 2b's check, "Disagree" for the candidates' check).
- No other transformation (no winsorizing, no log or rank transforms, no outlier removal).

### Inference criteria
95% CIs as stated for each hypothesis (90% for R5a's equivalence test). No correction across R1–R5, which test different questions. Within R4a, both comparisons must hold.

### Data exclusion
- **Included:** every invited Study 2b participant who opened the follow-up session (entered a step or submitted a questionnaire). A follow-up session that was created but never opened is counted in the participant flow and not analysed.
- **Excluded, in this order, each counted in the participant flow:**
  1. staff test enrollments;
  2. participants Study 2b excluded from its analyses (not in its analysable sample), so the first-occasion sample is Study 2b's;
  3. participants who did not submit the second session's scale;
  4. participants failing both of the second session's attention checks (the scale's, answer "Agree"; the candidates', answer "Disagree"). A check not reached counts as not failed, as in Study 2b.
- **Flagged and kept:**
  - an interval outside 14–21 days. A sensitivity analysis leaves these participants out and reports its decisions beside the primary ones;
  - failing one of the two attention checks.
- **Submissions:**
  - each questionnaire's first complete submission, by the server's clock, is used;
  - a later re-entry never replaces it;
  - a row the platform flags as a double submission (a byte-identical copy within 5 seconds) is dropped.
- **Partial sessions:** a participant who submitted the scale but stopped before a later questionnaire is kept. They are missing from analyses that need the later questionnaire.
- **No other exclusions:** none on completion time, response patterns or outliers.

### Missing data
Pairwise in the models; the observed-score rules above for scores.

### Exploratory analysis
- The vignette separation score's retest reliability (vignette arm).
- Whether the practice-change question moderates score change.
- The candidates' loadings at the first occasion's model positions.
- A motive factor from C9 and C10 beside S.
- Whether the vignette separation score at the first session moderates the arm difference.

## 6. Other

The chosen replacement, if any, is provisional. It was chosen from these participants' answers among candidates written after Study 2b's results, so its loading is optimistic. It is confirmed only by a new sample, with the 8-with-replacement as its registered scale.

### References
- Koo, T. K., & Li, M. Y. (2016). A guideline of selecting and reporting intraclass correlation coefficients for reliability research. *Journal of Chiropractic Medicine, 15*(2), 155–163.
- Lakens, D. (2017). Equivalence tests: A practical primer for t tests, correlations, and meta-analyses. *Social Psychological and Personality Science, 8*(4), 355–362.
- Terwee, C. B., et al. (2007). Quality criteria were proposed for measurement properties of health status questionnaires. *Journal of Clinical Epidemiology, 60*(1), 34–42.
- Wu, H., & Estabrook, R. (2016). Identification of confirmatory factor analysis models of different levels of invariance for ordered categorical outcomes. *Psychometrika, 81*(4), 1014–1045.

## Appendix A. The candidate statements

Response scale and instruction as Study 2b's scale. Presented in a per-participant random order.

| Id | Statement | Keyed |
|---|---|---|
| C1 (sfr_01) | Ordinary sights and sounds hold little interest for me | reversed |
| C2 (sfr_02) | Stopping to look at or listen to my surroundings tends to bore me | reversed |
| C3 (sfr_03) | I find it dull to pay attention to how ordinary things smell, taste or feel | reversed |
| C4 (sfr_04) | How my body feels from moment to moment doesn't interest me much | reversed |
| C5 (sfr_05) | Once I know what something looks or sounds like, I stop paying attention to it | reversed |
| C6 (sfr_06) | Familiar places have nothing new to offer my senses | reversed |
| C7 (sfr_07) | Spending time in the sensing mode does little for me | reversed |
| C8 (sfr_08) | When I have a spare moment, I use it to get something done | reversed |
| C9 (sfr_09) | When I notice sounds around me or sensations in my body, it is usually because I am checking for a problem | reversed |
| C10 (sfr_10) | When I notice sounds around me or sensations in my body, it is usually because they interest me | forward |
| check | To show that you are reading each statement, please select "Disagree" for this one. | check (2) |
