# Study 2b follow-up: retest and U4 replacement candidates (plan)

Draft 18 November 2026; design settled 20 November (option B, below); registered 23 November as osf.io/cjgv8. The registration text is in `preregistration_draft.md`, beside this file. In the paper this is the follow-up to Study 3.

## Purpose

1. **Retest reliability of the 8 (the main goal).** Study 2a's registration said Study 2b would include a two-week retest; 2b's filed registration dropped it. The paper currently has to list retest reliability as untested.
2. **A replacement for U4.** U4 (sf2b_07) loads .18 on content (IRT discrimination .03) and serves only to balance agreement. Ten new statements, nine of them reverse-keyed, are tested against a rule registered in advance. The winner is provisional until a new sample confirms it.
3. **Observing vs foraging.** One candidate (C9) states vigilant noticing and one (C10) curious noticing, with the same stem, to test whether motive separates the 8 from FFMQ Observing.
4. **Administration without the vignettes.** A random half skip the nine vignettes. If the 8's scores and structure hold without them, the scale can be given as the introduction plus eight statements.

## Design decisions (settled 20 November 2026)

Norm chose option B; Zindel and the ethics board agreed (20 November).

| | Decision |
|---|---|
| D1. Where the session lives | A new Prolific study with a Custom Allowlist, whose URL points at the existing RADlab Study 2b study, so each returning person lands in their own 2b enrollment (`_shared/externalIdentity.ts`: same Prolific id, same surrogate). Norm builds the allowlist from the Prolific exports. |
| D2. The vignettes | Everyone gets the introduction. A random half (1:1, seeded permuted blocks of four, drawn at the session's first step and recorded) also get the nine vignettes; the other half go straight from the introduction to the scale. |
| D3. Sample | 300 completions: about 400 invited, places capped at 320. |
| D4. Neighbours retested | FFMQ Observing's three items only, as the stability benchmark. The full FFMQ-15 and PSS-4 are not retested (two weeks is too short for stress to move, and a second FFMQ adds nothing on separation that C9/C10 don't). |
| D5. The pilot's 62 | Eligible like everyone else. Their interval is 16–23 days if invited on 29 November; flagged, not excluded. |

## When

The retest interval is 14–21 days from each person's Study 2b session; Study 2's registration used the same window. The main sample ran on 15 November and the pilot on 13 November.

| Date | Step |
|---|---|
| 20–23 Nov | Build the candidate questionnaire, the introduction-only instrument and the follow-up session; Norm reviews it on dev.radlab.zone. Write the analysis code against simulated data. |
| 23 Nov | Filed on OSF as osf.io/cjgv8, linked to osf.io/d4a5u (done). |
| 28 Nov | Norm draws the invitation sample (seeded script on the Prolific exports) and builds the allowlist. |
| 29 Nov | Soft launch: the first 20 completions are checked in permuted mode (counts, times, crashes, the attention checks, both arms reached). Then open the rest. |
| 6 Dec | Close: day 21 for the main sample. |
| 7–8 Dec | Analysis in real mode, once. |

## The session (about 8 minutes with the vignettes, 5–6 without)

1. **The introduction:** Study 2b's three paragraphs on the two modes, unchanged, for everyone.
2. **The vignettes (vignette arm only):** the nine vignettes from `sf2b-vignettes`, unchanged.
3. **The scale:** `sf2b-scale` unchanged (the 13 statements and the attention check, same order, same two pages).
4. **The candidates:** `sf2b-retest-candidates`, new. Ten statements and one attention check, on one page, in a per-participant random order (recorded). C9 and C10 share a stem, so they are kept at least four positions apart.
5. **FFMQ Observing:** its three FFMQ-15 items, unchanged wording and response scale, on their own.
6. **Change since the first session:** one question, "Since the last study (about two weeks ago), have you started, stopped or changed a regular practice such as meditation, yoga, prayer or spending time in nature?" (No / Started / Stopped / Changed how often / Prefer not to answer).
7. **Debrief.**

Everything else the candidates are validated against (SBI, MAIA, BFI-2, NCS-6, ASI-3, SPSQ-SF, BIDR, PHQ-4, PSS-4, the full FFMQ-15, the pause) comes from the same person's Study 2b session.

## The candidates

| Id | Statement | Keyed | What it tests |
|---|---|---|---|
| C1 | Ordinary sights and sounds hold little interest for me | reversed | interest |
| C2 | Stopping to look at or listen to my surroundings tends to bore me | reversed | enjoyment |
| C3 | I find it dull to pay attention to how ordinary things smell, taste or feel | reversed | enjoyment, the other senses |
| C4 | How my body feels from moment to moment doesn't interest me much | reversed | interest in the body |
| C5 | Once I know what something looks or sounds like, I stop paying attention to it | reversed | updating |
| C6 | Familiar places have nothing new to offer my senses | reversed | exploring the ordinary |
| C7 | Spending time in the sensing mode does little for me | reversed | valuing; names the mode, as the two reversed statements that work do |
| C8 | When I have a spare moment, I use it to get something done | reversed | the doing pole |
| C9 | When I notice sounds around me or sensations in my body, it is usually because I am checking for a problem | reversed | vigilant noticing (Observing's other strand) |
| C10 | When I notice sounds around me or sensations in my body, it is usually because they interest me | forward | curious noticing (C9's partner) |

C1–C9 are eligible to replace U4. C10 is forward-keyed, so it isn't eligible; it exists to test motive.

## Build tasks

- **Questionnaire:** `study2b/materials/sf2b-retest-candidates.json`, in the platform's definition format, with ids `sfr_01`–`sfr_10`, the 1–6 agreement scale with "Prefer not to answer", and one attention check ("please select Disagree").
- **Introduction alone:** if the introduction is part of the `sf2b-vignettes` definition, a definition holding only its three paragraphs, text identical, for the no-vignette arm.
- **FFMQ Observing alone:** the three items from `sf2-ffmq15` (wording stays in the platform, not in this repo).
- **Session:** the follow-up session inside the Study 2b study, with the arm drawn per participant and recorded. Check when building: the study's `active` flag; that `enrollment_full` (`baseline_cap`) refuses anyone without a completed Study 2b entry session; that a completed enrollment is routed to the new session, not the old one. The hard-gate rules apply; nothing is sent around `schedule_row_block_reason`.
- **Invitation sample:** `study2b/retest/draw_invitations.R`. Reads the Prolific exports Norm points it at (main and pilot), keeps approved submissions, draws 400 with a recorded seed, and writes a comma-separated allowlist to a path outside the repo. Norm runs it; Claude never sees its output. Ineligible people (Study 2b's exclusions) are dropped at analysis.
- **Analysis code:** `study2b/retest/` (ICC, longitudinal invariance, the replacement rule, the motive analyses, the arm comparison), written and checked on simulated data before any real data exist.
- **Pay:** £12.71 an hour, prorated on the vignette arm's soft-launch median time; one reward for everyone. About 8 minutes gives about £1.69. Expected total about £680 with Prolific's fee for 300 completions.

### Status (21 Nov)

Written, not committed and not loaded on the platform:

- `study2b/materials/sf2b-retest-candidates.json`: `sfr_01`–`sfr_10` with Appendix A's wording and one attention check, `sfr_attn_disagree` (correct value 2, in `attention_checks`, no "Prefer not to answer", as `sf2b_attn_agree`). Typography follows the platform files: curly apostrophe in C4 and curly quotes around “Disagree”. The order is the platform's `interleave`: `pairs: [[sfr_09, sfr_10]]` with `pair_min_gap: 4` enforces "at least four positions apart", and the check is anchored off the page's first and last slot. It is seeded by `<schedule_id>:sf2b-retest-candidates`, so it is stable on reload, and recorded with the answers as `_order.positions`. On 20,000 seeds: never closer than 4, no fallback order. The written page order (the fallback) meets the same rules. One caveat: the platform's sampler is not uniform over the valid orders. C9 and C10 each land last about 20% of the time (13.6% if uniform). The positions are recorded, so position can be modelled if it matters.
- `study2b/materials/sf2b-retest-intro.json`: the introduction on the same instructions card as the vignette arm (Norm, 23 Nov: option (a)), with one empty page; a one-line renderer change makes "Begin" end the step.
- `study2b/materials/sf2b-ffmq-observing.json`: `ffmq_01`, `ffmq_06`, `ffmq_11` (Observing, per `study2b/analysis/config.R`), wording withheld. The FFMQ-15's own instructions are reused; check on the platform that they read right in front of three items.
- `study2b/retest/draw_invitations.R`: tested on fake exports only (column-name variants, de-duplication across exports, the same draw whatever the row order, refusal inside a git working tree).
- `study2b/materials/README.md` lists the three.

Still open: the session itself (arm draw and its record, the practice-change question, which has no definition yet, the debrief, routing and the gate checks); loading the definitions onto the platform; the analysis code; the seed for filing.
