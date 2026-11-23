-- NOT APPLIED. Launch of the Sense Foraging Study 2b follow-up (retest) session.
-- Save as supabase/migrations/<date>_sf2b_retest_launch.sql when it is applied (28/29 Nov), with a
-- manifest row. Apply only when ALL of these hold:
--   * 20261123_sf2b_retest_session.sql is applied (it is, 2026-11-23) and auto-enroll v41+ (multi-
--     session routing, 6a) is deployed from main (it is, 2026-11-23); otherwise a returning completer
--     is given their 2b session again, in full;
--   * the SessionEntry / renderer changes are deployed to radlab.zone from main (otherwise show_if is
--     ignored and the no-vignette arm sees the introduction twice and the vignettes);
--   * the dry run (study 365bf0af-5bf1-54e9-9011-fd4aa5427c02) passed Norm's review;
--   * the new Prolific study exists (Custom Allowlist, URL as 2b's) and its completion code is known.
-- Replace <NEW RETEST CODE> below. The old completion URL was 2b's posting's (cc=C1JE3XY5). No 2b entry
-- session can be completed after the cap (723), so the study-level URL can move to the retest's code.

BEGIN;

DO $$
BEGIN
  IF (SELECT count(*) FROM study_sessions WHERE study_id = '1864d663-d01c-5d82-91f0-3047462470c3') <> 2 THEN
    RAISE EXCEPTION 'Study 2b does not have its two sessions';
  END IF;
  IF (SELECT baseline_cap FROM studies WHERE id = '1864d663-d01c-5d82-91f0-3047462470c3') IS DISTINCT FROM 723
     OR public.study_baselines_completed('1864d663-d01c-5d82-91f0-3047462470c3') <> 723 THEN
    RAISE EXCEPTION 'Study 2b cap or completed count is not 723';
  END IF;
  IF '<NEW RETEST CODE>' LIKE '<%' THEN
    RAISE EXCEPTION 'fill in the new Prolific completion code first';
  END IF;
END $$;

UPDATE public.studies
   SET completion_redirect_url   = 'https://app.prolific.com/submissions/complete?cc=<NEW RETEST CODE>',
       active                    = true,
       allow_external_enrollment = true
 WHERE id = '1864d663-d01c-5d82-91f0-3047462470c3'
   AND completion_redirect_url = 'https://app.prolific.com/submissions/complete?cc=C1JE3XY5';

DO $$
BEGIN
  IF NOT (SELECT active AND allow_external_enrollment FROM studies WHERE id = '1864d663-d01c-5d82-91f0-3047462470c3') THEN
    RAISE EXCEPTION 'launch update did not apply (completion URL was not the 2b one?)';
  END IF;
END $$;

COMMIT;
