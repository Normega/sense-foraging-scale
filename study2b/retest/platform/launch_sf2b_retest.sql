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
-- 27 Nov: Prolific copied 2b's completion code (cc=C1JE3XY5) into the retest posting and locks it, so the
-- study-level completion URL is unchanged. Prolific scopes submissions per posting, and the two sessions
-- are separate schedule rows, so the shared code does not mix the two.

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
  IF now() < '2026-11-29 00:00:00+00' THEN
    RAISE EXCEPTION 'too early: the main sample reaches day 14 on 29 Nov (UTC)';
  END IF;
END $$;

UPDATE public.studies
   SET active                    = true,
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
