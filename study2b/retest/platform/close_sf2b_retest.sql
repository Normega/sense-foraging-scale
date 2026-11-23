-- NOT APPLIED. Close of the Sense Foraging Study 2b follow-up (retest) session (end of 6 Dec, or at
-- 320 completions), per CLAUDE.md "Disabling a study", scoped to the retest session so no 2b row is
-- touched. Save as supabase/migrations/<date>_sf2b_retest_close.sql when it is applied, with a
-- manifest row. Do not withdraw enrollments to stop the study.

BEGIN;

UPDATE public.studies SET active = false, allow_external_enrollment = false, reminders_enabled = false
 WHERE id = '1864d663-d01c-5d82-91f0-3047462470c3';

-- Rows already made for the retest session that can no longer be completed ('missed' is the status the
-- scheduler itself uses). 'blocked' rows (refused newcomers) keep their status.
UPDATE public.participant_schedule SET status = 'missed'
 WHERE study_id = '1864d663-d01c-5d82-91f0-3047462470c3'
   AND study_session_id = '8cadd1cd-06be-527a-b3d8-f651d9930832'
   AND completed_at IS NULL AND status NOT IN ('missed', 'blocked', 'completed');

-- A link already in someone's inbox still opens until it is expired. Only retest links can be active
-- (2b had none when the retest was built), but scope it to the retest session's rows to be sure.
UPDATE public.participant_links SET status = 'expired', ended_reason = 'admin_revoked', ended_at = now()
 WHERE study_id = '1864d663-d01c-5d82-91f0-3047462470c3' AND status = 'active'
   AND schedule_id IN (SELECT id FROM public.participant_schedule
                        WHERE study_session_id = '8cadd1cd-06be-527a-b3d8-f651d9930832');

COMMIT;
