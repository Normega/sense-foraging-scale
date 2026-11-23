-- Sense Foraging Study 2b follow-up (retest): every fact the analysis needs, one row per fact. READ-ONLY.
-- Run through the Supabase CLI from the radlab checkout (README):
--   npx supabase db query --linked --output-format json -f <path>/extract.sql > F:/radlab_data/sf_study2b_retest/raw/extract_<date>.json
--
-- PARAMETERS: the `params` CTE below is the only place the study and sessions are named.
--   real     study 1864d663-d01c-5d82-91f0-3047462470c3, retest session 8cadd1cd-06be-527a-b3d8-f651d9930832,
--            first session (Study 2b's own) a6c21f35-a786-5bec-93eb-aebbe16f15d8
--   dry run  study 365bf0af-5bf1-54e9-9011-fd4aa5427c02 (staff only, retired), retest session
--            471fe9f1-282b-5695-910a-e1e7d015cb45, stub entry session 117455e8-95b0-5352-871c-ddf49a9b14cc
--            (stands in for the first session). README: "Dry run" swaps the three ids with sed.
--
-- `source` says what a row is:
--   enrollment     one per enrollment in the study: is_test, and the FIRST session's start
--                  (t1_started_at). Start = the earliest step entry (participant_step_timings
--                  .entered_at) over the person's first-session schedule rows, enrolled_at when
--                  there is none: Study 2b's own definition (its 01_prepare.R, decision 45).
--                  t1_start_from says which. No first-session answers: those come from Study
--                  2b's own pipeline.
--   schedule       one per RETEST schedule row (participant_schedule): id, status, created_at,
--                  completed_at, and the retest's start (t2_started_at): the earliest step entry
--                  on that row, else its earliest questionnaire submission (server clock); NULL
--                  when the row was never opened.
--   assignment     the arm draw (participant_assignments, node arm_node): value (arm), draw_index,
--                  created_at (assigned_at), kind.
--   questionnaire  every submission on the retest schedule row (questionnaire_responses), with
--                  step_index, received_at (server clock), completed_at, resubmission_of (the
--                  platform's flag), presentation_format, and the answers (which carry _timing
--                  and, for the candidates and the vignettes, _order).
--   step           each exited step of the retest (participant_step_timings).
-- Only the retest session's answers and steps are extracted.
-- `participant` is the random code (study_enrollments.external_id), the key of Study 2b's
-- prepared object. Prolific IDs live only in external_identities, which this query never
-- touches. Staff test enrollments are included, marked is_test (Study 2b's definition), so
-- 01_prepare can count their exclusion.
WITH params AS (
  SELECT '1864d663-d01c-5d82-91f0-3047462470c3'::uuid AS study_id,
         '8cadd1cd-06be-527a-b3d8-f651d9930832'::uuid AS retest_session_id,
         'a6c21f35-a786-5bec-93eb-aebbe16f15d8'::uuid AS t1_session_id,
         'sf2b_retest_vignettes'::text               AS arm_node
),
es AS (
  SELECT e.external_id                                                 AS participant,
         (coalesce(e.is_test, false) OR e.external_id LIKE 'test-%')   AS is_test,
         e.profile_id, e.study_id, e.status AS enrollment_status, e.enrolled_at,
         t1.t1_schedule_rows, t1.t1_status, t1.t1_completed_at, t1.t1_first_step
    FROM params p
    JOIN study_enrollments e ON e.study_id = p.study_id
    LEFT JOIN LATERAL (
      SELECT count(*)::int                                   AS t1_schedule_rows,
             string_agg(s.status, ',' ORDER BY s.created_at) AS t1_status,
             min(s.completed_at)                             AS t1_completed_at,
             (SELECT min(t.entered_at)
                FROM participant_schedule s2
                JOIN participant_step_timings t ON t.participant_schedule_id = s2.id
               WHERE s2.participant_id = e.profile_id AND s2.study_id = e.study_id
                 AND s2.study_session_id = p.t1_session_id)  AS t1_first_step
        FROM participant_schedule s
       WHERE s.participant_id = e.profile_id AND s.study_id = e.study_id AND s.study_session_id = p.t1_session_id
    ) t1 ON true
),
rs AS (
  SELECT es.participant, es.is_test, ps.id AS schedule_id, ps.status, ps.created_at, ps.completed_at,
         coalesce((SELECT min(t.entered_at)  FROM participant_step_timings t WHERE t.participant_schedule_id = ps.id),
                  (SELECT min(r.received_at) FROM questionnaire_responses r  WHERE r.schedule_id = ps.id)) AS t2_started_at
    FROM es
    JOIN params p ON true
    JOIN participant_schedule ps ON ps.participant_id = es.profile_id AND ps.study_id = es.study_id
                                AND ps.study_session_id = p.retest_session_id
)
SELECT 'enrollment' AS source, es.participant, es.is_test, es.enrollment_status, es.enrolled_at,
       es.t1_schedule_rows, es.t1_status, es.t1_completed_at,
       coalesce(es.t1_first_step, es.enrolled_at) AS t1_started_at,
       CASE WHEN es.t1_first_step IS NULL THEN 'enrolled_at' ELSE 'step' END AS t1_start_from,
       NULL::text AS schedule_id, NULL::text AS schedule_status, NULL::timestamptz AS schedule_created_at,
       NULL::timestamptz AS schedule_completed_at, NULL::timestamptz AS t2_started_at,
       NULL::text AS arm, NULL::int AS draw_index, NULL::timestamptz AS assigned_at, NULL::text AS assignment_kind,
       NULL::text AS response_id, NULL::text AS slug, NULL::int AS step_index, NULL::timestamptz AS received_at,
       NULL::timestamptz AS completed_at, NULL::text AS resubmission_of, NULL::text AS presentation_format,
       NULL::jsonb AS responses, NULL::text AS category, NULL::timestamptz AS entered_at,
       NULL::timestamptz AS exited_at, NULL::int AS duration_ms
  FROM es
UNION ALL
SELECT 'schedule', rs.participant, rs.is_test, NULL, NULL, NULL, NULL, NULL, NULL, NULL,
       rs.schedule_id::text, rs.status, rs.created_at, rs.completed_at, rs.t2_started_at,
       NULL, NULL, NULL, NULL,
       NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL
  FROM rs
UNION ALL
SELECT 'assignment', es.participant, es.is_test, NULL, NULL, NULL, NULL, NULL, NULL, NULL,
       NULL, NULL, NULL, NULL, NULL,
       a.value #>> '{}', a.draw_index, a.created_at, a.kind,
       NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL
  FROM es
  JOIN params p ON true
  JOIN participant_assignments a ON a.participant_id = es.profile_id AND a.study_id = es.study_id AND a.node_id = p.arm_node
UNION ALL
SELECT 'questionnaire', rs.participant, rs.is_test, NULL, NULL, NULL, NULL, NULL, NULL, NULL,
       rs.schedule_id::text, NULL, NULL, NULL, NULL,
       NULL, NULL, NULL, NULL,
       r.id::text, r.questionnaire_slug, r.step_index, r.received_at, r.completed_at,
       r.resubmission_of::text, r.presentation_format, r.responses, NULL, NULL, NULL, NULL
  FROM rs
  JOIN questionnaire_responses r ON r.schedule_id = rs.schedule_id
UNION ALL
SELECT 'step', rs.participant, rs.is_test, NULL, NULL, NULL, NULL, NULL, NULL, NULL,
       rs.schedule_id::text, NULL, NULL, NULL, NULL,
       NULL, NULL, NULL, NULL,
       NULL, t.subcategory, t.step_index, NULL, NULL, NULL, NULL, NULL,
       t.category, t.entered_at, t.exited_at, t.duration_ms
  FROM rs
  JOIN participant_step_timings t ON t.participant_schedule_id = rs.schedule_id
 ORDER BY 2, 1, 23, 29;
