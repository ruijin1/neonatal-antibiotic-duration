-- =====================================================================
-- 05_pic_deescalation.sql
-- PIC cohort: strict de-escalation analysis (all admission ages).
-- Definitions:
--   tier 4 = carbapenems, glycopeptides, oxazolidinones, anti-pseudomonal
--            penicillins, 4th-generation cephalosporins, colistin, ceftazidime,
--            cefepime
--   tier 3 = 3rd-generation cephalosporins, aztreonam, aminoglycosides
--   tier 2 = penicillins, 1st/2nd-generation cephalosporins
--   tier 1 = anti-anaerobics (metronidazole, clindamycin) etc.
-- De-escalation = a tier-2 agent started on or after the end date of the
-- highest-tier agent used in that admission.  Admissions whose maximum tier
-- was <3 are not evaluable.
-- Run:  psql -d pic -f 05_pic_deescalation.sql
-- =====================================================================

DROP TABLE IF EXISTS tmp_nicu CASCADE;
CREATE TEMP TABLE tmp_nicu AS
SELECT DISTINCT hadm_id FROM icustays WHERE first_careunit = 'NICU';

DROP TABLE IF EXISTS tmp_rx CASCADE;
CREATE TEMP TABLE tmp_rx AS
SELECT p.hadm_id,
       p.drug_name,
       p.startdate,
       p.enddate,
       CASE
         WHEN p.drug_name ILIKE ANY (ARRAY['%meropenem%','%imipenem%','%linezolid%','%vancomycin%',
               '%teicoplanin%','%colistin%','%ceftazidime%','%cefepime%','%piperacillin%']) THEN 4
         WHEN p.drug_name ILIKE ANY (ARRAY['%cefotaxime%','%ceftriaxone%','%cefoperazone%',
               '%latamoxef%','%cefmenoxime%','%aztreonam%','%amikacin%','%netilmicin%']) THEN 3
         WHEN p.drug_name ILIKE ANY (ARRAY['%penicillin%','%ampicillin%','%cefazolin%',
               '%cefuroxime%','%oxacillin%','%gentamicin%']) THEN 2
         ELSE 1
       END AS tier
FROM prescriptions p
JOIN tmp_nicu n USING (hadm_id)
WHERE p.drug_name ILIKE ANY (ARRAY[
      '%meropenem%', '%vancomycin%', '%ampicillin%', '%cefotaxime%',
      '%ceftriaxone%', '%piperacillin%', '%amikacin%', '%gentamicin%',
      '%penicillin%', '%linezolid%', '%imipenem%', '%cefepime%',
      '%ceftazidime%', '%oxacillin%', '%teicoplanin%', '%metronidazole%',
      '%cefazolin%', '%cefuroxime%', '%clindamycin%', '%cefoperazone%',
      '%aztreonam%', '%colistin%', '%fosfomycin%', '%rifampicin%',
      '%latamoxef%', '%cefmenoxime%', '%cefathiamidine%', '%netilmicin%',
      '%ticarcillin%']);

-- Admissions whose maximum tier was >= 3 (evaluable for de-escalation)
DROP TABLE IF EXISTS tmp_mx CASCADE;
CREATE TEMP TABLE tmp_mx AS
SELECT hadm_id,
       max(tier)    AS max_tier,
       min(startdate) AS course_start,
       max(enddate)   AS course_end
FROM tmp_rx
GROUP BY hadm_id
HAVING max(tier) >= 3;

-- First start and last end of the highest tier used
DROP TABLE IF EXISTS tmp_himax CASCADE;
CREATE TEMP TABLE tmp_himax AS
SELECT r.hadm_id,
       min(r.startdate) AS t_start,
       max(r.enddate)   AS t_end
FROM tmp_rx r
JOIN tmp_mx m ON r.hadm_id = m.hadm_id AND r.tier = m.max_tier
GROUP BY r.hadm_id;

-- First tier-2 agent started on/after the end of the highest-tier agent
DROP TABLE IF EXISTS tmp_deesc CASCADE;
CREATE TEMP TABLE tmp_deesc AS
SELECT r.hadm_id,
       min(r.startdate) AS t_down
FROM tmp_rx r
JOIN tmp_himax h USING (hadm_id)
WHERE r.tier = 2
  AND r.startdate >= h.t_end
GROUP BY r.hadm_id;

-- 1) counts
SELECT (SELECT count(*) FROM tmp_mx)                    AS eligible_tier3plus,
       (SELECT count(*) FROM tmp_deesc)                 AS deescalated_strict,
       round(100.0 * (SELECT count(*) FROM tmp_deesc)
                   / (SELECT count(*) FROM tmp_mx), 1)  AS pct;

-- 2) timing and post-de-escalation duration
SELECT round(percentile_cont(0.5) WITHIN GROUP (
           ORDER BY EXTRACT(EPOCH FROM (d.t_down - m.course_start)) / 86400.0)::numeric, 1) AS med_day,
       round(percentile_cont(0.25) WITHIN GROUP (
           ORDER BY EXTRACT(EPOCH FROM (d.t_down - m.course_start)) / 86400.0)::numeric, 1) AS p25,
       round(percentile_cont(0.75) WITHIN GROUP (
           ORDER BY EXTRACT(EPOCH FROM (d.t_down - m.course_start)) / 86400.0)::numeric, 1) AS p75,
       count(*) FILTER (WHERE d.t_down - m.course_start <= interval '3 days')  AS le3d,
       count(*) FILTER (WHERE d.t_down - m.course_start >  interval '10 days') AS gt10d,
       round(percentile_cont(0.5) WITHIN GROUP (
           ORDER BY EXTRACT(EPOCH FROM (m.course_end - d.t_down)) / 86400.0)::numeric, 1) AS med_after_down
FROM tmp_deesc d
JOIN tmp_mx m USING (hadm_id);

-- 3) course duration by de-escalation status
SELECT CASE WHEN d.hadm_id IS NULL THEN 'no_deesc' ELSE 'deesc' END AS grp,
       count(*) AS n,
       round(percentile_cont(0.5) WITHIN GROUP (
           ORDER BY EXTRACT(EPOCH FROM (m.course_end - m.course_start)) / 86400.0)::numeric, 1) AS med_course
FROM tmp_mx m
LEFT JOIN tmp_deesc d USING (hadm_id)
GROUP BY 1;
