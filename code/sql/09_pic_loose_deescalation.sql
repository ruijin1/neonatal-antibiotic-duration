-- =====================================================================
-- 09_pic_loose_deescalation.sql
-- PIC cohort: loose de-escalation sensitivity analysis (all admission ages).
-- Same drug list, tier definitions and 790-admission denominator as
-- 05_pic_deescalation.sql, but relaxing the de-escalation definition:
--   strict (05) = a tier-2 agent started on/after the end of the
--                 highest-tier agent used in that admission;
--   loose (09)  = ANY agent of a lower tier than the admission's maximum
--                 tier, started on/after the end of the highest-tier agent
--                 (not restricted to tier 2, and allowing step-down from
--                 tier 4 to tier 3 as well as to tier 2).
-- Run:  psql -d pic -f 09_pic_loose_deescalation.sql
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

-- Same evaluable denominator as 05: admissions whose maximum tier >= 3
DROP TABLE IF EXISTS tmp_mx CASCADE;
CREATE TEMP TABLE tmp_mx AS
SELECT hadm_id,
       max(tier)      AS max_tier,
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

-- Strict definition (05) for side-by-side verification
DROP TABLE IF EXISTS tmp_strict CASCADE;
CREATE TEMP TABLE tmp_strict AS
SELECT r.hadm_id,
       min(r.startdate) AS t_down
FROM tmp_rx r
JOIN tmp_himax h USING (hadm_id)
WHERE r.tier = 2
  AND r.startdate >= h.t_end
GROUP BY r.hadm_id;

-- Loose definition: any lower tier started on/after the end of the highest tier
DROP TABLE IF EXISTS tmp_loose CASCADE;
CREATE TEMP TABLE tmp_loose AS
SELECT r.hadm_id,
       min(r.startdate) AS t_down
FROM tmp_rx r
JOIN tmp_himax h USING (hadm_id)
WHERE r.tier < (SELECT max(tier) FROM tmp_rx x WHERE x.hadm_id = r.hadm_id)
  AND r.startdate >= h.t_end
GROUP BY r.hadm_id;

-- 1) strict vs loose counts (same 790-admission denominator)
SELECT (SELECT count(*) FROM tmp_mx)                     AS eligible_tier3plus,
       (SELECT count(*) FROM tmp_strict)                 AS deescalated_strict,
       round(100.0 * (SELECT count(*) FROM tmp_strict)
                   / (SELECT count(*) FROM tmp_mx), 1)   AS strict_pct,
       (SELECT count(*) FROM tmp_loose)                  AS deescalated_loose,
       round(100.0 * (SELECT count(*) FROM tmp_loose)
                   / (SELECT count(*) FROM tmp_mx), 1)   AS loose_pct;

-- 2) loose timing and post-step-down duration
SELECT round(percentile_cont(0.5) WITHIN GROUP (
           ORDER BY EXTRACT(EPOCH FROM (d.t_down - m.course_start)) / 86400.0)::numeric, 1) AS med_switch_day,
       round(percentile_cont(0.25) WITHIN GROUP (
           ORDER BY EXTRACT(EPOCH FROM (d.t_down - m.course_start)) / 86400.0)::numeric, 1) AS p25,
       round(percentile_cont(0.75) WITHIN GROUP (
           ORDER BY EXTRACT(EPOCH FROM (d.t_down - m.course_start)) / 86400.0)::numeric, 1) AS p75,
       round(percentile_cont(0.5) WITHIN GROUP (
           ORDER BY EXTRACT(EPOCH FROM (m.course_end - d.t_down)) / 86400.0)::numeric, 1) AS med_after_down
FROM tmp_loose d
JOIN tmp_mx m USING (hadm_id);
