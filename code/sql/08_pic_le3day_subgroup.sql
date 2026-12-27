-- =====================================================================
-- 08_pic_le3day_subgroup.sql
-- Sensitivity analysis: recompute de-escalation and CRP normalisation
-- restricted to the <=3-day primary analysis subgroup (same age definition
-- as 01_pic_analysis_dataset.sql: admittime - dob in [0, 3] days), so that
-- these Chinese-only analyses can be compared directly with the primary
-- analytic cohort. Tier definitions, antimicrobial drug list and CRP itemids
-- are identical to 05_pic_deescalation.sql and 06_pic_crp.sql.
-- Run: psql -U postgres -d pic -q -f 08_pic_le3day_subgroup.sql
-- =====================================================================
DROP TABLE IF EXISTS tmp_nicu3 CASCADE;
CREATE TEMP TABLE tmp_nicu3 AS
SELECT DISTINCT i.hadm_id
FROM icustays i
JOIN admissions ad ON ad.hadm_id = i.hadm_id
JOIN patients pt ON pt.subject_id = ad.subject_id
WHERE i.first_careunit = 'NICU'
  AND EXTRACT(EPOCH FROM (ad.admittime - pt.dob)) / 86400.0 BETWEEN 0 AND 3;

-- ---------- DE-ESCALATION (<=3d) ----------
DROP TABLE IF EXISTS tmp_rx3 CASCADE;
CREATE TEMP TABLE tmp_rx3 AS
SELECT p.hadm_id, p.drug_name, p.startdate, p.enddate,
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
JOIN tmp_nicu3 n USING (hadm_id)
WHERE p.drug_name ILIKE ANY (ARRAY[
      '%meropenem%', '%vancomycin%', '%ampicillin%', '%cefotaxime%',
      '%ceftriaxone%', '%piperacillin%', '%amikacin%', '%gentamicin%',
      '%penicillin%', '%linezolid%', '%imipenem%', '%cefepime%',
      '%ceftazidime%', '%oxacillin%', '%teicoplanin%', '%metronidazole%',
      '%cefazolin%', '%cefuroxime%', '%clindamycin%', '%cefoperazone%',
      '%aztreonam%', '%colistin%', '%fosfomycin%', '%rifampicin%',
      '%latamoxef%', '%cefmenoxime%', '%cefathiamidine%', '%netilmicin%',
      '%ticarcillin%']);

DROP TABLE IF EXISTS tmp_mx3 CASCADE;
CREATE TEMP TABLE tmp_mx3 AS
SELECT hadm_id, max(tier) AS max_tier, min(startdate) AS course_start, max(enddate) AS course_end
FROM tmp_rx3 GROUP BY hadm_id HAVING max(tier) >= 3;

DROP TABLE IF EXISTS tmp_himax3 CASCADE;
CREATE TEMP TABLE tmp_himax3 AS
SELECT r.hadm_id, min(r.startdate) AS t_start, max(r.enddate) AS t_end
FROM tmp_rx3 r JOIN tmp_mx3 m ON r.hadm_id = m.hadm_id AND r.tier = m.max_tier
GROUP BY r.hadm_id;

DROP TABLE IF EXISTS tmp_deesc3 CASCADE;
CREATE TEMP TABLE tmp_deesc3 AS
SELECT r.hadm_id, min(r.startdate) AS t_down
FROM tmp_rx3 r JOIN tmp_himax3 h USING (hadm_id)
WHERE r.tier = 2 AND r.startdate >= h.t_end
GROUP BY r.hadm_id;

SELECT 'DEESC_LE3' AS block,
       (SELECT count(*) FROM tmp_nicu3)                    AS nicu_le3,
       (SELECT count(*) FROM tmp_mx3)                      AS eligible_tier3plus,
       (SELECT count(*) FROM tmp_deesc3)                   AS deescalated_strict,
       round(100.0 * (SELECT count(*) FROM tmp_deesc3)
                   / (SELECT count(*) FROM tmp_mx3), 1)    AS pct;

SELECT 'DEESC_TIMING_LE3' AS block,
       round(percentile_cont(0.5) WITHIN GROUP (
           ORDER BY EXTRACT(EPOCH FROM (d.t_down - m.course_start)) / 86400.0)::numeric, 1) AS med_day,
       round(percentile_cont(0.25) WITHIN GROUP (
           ORDER BY EXTRACT(EPOCH FROM (d.t_down - m.course_start)) / 86400.0)::numeric, 1) AS p25,
       round(percentile_cont(0.75) WITHIN GROUP (
           ORDER BY EXTRACT(EPOCH FROM (d.t_down - m.course_start)) / 86400.0)::numeric, 1) AS p75,
       round(percentile_cont(0.5) WITHIN GROUP (
           ORDER BY EXTRACT(EPOCH FROM (m.course_end - d.t_down)) / 86400.0)::numeric, 1) AS med_after_down
FROM tmp_deesc3 d JOIN tmp_mx3 m USING (hadm_id);

SELECT 'DEESC_COURSE_LE3' AS block,
       grp, count(*) AS n,
       round(percentile_cont(0.5) WITHIN GROUP (
           ORDER BY EXTRACT(EPOCH FROM (course_end - course_start)) / 86400.0)::numeric, 1) AS med_course
FROM (
    SELECT m.course_start, m.course_end,
           CASE WHEN d.hadm_id IS NULL THEN 'no_deesc' ELSE 'deesc' END AS grp
    FROM tmp_mx3 m LEFT JOIN tmp_deesc3 d USING (hadm_id)
) x GROUP BY grp;

-- ---------- CRP (<=3d) ----------
DROP TABLE IF EXISTS tmp_abx3 CASCADE;
CREATE TEMP TABLE tmp_abx3 AS
SELECT p.hadm_id, min(p.startdate) AS s, max(p.enddate) AS e
FROM prescriptions p JOIN tmp_nicu3 n USING (hadm_id)
WHERE p.drug_name ILIKE ANY (ARRAY[
      '%meropenem%', '%vancomycin%', '%ampicillin%', '%cefotaxime%',
      '%ceftriaxone%', '%piperacillin%', '%amikacin%', '%gentamicin%',
      '%penicillin%', '%linezolid%', '%imipenem%', '%cefepime%',
      '%ceftazidime%', '%oxacillin%', '%teicoplanin%', '%metronidazole%',
      '%cefazolin%', '%cefuroxime%', '%clindamycin%', '%cefoperazone%',
      '%aztreonam%', '%colistin%', '%fosfomycin%', '%rifampicin%',
      '%latamoxef%', '%cefmenoxime%', '%cefathiamidine%', '%netilmicin%',
      '%ticarcillin%'])
GROUP BY p.hadm_id;

DROP TABLE IF EXISTS tmp_crp3 CASCADE;
CREATE TEMP TABLE tmp_crp3 AS
SELECT hadm_id, charttime, valuenum
FROM labevents WHERE itemid IN (5626, 5821) AND valuenum IS NOT NULL;

DROP TABLE IF EXISTS tmp_co3 CASCADE;
CREATE TEMP TABLE tmp_co3 AS
SELECT c.hadm_id, a.s, a.e, count(*) AS n, max(c.valuenum) AS peak
FROM tmp_crp3 c JOIN tmp_abx3 a USING (hadm_id)
GROUP BY c.hadm_id, a.s, a.e HAVING count(*) >= 2;

DROP TABLE IF EXISTS tmp_r10_3 CASCADE;
CREATE TEMP TABLE tmp_r10_3 AS
SELECT DISTINCT ON (c.hadm_id) c.hadm_id, c.charttime AS t
FROM tmp_crp3 c JOIN tmp_co3 k USING (hadm_id)
WHERE c.valuenum < 10 AND c.charttime >= k.s
ORDER BY c.hadm_id, c.charttime;

SELECT 'CRP_LT10_LE3' AS block,
       (SELECT count(*) FROM tmp_co3) AS crp_ge2,
       count(*) AS remitted,
       round(100.0 * count(*) / (SELECT count(*) FROM tmp_co3), 1) AS pct_remit,
       round(percentile_cont(0.5) WITHIN GROUP (
             ORDER BY EXTRACT(EPOCH FROM (r.t - k.s)) / 86400.0)::numeric, 1) AS med_day,
       count(*) FILTER (WHERE k.e - r.t > interval '3 days') AS still_gt3d,
       round(100.0 * count(*) FILTER (WHERE k.e - r.t > interval '3 days') / count(*), 1) AS pct_gt3d
FROM tmp_r10_3 r JOIN tmp_co3 k USING (hadm_id);

SELECT 'CRP_PEAK_LE3' AS block,
       round(percentile_cont(0.5) WITHIN GROUP (ORDER BY t_peak_h)::numeric, 1) AS med_t_peak_h,
       count(*) AS n
FROM (
    SELECT DISTINCT ON (k.hadm_id) k.hadm_id,
           EXTRACT(EPOCH FROM (c.charttime - k.s)) / 3600.0 AS t_peak_h
    FROM tmp_crp3 c JOIN tmp_co3 k USING (hadm_id)
    WHERE c.valuenum = k.peak ORDER BY k.hadm_id, c.charttime
) p;
