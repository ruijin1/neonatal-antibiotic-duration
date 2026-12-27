-- =====================================================================
-- 06_pic_crp.sql
-- PIC cohort: C-reactive protein (CRP) normalisation after the start of
-- antimicrobial therapy (all admission ages; >=2 CRP measurements).
-- CRP item codes in the PIC laboratory dictionary: 5626, 5821.
-- Normalisation = first value below the threshold at/after treatment start.
-- Run:  psql -d pic -f 06_pic_crp.sql
-- =====================================================================

DROP TABLE IF EXISTS tmp_nicu CASCADE;
CREATE TEMP TABLE tmp_nicu AS
SELECT DISTINCT hadm_id FROM icustays WHERE first_careunit = 'NICU';

DROP TABLE IF EXISTS tmp_abx CASCADE;
CREATE TEMP TABLE tmp_abx AS
SELECT p.hadm_id, min(p.startdate) AS s, max(p.enddate) AS e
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
      '%ticarcillin%'])
GROUP BY p.hadm_id;

DROP TABLE IF EXISTS tmp_crp CASCADE;
CREATE TEMP TABLE tmp_crp AS
SELECT hadm_id, charttime, valuenum
FROM labevents
WHERE itemid IN (5626, 5821) AND valuenum IS NOT NULL;

-- admissions with >=2 CRP measurements (course end may be null in PIC;
-- a null end then yields a null "continued" interval, which is not counted
-- as continued >3 days, exactly as in the published Table 3)
DROP TABLE IF EXISTS tmp_co CASCADE;
CREATE TEMP TABLE tmp_co AS
SELECT c.hadm_id, a.s, a.e, count(*) AS n, max(c.valuenum) AS peak
FROM tmp_crp c
JOIN tmp_abx a USING (hadm_id)
GROUP BY c.hadm_id, a.s, a.e
HAVING count(*) >= 2;

-- first value below 10, 5 and 20 mg/L at/after treatment start
DROP TABLE IF EXISTS tmp_r10 CASCADE;
CREATE TEMP TABLE tmp_r10 AS
SELECT DISTINCT ON (c.hadm_id) c.hadm_id, c.charttime AS t
FROM tmp_crp c JOIN tmp_co k USING (hadm_id)
WHERE c.valuenum < 10 AND c.charttime >= k.s
ORDER BY c.hadm_id, c.charttime;

DROP TABLE IF EXISTS tmp_r5 CASCADE;
CREATE TEMP TABLE tmp_r5 AS
SELECT DISTINCT ON (c.hadm_id) c.hadm_id, c.charttime AS t
FROM tmp_crp c JOIN tmp_co k USING (hadm_id)
WHERE c.valuenum < 5 AND c.charttime >= k.s
ORDER BY c.hadm_id, c.charttime;

DROP TABLE IF EXISTS tmp_r20 CASCADE;
CREATE TEMP TABLE tmp_r20 AS
SELECT DISTINCT ON (c.hadm_id) c.hadm_id, c.charttime AS t
FROM tmp_crp c JOIN tmp_co k USING (hadm_id)
WHERE c.valuenum < 20 AND c.charttime >= k.s
ORDER BY c.hadm_id, c.charttime;

SELECT 'lt10' AS thr, count(*) AS remitted,
       round(100.0 * count(*) / (SELECT count(*) FROM tmp_co), 1) AS pct_remit,
       round(percentile_cont(0.5) WITHIN GROUP (
             ORDER BY EXTRACT(EPOCH FROM (r.t - k.s)) / 86400.0)::numeric, 1) AS med_day,
       count(*) FILTER (WHERE k.e - r.t > interval '3 days') AS still_gt3d,
       round(100.0 * count(*) FILTER (WHERE k.e - r.t > interval '3 days') / count(*), 1) AS pct_gt3d
FROM tmp_r10 r JOIN tmp_co k USING (hadm_id)
UNION ALL
SELECT 'lt5', count(*),
       round(100.0 * count(*) / (SELECT count(*) FROM tmp_co), 1),
       round(percentile_cont(0.5) WITHIN GROUP (
             ORDER BY EXTRACT(EPOCH FROM (r.t - k.s)) / 86400.0)::numeric, 1),
       count(*) FILTER (WHERE k.e - r.t > interval '3 days'),
       round(100.0 * count(*) FILTER (WHERE k.e - r.t > interval '3 days') / count(*), 1)
FROM tmp_r5 r JOIN tmp_co k USING (hadm_id)
UNION ALL
SELECT 'lt20', count(*),
       round(100.0 * count(*) / (SELECT count(*) FROM tmp_co), 1),
       round(percentile_cont(0.5) WITHIN GROUP (
             ORDER BY EXTRACT(EPOCH FROM (r.t - k.s)) / 86400.0)::numeric, 1),
       count(*) FILTER (WHERE k.e - r.t > interval '3 days'),
       round(100.0 * count(*) FILTER (WHERE k.e - r.t > interval '3 days') / count(*), 1)
FROM tmp_r20 r JOIN tmp_co k USING (hadm_id);

-- time of peak CRP relative to treatment start (hours): peak = highest CRP
-- of the admission (any time); if tied, the earliest such measurement.
-- Reported as a median across admissions with >=2 CRP measurements.
SELECT round(percentile_cont(0.5) WITHIN GROUP (ORDER BY t_peak_h)::numeric, 1) AS med_t_peak_h,
       count(*) AS n
FROM (
    SELECT DISTINCT ON (k.hadm_id)
           k.hadm_id,
           EXTRACT(EPOCH FROM (c.charttime - k.s)) / 3600.0 AS t_peak_h
    FROM tmp_crp c JOIN tmp_co k USING (hadm_id)
    WHERE c.valuenum = k.peak
    ORDER BY k.hadm_id, c.charttime
) p;
