-- =====================================================================
-- 07_mimic4_supplementary.sql
-- MIMIC-IV v1.0 (US, 2008-2019): all NICU admissions with >=1 systemic
-- antimicrobial prescription.  Supplementary analysis only: MIMIC-IV
-- does not record date of birth, so admission age (and therefore the
-- <=3-day restriction and the culture stratification) cannot be derived.
-- NICU admissions are identified from core.transfers (MIMIC-IV has no
-- NICU care-unit definition in icustays for this cohort).
-- Course duration = union of prescription intervals.
-- Run:  psql -d mimiciv10 -q -f 07_mimic4_supplementary.sql
-- =====================================================================

DROP TABLE IF EXISTS tmp_nicu CASCADE;
CREATE TEMP TABLE tmp_nicu AS
SELECT DISTINCT hadm_id
FROM core.transfers
WHERE careunit ILIKE '%NICU%';

DROP TABLE IF EXISTS tmp_rx CASCADE;
CREATE TEMP TABLE tmp_rx AS
SELECT DISTINCT p.hadm_id,
       p.starttime::timestamp AS s,
       p.stoptime::timestamp  AS e
FROM hosp.prescriptions p
JOIN tmp_nicu n USING (hadm_id)
-- same generic-drug list as the primary cohorts (kept as one POSIX regex
-- because hosp.prescriptions has 17 million rows; text columns in this load)
WHERE p.drug ~* '(ampicillin|gentamicin|cefotaxime|vancomycin|meropenem|ceftriaxone|piperacillin|clindamycin|metronidazole|amikacin|oxacillin|cefazolin|nafcillin|tobramycin|penicillin|linezolid|imipenem|cefepime|ceftazidime|teicoplanin|cefuroxime|cefoperazone|aztreonam|colistin|fosfomycin|rifampicin|netilmicin|ticarcillin|cefmenoxime|latamoxef|cefathiamidine)'
  AND p.starttime IS NOT NULL
  AND p.stoptime IS NOT NULL
  AND p.stoptime::timestamp > p.starttime::timestamp;

-- union of intervals: merge overlapping or abutting prescriptions
DROP TABLE IF EXISTS tmp_ord CASCADE;
CREATE TEMP TABLE tmp_ord AS
SELECT hadm_id, s, e,
       max(e) OVER (PARTITION BY hadm_id ORDER BY s, e
                    ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING) AS prev_max
FROM tmp_rx;

DROP TABLE IF EXISTS tmp_grp CASCADE;
CREATE TEMP TABLE tmp_grp AS
SELECT hadm_id, s, e,
       sum(CASE WHEN prev_max IS NULL OR s > prev_max THEN 1 ELSE 0 END)
           OVER (PARTITION BY hadm_id ORDER BY s, e
                 ROWS UNBOUNDED PRECEDING) AS grp
FROM tmp_ord;

DROP TABLE IF EXISTS tmp_merged CASCADE;
CREATE TEMP TABLE tmp_merged AS
SELECT hadm_id, grp, min(s) AS s, max(e) AS e
FROM tmp_grp
GROUP BY hadm_id, grp;

DROP TABLE IF EXISTS tmp_dur CASCADE;
CREATE TEMP TABLE tmp_dur AS
SELECT hadm_id,
       sum(EXTRACT(EPOCH FROM (e - s)) / 86400.0) AS days
FROM tmp_merged
GROUP BY hadm_id;

SELECT n.nicu_admissions,
       d.with_antimicrobial,
       round(100.0 * d.with_antimicrobial / n.nicu_admissions, 1) AS pct_with_antimicrobial,
       d.median_days, d.p25_days, d.p75_days,
       d.over7,
       round(100.0 * d.over7 / d.with_antimicrobial, 1)           AS pct_over7
FROM (SELECT count(*) AS nicu_admissions FROM tmp_nicu) n
CROSS JOIN (
    SELECT count(*)                                               AS with_antimicrobial,
           round(percentile_cont(0.5)  WITHIN GROUP (ORDER BY days)::numeric, 1) AS median_days,
           round(percentile_cont(0.25) WITHIN GROUP (ORDER BY days)::numeric, 1) AS p25_days,
           round(percentile_cont(0.75) WITHIN GROUP (ORDER BY days)::numeric, 1) AS p75_days,
           count(*) FILTER (WHERE days > 7)                       AS over7
    FROM tmp_dur
) d;
