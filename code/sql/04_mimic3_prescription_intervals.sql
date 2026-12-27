-- =====================================================================
-- 04_mimic3_prescription_intervals.sql
-- MIMIC-III v1.4 cohort: every neonatal antimicrobial prescription
-- interval for admissions in the analysis dataset (union-of-intervals
-- sensitivity analysis; see 01_main_analysis.py).
-- Output: mimic3_intervals.csv
-- Run:  psql -d mimiciii -q -f 04_mimic3_prescription_intervals.sql > mimic3_intervals.csv
-- =====================================================================

COPY (
WITH nicu AS (
    SELECT DISTINCT hadm_id
    FROM mimiciii.icustays
    WHERE first_careunit = 'NICU'
),
abx_any AS (
    SELECT DISTINCT p.hadm_id
    FROM mimiciii.prescriptions p
    JOIN nicu n USING (hadm_id)
    WHERE p.drug ILIKE '%NEO%'
      AND p.drug ILIKE ANY (ARRAY[
          '%ampicillin%', '%gentamicin%', '%cefotaxime%', '%vancomycin%',
          '%meropenem%', '%ceftriaxone%', '%piperacillin%', '%clindamycin%',
          '%metronidazole%', '%amikacin%', '%oxacillin%', '%cefazolin%',
          '%nafcillin%', '%tobramycin%'])
),
cohort AS (
    SELECT ad.hadm_id
    FROM abx_any a
    JOIN mimiciii.admissions ad USING (hadm_id)
    JOIN mimiciii.patients pt USING (subject_id)
    WHERE EXTRACT(EPOCH FROM (ad.admittime - pt.dob)) / 86400.0 BETWEEN 0 AND 3
)
SELECT p.hadm_id,
       p.startdate AS start_date,
       p.enddate   AS end_date
FROM mimiciii.prescriptions p
JOIN cohort c USING (hadm_id)
WHERE p.drug ILIKE '%NEO%'
  AND p.drug ILIKE ANY (ARRAY[
      '%ampicillin%', '%gentamicin%', '%cefotaxime%', '%vancomycin%',
      '%meropenem%', '%ceftriaxone%', '%piperacillin%', '%clindamycin%',
      '%metronidazole%', '%amikacin%', '%oxacillin%', '%cefazolin%',
      '%nafcillin%', '%tobramycin%'])
ORDER BY p.hadm_id, p.startdate
) TO STDOUT WITH (FORMAT csv, HEADER true);
