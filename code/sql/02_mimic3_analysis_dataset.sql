-- =====================================================================
-- 02_mimic3_analysis_dataset.sql
-- US cohort: MIMIC-III v1.4, PostgreSQL (schema mimiciii).
-- Admission-level analysis dataset: NICU admissions, >=1 systemic
-- antimicrobial prescription recorded as NEO*IV* entries, admitted at
-- <=3 days of age, valid prescription dates.
-- Output: mimic3_analysis.csv (one row per hospital admission)
-- Run:  psql -d mimiciii -q -f 02_mimic3_analysis_dataset.sql > mimic3_analysis.csv
-- =====================================================================

COPY (
WITH nicu AS (
    SELECT DISTINCT hadm_id
    FROM mimiciii.icustays
    WHERE first_careunit = 'NICU'
),
abx AS (
    -- In MIMIC-III, neonatal IV antimicrobials carry a 'NEO*IV*' name prefix.
    SELECT p.hadm_id,
           min(p.startdate) AS start_date,
           max(p.enddate)   AS end_date
    FROM mimiciii.prescriptions p
    JOIN nicu n USING (hadm_id)
    WHERE p.drug ILIKE '%NEO%'
      AND p.drug ILIKE ANY (ARRAY[
          '%ampicillin%', '%gentamicin%', '%cefotaxime%', '%vancomycin%',
          '%meropenem%', '%ceftriaxone%', '%piperacillin%', '%clindamycin%',
          '%metronidazole%', '%amikacin%', '%oxacillin%', '%cefazolin%',
          '%nafcillin%', '%tobramycin%'])
    GROUP BY p.hadm_id
),
bc AS (
    -- Culture-positive: any blood culture with an organism recorded.
    SELECT DISTINCT hadm_id
    FROM mimiciii.microbiologyevents
    WHERE spec_type_desc ILIKE '%BLOOD%'
      AND org_name IS NOT NULL
      AND org_name <> ''
),
dx AS (
    -- ICD-9 proxies: 765* low birth weight / preterm; 769* respiratory
    -- distress syndrome.
    SELECT hadm_id,
           max(CASE WHEN icd9_code LIKE '765%' THEN 1 ELSE 0 END) AS lbw,
           max(CASE WHEN icd9_code LIKE '769%' THEN 1 ELSE 0 END) AS rds
    FROM mimiciii.diagnoses_icd
    GROUP BY hadm_id
)
SELECT a.hadm_id,
       round(EXTRACT(EPOCH FROM (ad.admittime - pt.dob)) / 86400.0, 2)::numeric AS age_days,
       (pt.gender = 'M')::int                                   AS male,
       COALESCE(dx.lbw, 0)                                      AS lbw,
       COALESCE(dx.rds, 0)                                      AS rds,
       (bc.hadm_id IS NOT NULL)::int                            AS culture_positive,
       ad.hospital_expire_flag                                  AS died,
       round(EXTRACT(EPOCH FROM (a.end_date - a.start_date)) / 86400.0, 3) AS duration_days
FROM abx a
JOIN mimiciii.admissions ad USING (hadm_id)
JOIN mimiciii.patients pt USING (subject_id)
LEFT JOIN bc USING (hadm_id)
LEFT JOIN dx USING (hadm_id)
WHERE EXTRACT(EPOCH FROM (ad.admittime - pt.dob)) / 86400.0 BETWEEN 0 AND 3
  AND a.start_date IS NOT NULL
  AND a.end_date IS NOT NULL
ORDER BY a.hadm_id
) TO STDOUT WITH (FORMAT csv, HEADER true);
