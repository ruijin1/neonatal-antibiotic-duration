-- =====================================================================
-- 01_pic_analysis_dataset.sql
-- Chinese cohort: Paediatric Intensive Care (PIC) database, PostgreSQL.
-- Creates the admission-level analysis dataset for the primary analysis:
--   NICU admissions, >=1 systemic antimicrobial prescription,
--   admitted at <=3 days of age (age >= 0), valid prescription dates.
-- Output: pic_analysis.csv (one row per hospital admission)
-- Run:  psql -d pic -q -f 01_pic_analysis_dataset.sql > pic_analysis.csv
-- =====================================================================

COPY (
WITH nicu AS (
    SELECT DISTINCT hadm_id
    FROM icustays
    WHERE first_careunit = 'NICU'
),
abx AS (
    -- 29 generic drug-name patterns used in the neonatal unit; topical,
    -- ophthalmic and oral non-absorbed preparations are not included.
    SELECT p.hadm_id,
           min(p.startdate) AS start_date,
           max(p.enddate)   AS end_date
    FROM prescriptions p
    JOIN nicu n USING (hadm_id)
    WHERE p.drug_name ILIKE ANY (ARRAY[
        '%meropenem%', '%vancomycin%', '%ampicillin%', '%cefotaxime%',
        '%ceftriaxone%', '%piperacillin%', '%amikacin%', '%gentamicin%',
        '%penicillin%', '%linezolid%', '%imipenem%', '%cefepime%',
        '%ceftazidime%', '%oxacillin%', '%teicoplanin%', '%metronidazole%',
        '%cefazolin%', '%cefuroxime%', '%clindamycin%', '%cefoperazone%',
        '%aztreonam%', '%colistin%', '%fosfomycin%', '%rifampicin%',
        '%latamoxef%', '%cefmenoxime%', '%cefathiamidine%', '%netilmicin%',
        '%ticarcillin%'])
    GROUP BY p.hadm_id
),
bc AS (
    -- Culture-positive: any blood-culture specimen yielding an organism.
    SELECT DISTINCT hadm_id
    FROM microbiologyevents
    WHERE split_part(spec_type_desc, ',', 1) LIKE '%血培养%'
      AND org_name IS NOT NULL
      AND org_name NOT LIKE '%无%'
      AND org_name NOT LIKE '%未培养%'
      AND org_name NOT LIKE '%正常菌群%'
),
dx AS (
    -- ICD-10 proxies for low birth weight (P07, preterm/low birth weight)
    -- and respiratory distress syndrome (P22).
    SELECT hadm_id,
           max(CASE WHEN icd10_code_cn LIKE 'P07%' THEN 1 ELSE 0 END) AS lbw,
           max(CASE WHEN icd10_code_cn LIKE 'P22%' THEN 1 ELSE 0 END) AS rds
    FROM diagnoses_icd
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
JOIN admissions ad USING (hadm_id)
JOIN patients pt USING (subject_id)
LEFT JOIN bc USING (hadm_id)
LEFT JOIN dx USING (hadm_id)
WHERE EXTRACT(EPOCH FROM (ad.admittime - pt.dob)) / 86400.0 BETWEEN 0 AND 3
  AND a.start_date IS NOT NULL
  AND a.end_date IS NOT NULL
ORDER BY a.hadm_id
) TO STDOUT WITH (FORMAT csv, HEADER true);
