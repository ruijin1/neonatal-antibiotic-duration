-- =====================================================================
-- 03_pic_prescription_intervals.sql
-- PIC cohort: every systemic antimicrobial prescription interval for the
-- admissions in the analysis dataset (used by 01_main_analysis.py to
-- compute the union-of-intervals sensitivity analysis).
-- Output: pic_intervals.csv
-- Run:  psql -d pic -q -f 03_pic_prescription_intervals.sql > pic_intervals.csv
-- =====================================================================

COPY (
WITH nicu AS (
    SELECT DISTINCT hadm_id
    FROM icustays
    WHERE first_careunit = 'NICU'
),
abx_any AS (
    SELECT DISTINCT p.hadm_id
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
),
cohort AS (
    SELECT a.hadm_id
    FROM abx_any a
    JOIN admissions ad USING (hadm_id)
    JOIN patients pt USING (subject_id)
    WHERE EXTRACT(EPOCH FROM (ad.admittime - pt.dob)) / 86400.0 BETWEEN 0 AND 3
)
SELECT p.hadm_id,
       p.startdate AS start_date,
       p.enddate   AS end_date
FROM prescriptions p
JOIN cohort c USING (hadm_id)
WHERE p.drug_name ILIKE ANY (ARRAY[
    '%meropenem%', '%vancomycin%', '%ampicillin%', '%cefotaxime%',
    '%ceftriaxone%', '%piperacillin%', '%amikacin%', '%gentamicin%',
    '%penicillin%', '%linezolid%', '%imipenem%', '%cefepime%',
    '%ceftazidime%', '%oxacillin%', '%teicoplanin%', '%metronidazole%',
    '%cefazolin%', '%cefuroxime%', '%clindamycin%', '%cefoperazone%',
    '%aztreonam%', '%colistin%', '%fosfomycin%', '%rifampicin%',
    '%latamoxef%', '%cefmenoxime%', '%cefathiamidine%', '%netilmicin%',
    '%ticarcillin%'])
ORDER BY p.hadm_id, p.startdate
) TO STDOUT WITH (FORMAT csv, HEADER true);
