# Culture-negative early-onset sepsis is treated four times longer in a Chinese NICU than in a US cohort

Analysis code, SQL queries and derived tables for the manuscript:

> **Culture-negative early-onset sepsis is treated four times longer in a Chinese NICU than in a US cohort: a two-database comparison**
> Rui Jin, Yaozhi Qi, Xingyu Zhang, Shouhong Yang, Yang Ren, Yan Gao

## What this archive contains

```
code/sql/      PostgreSQL queries that build the analysis cohorts and run the
               Chinese-cohort secondary analyses (de-escalation, CRP, MIMIC-IV)
code/python/   01_main_analysis.py     primary + sensitivity analyses, PSM and IPTW
               03_make_figures.py      regenerates Figures 1-4 without any data
               tail_analysis_gt14.py   threshold-gradient and >14-day upper-tail analyses
tables/        derived aggregate results reported in Tables 1-6 of the manuscript
               (table numbers follow the Antibiotics / MDPI version, in which
               the MIMIC-IV table is Table 5 and the propensity-score table is Table 6);
               the threshold/upper-tail results correspond to Supplementary Table S5
               in the Early Human Development / BMC Pediatrics versions
figures/       Figures 1-4 (17 cm, 600 dpi, PNG + TIFF) written by 03_make_figures.py
docs/          data access, running order, and what each script produces
```

## The scripts that run without restricted data

`code/python/03_make_figures.py` is **self-contained**: it reads no database and no
restricted data, and regenerates the four manuscript figures from the numbers reported in
`tables/`.

```bash
python code/python/03_make_figures.py
# writes: figures/Figure1_cohort_flow.{png,tiff}
#         figures/Figure2_course_duration.{png,tiff}
#         figures/Figure3_deescalation.{png,tiff}
#         figures/Figure4_crp_timeline.{png,tiff}
```

`code/python/01_main_analysis.py` reproduces every estimate in the paper given the four
CSVs exported by the SQL scripts (schema in `docs/DATA_ACCESS_AND_RUNNING.md`). It prints
results to stdout and writes no files.

`code/python/tail_analysis_gt14.py` reproduces the threshold robustness and >14-day
upper-tail analyses (Supplementary Table S5 in the Early Human Development version) from
the same four CSVs, plus the cohort-by-culture interaction at longer cut-offs, the
culture-positive comparison, conditional distribution among courses already exceeding
7 days, sensitivity analyses, and PSM/IPTW for the >14-day threshold. It prints results
to stdout and writes no files:

```bash
python code/python/tail_analysis_gt14.py \
  --pic  pic_analysis.csv \
  --m3   mimic3_analysis.csv \
  --pic-intervals pic_intervals.csv \
  --m3-intervals  mimic3_intervals.csv
```

Zero-event cells (e.g. the 2-3 day culture-negative US stratum) use a Haldane-Anscombe
0.5 correction and are flagged as directional only.

## The scripts that need restricted data

`code/sql/01_pic_analysis_dataset.sql` to `09_pic_loose_deescalation.sql` read from a local
PostgreSQL instance holding:

- **PIC v1.1** (Paediatric Intensive Care database, Zhejiang University Children's
  Hospital, 2010–2018) — PhysioNet credentialed access:
  https://physionet.org/content/picdb/1.1.0/ (DOI 10.13026/32x9-wv38);
- **MIMIC-III v1.4** (Beth Israel Deaconess Medical Center, 2001–2012) — PhysioNet
  credentialed access: https://physionet.org/content/mimiciii/1.4/;
- **MIMIC-IV v1.0** (Beth Israel Deaconess Medical Center, 2008–2019), used for the
  supplementary analysis only — https://physionet.org/content/mimiciv/1.0/.

These require training and a signed data-use agreement; the source data are **not**
redistributed here. The SQL is archived for transparency and inspection, and its output is
reproduced as the CSVs in `tables/`, which can be checked against the manuscript without
the raw data.

Running order and definitions: `docs/DATA_ACCESS_AND_RUNNING.md`.

## Key numbers (verifiable against `tables/`)

| Quantity | Value | File |
|---|---|---|
| Analysis cohort, admitted at ≤3 days, ≥1 antimicrobial | 402 Chinese / 2,981 US | `Table4_sensitivity.csv` |
| Culture-negative course duration, median | 7.9 vs 2.0 days | `Table2_primary_and_deescalation.csv` |
| Culture-negative, >7 days | 57.6% vs 12.4%; RR 4.63 (4.06–5.28) | same |
| Culture-positive, >7 days | 84.8% vs 76.5%; RR 1.11 (0.95–1.30) | same |
| Cohort × culture interaction (logistic, >7 days) | OR 0.18 (0.07–0.46), p = 0.0003 | same |
| E-value for the 4.63 risk ratio | 8.73 (CI limit 7.58) | same |
| Strict de-escalation in Chinese cohort | 54/790 (6.8%) | same |
| Loose de-escalation sensitivity (any lower tier after highest-tier end) | 138/790 (17.5%); median switch 11.8 days | `09_pic_loose_deescalation.sql` |
| CRP <10 mg/L reached; still treated >3 further days | 592/624 (94.9%); 82.1% | `Table3_crp_normalisation.csv` |
| 1:1 propensity-score matched, >7 days | 55.7% vs 6.6%; RR 8.38 (5.48–12.82) | `Table6_psm_iptw.csv` |
| MIMIC-IV v1.0 supplementary, >7 days | 608/7,084 (8.6%); median 2.0 days | `Table5_mimic4_supplementary.csv` |
| Culture-negative, >14 days (upper tail, Table S5) | 28.1% (100/356) vs 7.1% (204/2,862); RR 3.94 (3.19–4.87); E-value 7.35 | `tail_analysis_gt14.py` |

`Table4_sensitivity.csv` also lists the union-of-intervals sensitivity analysis reported in
the Results text (culture-negative RR 5.36, 4.64–6.19; culture-positive RR 1.22, 1.03–1.44;
interaction p = 0.0018).

## Requirements

Python 3 with `pandas`, `numpy`, `scipy`, `statsmodels`, `scikit-learn` for
`01_main_analysis.py`; `matplotlib`, `numpy`, Pillow for `03_make_figures.py`;
PostgreSQL 12+ with the three databases loaded for the SQL scripts.

## Licence

Code: MIT (`LICENSE_CODE.txt`). Derived tables and figures: CC BY 4.0
(`LICENSE_DATA.txt`). The underlying source data are not covered by these licences and
are not redistributed here.
