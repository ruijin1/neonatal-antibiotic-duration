# Data access and running order

## Databases

| Cohort | Database | Access | Notes |
|---|---|---|---|
| Chinese | Paediatric Intensive Care database (PIC) v1.1, Zhejiang University Children's Hospital, 2010–2018 | PhysioNet, credentialed: https://physionet.org/content/picdb/1.1.0/ (DOI 10.13026/32x9-wv38) | Local PostgreSQL database `pic` |
| US (primary) | MIMIC-III v1.4, Beth Israel Deaconess Medical Center, 2001–2012 | PhysioNet, credentialed: https://physionet.org/content/mimiciii/1.4/ | Local PostgreSQL database `mimiciii`, schema `mimiciii` |
| US (supplementary) | MIMIC-IV v1.0, Beth Israel Deaconess Medical Center, 2008–2019 | PhysioNet, credentialed: https://physionet.org/content/mimiciv/1.0/ | Local PostgreSQL database `mimiciv10`, schema `core` / `hosp` |

All three databases require credentialed PhysioNet access, completion of the required
training and a signed data-use agreement. **No individual-level data are included in this
archive**; the CSVs in `tables/` are aggregate results only.

## Step 1 — build the analysis datasets (SQL)

All SQL files are run with `psql -q -f <file> > <output>.csv` from the `code/sql/`
directory. `COPY (...)` writes a CSV with a header line to stdout.

| Script | Database | Output | What it produces |
|---|---|---|---|
| `01_pic_analysis_dataset.sql` | `pic` | `pic_analysis.csv` | Admission-level analysis dataset, Chinese cohort (NICU, ≥1 systemic antimicrobial, admitted at ≤3 days of age, valid dates) |
| `02_mimic3_analysis_dataset.sql` | `mimiciii` | `mimic3_analysis.csv` | Admission-level analysis dataset, US cohort (same definitions, `NEO*IV*` prescriptions) |
| `03_pic_prescription_intervals.sql` | `pic` | `pic_intervals.csv` | Every systemic antimicrobial interval per admission (for the union-of-intervals sensitivity analysis) |
| `04_mimic3_prescription_intervals.sql` | `mimiciii` | `mimic3_intervals.csv` | Same for MIMIC-III |
| `05_pic_deescalation.sql` | `pic` | printed result sets | Strict de-escalation analysis (all admission ages, tier-3+ evaluable admissions) |
| `06_pic_crp.sql` | `pic` | printed result sets | CRP normalisation at <5, <10 and <20 mg/L; time to peak CRP |
| `07_mimic4_supplementary.sql` | `mimiciv10` | printed result set | MIMIC-IV v1.0 supplementary cohort: NICU admissions, antimicrobial coverage, median duration, >7 days (union of intervals; ~2 min on 17 million prescription rows) |
| `08_pic_le3day_subgroup.sql` | `pic` | printed result sets | Sensitivity analysis: de-escalation and CRP normalisation restricted to the ≤3-day primary analysis subgroup (same age definition as `01_pic_analysis_dataset.sql`; tier definitions, drug list and CRP itemids identical to `05`/`06`) |
| `09_pic_loose_deescalation.sql` | `pic` | printed result sets | Sensitivity analysis: loose de-escalation definition (any lower tier started on/after the end of the highest-tier agent, not restricted to tier 2), same drug list, tier definitions and 790-admission denominator as `05`; reports strict vs loose counts, switch timing and post-step-down duration |

Definitions fixed in the SQL:

- **Admission age** = `admittime − dob` in days; analysis cohort restricted to 0–3 days.
- **Course duration (primary)** = span from the first `startdate`/`starttime` to the last
  non-null `enddate`/`stoptime` across all systemic antimicrobial prescriptions for the
  admission. In PIC many prescription rows have a null end date; the span is computed
  from the earliest start to the latest available end (see `01_pic_analysis_dataset.sql`).
- **Course duration (sensitivity)** = union of all prescription intervals whose start and
  end are both present and end > start (`01_main_analysis.py`).
- **Culture-positive** = at least one blood-culture specimen yielding an organism
  (`microbiologyevents`).
- **Broad-spectrum agent** = carbapenems, glycopeptides, anti-pseudomonal penicillins,
  4th-generation cephalosporins, colistin, linezolid (tier 4 in `05_pic_deescalation.sql`).

## Step 2 — primary and sensitivity analyses (Python)

```bash
python code/python/01_main_analysis.py \
  --pic  pic_analysis.csv \
  --m3   mimic3_analysis.csv \
  --pic-intervals pic_intervals.csv \
  --m3-intervals  mimic3_intervals.csv
```

The script prints every number quoted in the manuscript (cohort counts, culture-negative
and culture-positive contrasts, risk ratios and risk differences, E-value, cohort ×
culture interaction across four models, sensitivity analyses, union-of-intervals
sensitivity, 1:1 propensity-score matching with caliper 0.2 SD of the logit, and IPTW).
`hadm_id` is only unique within a database, so the union-of-intervals merge is done
separately per cohort.

`code/python/tail_analysis_gt14.py` reproduces the threshold robustness and >14-day
upper-tail analyses (Supplementary Table S5 in the Early Human Development version) using
the same four CSVs and the same arguments as `01_main_analysis.py`. It reports the
threshold gradient (>3/>5/>7/>10/>14/>21/>28 days), the >14-day risk ratio, risk
difference, E-value and cohort-by-culture interaction, the culture-positive comparison,
the conditional distribution among courses already exceeding 7 days, sensitivity analyses
and PSM/IPTW at the >14-day threshold. Zero-event cells use a Haldane-Anscombe 0.5
correction and are flagged as directional only.

## Step 3 — figures (Python, no restricted data)

```bash
python code/python/03_make_figures.py
# writes figures/Figure1_cohort_flow.{png,tiff} ... Figure4_crp_timeline.{png,tiff}
```

The figure script embeds the numbers reported in the manuscript; it reads no database
and can be run on any machine with `matplotlib` and `numpy`.

## Requirements

- PostgreSQL 12+ with the three databases loaded (schemas as above).
- Python 3.9+ with `pandas`, `numpy`, `scipy`, `statsmodels`, `scikit-learn` for
  `01_main_analysis.py` and `tail_analysis_gt14.py`; `matplotlib`, `numpy` for
  `03_make_figures.py`; Pillow for TIFF export.
