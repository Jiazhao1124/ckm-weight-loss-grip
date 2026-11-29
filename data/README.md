# Raw data

No participant-level data are included. Registered users can download the source data from:

- CHARLS: https://charls.pku.edu.cn
- HRS: https://hrs.isr.umich.edu (core interviews, harmonised files and the 2006–2012 Biomarker Data)
- ELSA: https://www.elsa-project.ac.uk (via the UK Data Service, including nurse-visit blood data)

The pipeline expects these CSV files in `raw/`. Each wide file has one row per participant, with harmonised variables prefixed by cohort and wave (for example `hrs2006_ragender`). The exact columns are listed in `raw_columns/`.

| File | Contents |
|---|---|
| `charls_wide.csv` | CHARLS 2011–2020: demographics, anthropometry, grip strength, blood pressure, blood biomarkers, diagnoses, medications, vital status |
| `hrs_wide.csv` | HRS 2006–2020: harmonised interview, physical measurement and vital status variables |
| `hrs_lab_2006.csv` … `hrs_lab_2012.csv` | HRS Biomarker Data (HbA1c, total and HDL cholesterol, cystatin C), keyed by HHID and PN |
| `elsa_wide.csv` | ELSA waves 2–9: harmonised interview, nurse-visit and vital status variables |
| `elsa_lab_w2.csv`, `elsa_lab_w4.csv`, `elsa_lab_w6.csv` | ELSA nurse-visit blood data (HbA1c, lipids, fasting glucose), keyed by idauniq |
