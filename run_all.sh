#!/usr/bin/env bash
# Full pipeline: raw extracts -> analytic files -> models -> figures and tables.
# Run from the repository root after placing the raw extracts in raw/ (see data/README.md).
set -euo pipefail
PY=${PYTHON:-python3}
mkdir -p derived results figures/journal

$PY python/build_charls.py      # CHARLS analytic file with CKM stages at T0 and T1
$PY python/build_hrs.py         # HRS analytic file
$PY python/build_elsa.py        # ELSA analytic file (eGFR imputed from HRS age-sex medians)
$PY python/prep_pooled.py       # pooled file with follow-up, deaths and incident CVD after T1

$PY python/ipw.py        | tee results/ipw_output.txt        # weighted Cox models, doubly robust estimates
$PY python/sensitivity.py                                     # derived/sensitivity.csv
$PY python/secondary.py  | tee results/secondary_output.txt  # stage regression, cause-specific models
$PY python/export_r.py                                        # derived/r_input.csv, flow.csv, balance.csv

export LANG=C.UTF-8 LC_ALL=C.UTF-8
Rscript R/models.R          # weighted Cox and Fine-Gray models, random-effects pooling -> derived/r_models.csv
Rscript R/figures.R         # Figures 1-3 -> figures/journal/
Rscript R/tables.R          # Tables 1-2 and Supplementary Table S3 -> figures/journal/Tables.docx

cp derived/r_models.csv derived/sensitivity.csv derived/flow.csv derived/balance.csv results/
