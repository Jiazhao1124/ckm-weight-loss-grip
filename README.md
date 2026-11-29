# Weight loss, grip strength decline and mortality in CKM syndrome

Analysis code for the study *Weight loss, grip strength decline and mortality in older adults with cardiovascular–kidney–metabolic syndrome: three prospective cohort studies*.

The study uses three national ageing cohorts: the China Health and Retirement Longitudinal Study (CHARLS), the Health and Retirement Study (HRS) and the English Longitudinal Study of Ageing (ELSA). It includes adults aged 50 years and older in cardiovascular–kidney–metabolic (CKM) stage 2–3. Weight and grip strength measured about 4 years apart define four groups:

- stable weight
- weight gain (≥5%)
- weight loss (≥5%) with preserved grip
- weight loss with grip decline (≥10%)

Outcomes after the second assessment are all-cause death, incident clinical cardiovascular disease (CVD), death without prior CVD and regression to CKM stage 0–1.

## Methods implemented

- CKM staging following the 2023 American Heart Association advisory, adapted to each cohort. It uses the PREVENT base equations, CKD-EPI 2012 cystatin C and 2021 creatinine–cystatin C equations, and Asian body mass index and waist cut-offs in CHARLS. Code: `python/ckm_stage.py`.
- A landmark design: exposure is change between T0 and T1, and follow-up starts at T1.
- Stabilised multinomial inverse probability of treatment weights, multiplied by inverse probability of censoring weights for missing T1 measurements and truncated at the 1st and 99th percentiles. Code: `python/ipw.py`.
- Weighted Cox models with robust variance for all-cause death.
- Weighted Fine–Gray models (`survival::finegray`) for incident CVD, with death without prior CVD as the competing event.
- Weighted Aalen–Johansen cumulative incidence curves. Code: `R/models.R`, `R/figures.R`.
- DerSimonian–Laird random-effects pooling across cohorts.
- Sensitivity analyses: alternative grip-decline definitions, cancer exclusion, a 2-year lag, doubly robust estimation and subgroups. Code: `python/sensitivity.py`.

## Repository layout

| Path | Contents |
|---|---|
| `python/` | Data build, CKM staging, weighting, sensitivity and secondary analyses |
| `R/` | Outcome models, journal figures and tables |
| `results/` | Aggregate model output (hazard ratios, sensitivity analyses, participant flow, covariate balance) |
| `figures/journal/` | Figures 1–3 as submitted (PDF) |
| `data/` | Description of the raw extracts and their variable lists; no participant-level data |
| `run_all.sh` | Runs the full pipeline |

## Reproducing the analysis

1. Obtain the raw data from the cohort websites and place the extracts in `raw/` (see `data/README.md`).
2. Install Python 3.13 with `pip install -r requirements.txt`.
3. Install R 4.3.3 with the packages data.table 1.14.10, survival 3.5.8, ggplot2 3.4.4, patchwork 1.2.0, scales 1.3.0, flextable 0.9.4 and officer 0.6.4.
4. From the repository root, run:

```bash
bash run_all.sh
```

Starting from the raw extracts, the pipeline reproduces every estimate in `results/` exactly. Runtime is under 5 minutes on a laptop.

## Data availability

The repository contains no participant-level data. CHARLS (https://charls.pku.edu.cn), HRS (https://hrs.isr.umich.edu) and ELSA (https://www.elsa-project.ac.uk) data are available to registered researchers from the study websites.

## License

MIT. See `LICENSE`. Citation information is in `CITATION.cff`.
