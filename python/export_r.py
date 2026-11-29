"""Export one row per analysed participant (weights, groups, outcomes, covariates) for the R models,
plus the participant flow counts and covariate balance before and after weighting."""
import numpy as np, pandas as pd, warnings
from analysis import p
from ipw import eligible, weights, assign, smd, G
from finegray import cvd_outcome
warnings.filterwarnings('ignore')

LABELS = {'t0_age': 'Age', 'male': 'Male sex', 'edu_hi': 'Secondary education or higher', 't0_smk': 'Current smoking',
          't0_bmi': 'BMI', 't0_sbp': 'Systolic BP', 't0_hba1c': 'HbA1c', 'dm': 'Diabetes', 't0_ckm3': 'CKM stage 3',
          't0_grip_z': 'Grip strength (z-score)'}
KEEP = ['pid', 'cohort', 'grp', 'grp_rel20', 'grp_abs5', 'grp_low_t1', 'w', 'futime', 'death', 'Tc', 'Ec', 't0_age',
        't0_male', 'edu_hi', 't0_smk', 't0_bmi', 't0_waist', 't0_sbp', 't0_hba1c', 't0_egfr', 'dm', 'htn', 't0_ckm',
        't0_grip', 'dwt', 'dgrip', 't0_cancer', 't1_cancer', 't1_ckm', 't0_frailty']


def flag(*conds):
    return np.logical_or.reduce([np.asarray(c, bool) for c in conds]).astype(int)


rows, flow, bal = [], [], []
for co in ['CHARLS', 'HRS', 'ELSA']:
    q = p[p.cohort == co]
    a50 = q[q.t0_age >= 50]
    stg = a50[a50.t0_ckm.isin([2, 3])]
    meas = stg[stg.t0_weight.notna() & stg.t0_grip.notna()]
    alive = meas[meas.t1_iwy.notna() & meas.futime.notna() & (meas.futime > 0)]
    s = eligible(q)
    c, X = weights(s)
    flow.append({'cohort': co, 'n0': len(q), 'n1': len(a50), 'n2': len(stg), 'n3': len(meas), 'n4': len(alive),
                 'n5': len(s), 'n6': len(c)})
    for rule in ['rel20', 'abs5', 'low_t1']:
        c['grp_' + rule] = assign(c, rule)['grp']
    cc = cvd_outcome(c)
    c['Tc'], c['Ec'] = cc['Tc'], cc['Ec']
    c['edu_hi'] = (c['edu'] >= 2).astype(float).where(c['edu'].notna())
    fpg = c['t0_fpg'] if 't0_fpg' in c else pd.Series(np.nan, index=c.index)
    c['dm'] = flag(c.t0_dx_dm == 1, c.t0_rx_dm == 1, c.t0_hba1c >= 6.5, fpg >= 126)
    c['htn'] = flag(c.t0_dx_htn == 1, c.t0_rx_htn == 1, c.t0_sbp >= 130, c.t0_dbp >= 80)
    rows.append(c[KEEP])
    b0, b1 = smd(c, X), smd(c, X, 'w')
    for v in [k for k in LABELS if k in X.columns]:
        r = {'cohort': co, 'var': LABELS[v]}
        for g in G:
            r[f'after_{g}'] = round(b1[(v, g)], 2)
            r[f'before_{g}'] = round(b0[(v, g)], 2)
        bal.append(r)

pd.concat(rows).to_csv('derived/r_input.csv', index=False)
pd.DataFrame(flow).to_csv('derived/flow.csv', index=False)
pd.DataFrame(bal)[['cohort', 'var', 'after_gain', 'after_loss_cat', 'after_loss_pres', 'before_gain',
                   'before_loss_cat', 'before_loss_pres']].to_csv('derived/balance.csv', index=False)
