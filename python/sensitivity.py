import numpy as np, pandas as pd, warnings
from analysis import p, meta
from ipw import eligible, weights, wcox, G
warnings.filterwarnings('ignore')
COH = ['CHARLS', 'HRS', 'ELSA']
rows = []


def pooled(label, fn_subset=None, grip_rule='rel10', cohorts=COH, lag=0, excl_cancer=False):
    res = {}; n = 0; d = 0
    for co in cohorts:
        s = eligible(p[p.cohort == co])
        if excl_cancer:
            s = s[(s.t0_cancer != 1) & (s.t1_cancer != 1)]
        c, _ = weights(s, grip_rule=grip_rule)
        if fn_subset is not None:
            c = c[fn_subset(c)]
        if lag:
            c = c[c.futime > lag].copy(); c['futime'] -= lag
        if c.death.sum() < 15 or (c.grp.value_counts() < 20).any():
            continue
        res[co] = wcox(c); n += len(c); d += int(c.death.sum())
    m = meta(res)
    row = {'analysis': label, 'cohorts': '+'.join(res), 'N': n, 'deaths': d}
    for g in G:
        row[g] = f'{m[g][0]:.2f} ({m[g][1]:.2f}–{m[g][2]:.2f})'
    rows.append(row); print(row)


pooled('Main (IPTW×IPCW)')
pooled('Grip decline ≥20%', grip_rule='rel20')
pooled('Grip decline ≥5 kg', grip_rule='abs5')
pooled('Grip decline to sex-specific lowest quintile', grip_rule='low_t1')
pooled('Exclude cancer T0/T1', excl_cancer=True)
pooled('2-year lag', lag=2)
pooled('Age 50–64', lambda c: c.t0_age < 65)
pooled('Age ≥65', lambda c: c.t0_age >= 65)
pooled('Women', lambda c: c.t0_male == 0)
pooled('Men', lambda c: c.t0_male == 1)
pooled('T0 BMI ≥25 (≥24 CHARLS)', lambda c: c.t0_bmi >= np.where(c.cohort == 'CHARLS', 24, 25))
pooled('T0 BMI <25 (<24 CHARLS)', lambda c: c.t0_bmi < np.where(c.cohort == 'CHARLS', 24, 25))
pooled('Diabetes at T0', lambda c: (c.t0_dx_dm == 1) | (c.t0_rx_dm == 1) | (c.t0_hba1c >= 6.5))
pooled('No diabetes at T0', lambda c: ~((c.t0_dx_dm == 1) | (c.t0_rx_dm == 1) | (c.t0_hba1c >= 6.5)))
pooled('CKM stage 2 only', lambda c: c.t0_ckm == 2)
pooled('CKM stage 3 only', lambda c: c.t0_ckm == 3)
pooled('CHARLS + HRS only', cohorts=['CHARLS', 'HRS'])
pd.DataFrame(rows).to_csv('derived/sensitivity.csv', index=False)


def evalue(hr, lo):
    e = lambda r: r + np.sqrt(r * (r - 1)) if r > 1 else 1
    return e(hr), e(lo)
print('E-values main loss_cat 2.05 (1.46):', [round(x, 2) for x in evalue(2.05, 1.46)],
      'loss_pres 1.59 (1.10):', [round(x, 2) for x in evalue(1.59, 1.10)])
