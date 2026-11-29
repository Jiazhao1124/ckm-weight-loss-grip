import numpy as np, pandas as pd
from ckm_stage import stage

d = pd.read_csv('raw/elsa_wide.csv', low_memory=False).rename(columns={'idauniqc': 'idauniq'})
for w in (2, 4, 6):
    lab = pd.read_csv(f'raw/elsa_lab_w{w}.csv')
    lab = lab.rename(columns={c: c.replace(f'elsa{w}_', f'lab{w}_') for c in lab})
    d = d.merge(lab, on='idauniq', how='left')

# ELSA has no creatinine/cystatin: eGFR for PREVENT only, imputed as HRS age-band x sex median (cystatin eGFR)
h = pd.read_csv('derived/hrs_analytic.csv')
h['band'] = (h['t0_age'] // 5 * 5).clip(50, 85)
EG = h.groupby(['band', 't0_male'])['t0_egfr'].median()


def clean(x, lo, hi):
    x = pd.to_numeric(x, errors='coerce')
    return x.where((x >= lo) & (x <= hi))


def wave(w):
    g = lambda v: d[f'elsa{w}_{v}'] if f'elsa{w}_{v}' in d else pd.Series(np.nan, index=d.index)
    L = lambda v: d[f'lab{w}_{v}'] if f'lab{w}_{v}' in d else pd.Series(np.nan, index=d.index)
    age = clean(g('agey'), 40, 110); male = d['elsa2_ragender']
    wt = clean(g('mweight'), 25, 200); ht = clean(g('mheight'), 1.2, 2.1)
    fglu = clean(L('fglu'), 1.5, 40)              # measured only in fasting samples
    fasting = fglu.notna()
    band = (age // 5 * 5).clip(50, 85)
    eg_imp = pd.Series([EG.get((b, m), np.nan) for b, m in zip(band, male)], index=d.index)
    rxchol = g('rxhchol') if f'elsa{w}_rxhchol' in d else d['elsa3_rxhchol']   # w2 lacks statin item -> use w3
    x = pd.DataFrame({
        'age': age, 'male': male, 'bmi': wt / ht ** 2, 'waist': clean(g('mwaist'), 40, 160),
        'sbp': clean(g('systo'), 70, 260), 'dbp': clean(g('diasto'), 30, 160),
        'hba1c': clean(L('hba1c'), 3, 18).fillna(clean(g('hba1c'), 3, 18)),
        'fpg': fglu * 18.016, 'tg': (clean(L('trig'), 0.1, 30) * 88.57).where(fasting),
        'tc': clean(L('chol'), 1, 15) * 38.67, 'hdl': clean(L('hdl'), 0.2, 5) * 38.67,
        'egfr': eg_imp, 'dx_htn': g('hibpe'), 'dx_dm': g('diabe'), 'rx_htn': g('rxhibp'), 'rx_dm': g('rxdiab'),
        'statin': rxchol, 'smk': g('smoken'),
        'cvd': pd.Series(np.where((g('hearte') == 1) | (g('stroke') == 1), 1,
                                  np.where(g('hearte').notna() | g('stroke').notna(), 0, np.nan))),
    })
    st = stage(x)
    st['ckd'] = np.nan                              # not measurable in ELSA
    out = pd.concat([x.reset_index(drop=True), st.drop(columns=['dm', 'htn']).reset_index(drop=True)], axis=1)
    out['weight'] = wt.values; out['grip'] = clean(g('gripsum'), 1, 90).values
    out['cancer'] = g('cancre').values; out['frailty'] = g('frailty_index').values
    out['iwy'] = g('iwindy').values; out['iwm'] = g('iwindm').values
    return out.add_prefix(f't{0 if w == 2 else 1}_')


t0 = wave(2); t1 = wave(4)
a = pd.concat([d[['idauniq']], t0, t1], axis=1)
a['edu'] = d['elsa2_raeducl']; a['drink'] = d['elsa2_drink']; a['race'] = d['elsa2_raracem']

# mortality: ELSA end-of-life/death year available through 2012 only -> administrative censor 2012-12-31
ry = d[[f'elsa{w}_radyear' for w in range(2, 6)]].bfill(axis=1).iloc[:, 0]
t1_date = a['t1_iwy'] + (a['t1_iwm'].fillna(7) - 0.5) / 12
death_date = ry + 0.5
ADMIN = 2013.0
last_alive = pd.Series(np.nan, index=d.index)
for w in range(4, 10):
    yy = d[f'elsa{w}_iwindy']; mm = d[f'elsa{w}_iwindm']
    ok = d[f'elsa{w}_iwstat'].eq(0) & yy.notna()
    last_alive = last_alive.where(~ok, yy + (mm.fillna(7) - 0.5) / 12)
dead = (death_date > t1_date) & (death_date <= ADMIN)
cens = np.minimum(last_alive.fillna(t1_date), ADMIN)
cens = np.where(last_alive > 2012.5, ADMIN, cens)     # seen at w6+ => alive through admin date
a['death'] = dead.astype(int)
a['futime'] = np.where(dead, death_date - t1_date, cens - t1_date)
a['cohort'] = 'ELSA'
a.to_csv('derived/elsa_analytic.csv', index=False)
print(a.shape, 'deaths', a['death'].sum())
print(pd.crosstab(a['t0_ckm'], a['t1_ckm'], dropna=False))
