"""Harmonise CHARLS / HRS / ELSA analytic files into one long-format table (one row per person)
and add incident clinical CVD (CKM stage 4) after T1 with death as competing event."""
import numpy as np, pandas as pd

KEEP = ['age', 'male', 'bmi', 'waist', 'sbp', 'dbp', 'hba1c', 'tc', 'hdl', 'egfr', 'dx_htn', 'dx_dm', 'rx_htn',
        'rx_dm', 'statin', 'smk', 'cvd', 'adip', 'predm', 'hitg', 'ckd', 'mets', 'prevent', 'ckm', 'weight', 'grip',
        'cancer', 'frailty', 'iwy', 'iwm']


def date(y, m):
    return y + (pd.Series(m).fillna(7).values - 0.5) / 12


def incident_cvd(raw, waves, t1_date, admin=np.inf):
    """waves: list of (prefix, date_series) after T1 in order; raw has {prefix}hearte/stroke/(conhrtfe)."""
    n = len(raw); ev_t = np.full(n, np.nan); last_neg = t1_date.copy(); last_obs = t1_date.copy()
    for pre, dt in waves:
        cols = [pre + v for v in ('hearte', 'stroke', 'conhrtfe') if pre + v in raw]
        pos = (raw[cols] == 1).any(axis=1).values
        obs = raw[cols].notna().any(axis=1).values & np.isfinite(dt) & (dt <= admin)
        new = obs & pos & np.isnan(ev_t)
        ev_t[new] = (last_neg[new] + dt[new]) / 2
        neg = obs & ~pos & np.isnan(ev_t)
        last_neg[neg] = dt[neg]
        last_obs[obs & np.isnan(ev_t) | new] = dt[obs & np.isnan(ev_t) | new]
    return ev_t, last_neg


rows = []
# ---------------- CHARLS
c = pd.read_csv('derived/charls_analytic.csv'); cr = pd.read_csv('raw/charls_wide.csv', low_memory=False)
assert (c['id'].values == cr['id'].values).all()
x = pd.DataFrame({'pid': 'C' + c['id'].astype(str), 'cohort': 'CHARLS', 'edu': c['edu'], 'rural': c['rural'],
                  'race': np.nan, 'death': c['death'], 'futime': c['futime']})
for k in KEEP:
    x['t0_' + k] = c.get('w2011_' + k); x['t1_' + k] = c.get('w2015_' + k)
t1 = date(c['w2015_iwy'].values, c['w2015_iwm'].values)
waves = [(f'c{w}_', date(cr[f'c{w}_iwy'].values, cr.get(f'c{w}_iwm', pd.Series(np.nan, index=cr.index)).values)) for w in (2018, 2020)]
x['cvd_t'], x['cvd_lastneg'] = incident_cvd(cr, waves, t1)
x['asian'] = 1
rows.append(x)

# ---------------- HRS
h = pd.read_csv('derived/hrs_analytic.csv'); hr = pd.read_csv('raw/hrs_wide.csv', low_memory=False).set_index('hhidpn')
hr = hr.loc[h['hhidpn']].reset_index()
x = pd.DataFrame({'pid': 'H' + h['hhidpn'].astype(str), 'cohort': 'HRS', 'edu': h['edu'], 'rural': np.nan,
                  'race': h['race'], 'death': h['death'], 'futime': h['futime']})
for k in KEEP:
    x['t0_' + k] = h.get('t0_' + k); x['t1_' + k] = h.get('t1_' + k)
t1 = date(h['t1_iwy'].values, h['t1_iwm'].values)
cvd_t = np.full(len(h), np.nan); lastneg = t1.copy()
for y0 in (2006, 2008):
    m = (h['t0_year'] == y0).values
    ws = [(f'hrs{y}_', date(hr[f'hrs{y}_iwendy'].values, hr[f'hrs{y}_iwendm'].values)) for y in range(y0 + 6, 2021, 2)]
    e, ln = incident_cvd(hr[m].reset_index(drop=True), [(p, d[m]) for p, d in ws], t1[m])
    cvd_t[m] = e; lastneg[m] = ln
x['cvd_t'], x['cvd_lastneg'] = cvd_t, lastneg
x['asian'] = 0
rows.append(x)

# ---------------- ELSA (death known only to 2013 -> everything censored there)
e = pd.read_csv('derived/elsa_analytic.csv'); er = pd.read_csv('raw/elsa_wide.csv', low_memory=False)
x = pd.DataFrame({'pid': 'E' + e['idauniq'].astype(str), 'cohort': 'ELSA', 'edu': e['edu'], 'rural': np.nan,
                  'race': e['race'], 'death': e['death'], 'futime': e['futime']})
for k in KEEP:
    x['t0_' + k] = e.get('t0_' + k); x['t1_' + k] = e.get('t1_' + k)
t1 = date(e['t1_iwy'].values, e['t1_iwm'].values)
ws = [(f'elsa{w}_', date(er[f'elsa{w}_iwindy'].values, er[f'elsa{w}_iwindm'].values)) for w in range(5, 10)]
x['cvd_t'], x['cvd_lastneg'] = incident_cvd(er, ws, t1, admin=2013.0)
x['asian'] = 0
rows.append(x)

p = pd.concat(rows, ignore_index=True)
p['cvd_t'] = p['cvd_t'] - np.concatenate([date(r['t1_iwy'].values, r['t1_iwm'].values) for r in rows])
p['cvd_lastneg'] = p['cvd_lastneg'] - np.concatenate([date(r['t1_iwy'].values, r['t1_iwm'].values) for r in rows])
p.to_csv('derived/pooled.csv', index=False)
print(p.groupby('cohort').agg(n=('pid', 'size'), deaths=('death', 'sum'), cvd=('cvd_t', lambda s: s.notna().sum())))
