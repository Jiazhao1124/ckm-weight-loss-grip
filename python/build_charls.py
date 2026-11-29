import numpy as np, pandas as pd
from ckm_stage import stage, egfr_cr, egfr_crcys

d = pd.read_csv('raw/charls_wide.csv', low_memory=False)


def clean(x, lo, hi):
    x = pd.to_numeric(x, errors='coerce')
    return x.where((x >= lo) & (x <= hi))


def wave(w):
    g = lambda v: d[f'c{w}_{v}'] if f'c{w}_{v}' in d else pd.Series(np.nan, index=d.index)
    age = clean(g('age'), 40, 110); male = d['c2011_ragender']
    wt = clean(g('mweight'), 25, 200); ht = clean(g('mheight'), 1.2, 2.1)
    scr = clean(g('bl_crea'), 0.2, 15); cys = clean(g('bl_cysc'), 0.3, 9)
    eg = pd.Series(np.where(cys.notna() & scr.notna(), egfr_crcys(scr, cys, age, 1 - male), egfr_cr(scr, age, 1 - male)))
    fasting = g('bl_fasting') == 1
    x = pd.DataFrame({
        'age': age, 'male': male, 'bmi': wt / ht ** 2, 'waist': clean(g('mwaist'), 40, 160),
        'sbp': clean(g('systo'), 70, 260), 'dbp': clean(g('diasto'), 30, 160),
        'hba1c': clean(g('bl_hbalc'), 3, 18), 'fpg': clean(g('bl_glu'), 30, 700).where(fasting),
        'tg': clean(g('bl_tg'), 10, 3000).where(fasting), 'tc': clean(g('bl_cho'), 50, 600), 'hdl': clean(g('bl_hdl'), 10, 200),
        'egfr': eg, 'dx_htn': g('hibpe'), 'dx_dm': g('diabe'), 'rx_htn': g('rxhibp'), 'rx_dm': g('rxdiab'),
        'statin': g('rxdyslip'), 'smk': g('smoken'),
        'cvd': pd.Series(np.where((g('hearte') == 1) | (g('stroke') == 1), 1,
                                  np.where(g('hearte').notna() | g('stroke').notna(), 0, np.nan))),
    })
    st = stage(x, asian=True)
    out = pd.concat([x.reset_index(drop=True), st.drop(columns=['dm', 'htn']).reset_index(drop=True)], axis=1)
    out['weight'] = wt.values; out['grip'] = clean(g('gripsum'), 1, 90).values
    out['cancer'] = g('cancre').values; out['frailty'] = g('frailty_index').values
    out['iwy'] = g('iwy').values; out['iwm'] = g('iwm').values
    return out.add_prefix(f'w{w}_')


t0 = wave(2011); t1 = wave(2015)
a = pd.concat([d[['id']], t0, t1], axis=1)
a['edu'] = d['c2011_raeduc_c']; a['rural'] = d['c2011_hrural']; a['drink'] = d['c2011_drinkl']

# survival from T1 interview
ry, rm = d[[c for c in d if c.endswith('radyear')]].bfill(axis=1).iloc[:, 0], d[[c for c in d if c.endswith('radmonth')]].bfill(axis=1).iloc[:, 0]
t1_date = a['w2015_iwy'] + (a['w2015_iwm'].fillna(7) - 0.5) / 12
death_date = ry + (rm.fillna(7) - 0.5) / 12
last_alive = np.nan * t1_date
for w in [2015, 2018, 2020]:
    yy = d[f'c{w}_iwy']; mm = d.get(f'c{w}_iwm', pd.Series(np.nan, index=d.index))
    alive = d[f'c{w}_iwstat'] == 0
    last_alive = np.where(alive & yy.notna(), yy + (mm.fillna(7) - 0.5) / 12, last_alive)
a['death'] = (death_date > t1_date).astype(int)
a['futime'] = np.where(a['death'] == 1, death_date - t1_date, pd.Series(last_alive) - t1_date)
a['cohort'] = 'CHARLS'
a.to_csv('derived/charls_analytic.csv', index=False)
print(a.shape)
print(pd.crosstab(a['w2011_ckm'], a['w2015_ckm'], dropna=False))
