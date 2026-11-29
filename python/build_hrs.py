import numpy as np, pandas as pd
from ckm_stage import stage, egfr_cys

d = pd.read_csv('raw/hrs_wide.csv', low_memory=False, na_values=['NULL'])
labs = {}
spec = {2006: ('ka1cadj', 'ktcadj', 'khdladj', 'kcyscadj'), 2008: ('la1cbiosadj', 'ltcbiosadj', 'lhdlbiosadj', 'lcyscadj'),
        2010: ('ma1cadj', 'mtcadj', 'mhdladj', 'mcyscadj'), 2012: ('na1cadj', 'ntcadj', 'nhdladj', 'ncyscadj')}
for y, (a1, tc, hdl, cy) in spec.items():
    l = pd.read_csv(f'raw/hrs_lab_{y}.csv', na_values=['NULL'], dtype={'HHID': str, 'PN': str})
    l['hhidpn'] = l['HHID'].astype(int) * 1000 + l['PN'].astype(int)
    l = l.rename(columns={f'hrs{y}_{a1}': 'hba1c', f'hrs{y}_{tc}': 'tc', f'hrs{y}_{hdl}': 'hdl', f'hrs{y}_{cy}': 'cys'})
    labs[y] = l[['hhidpn', 'hba1c', 'tc', 'hdl', 'cys']].set_index('hhidpn')


def clean(x, lo, hi):
    x = pd.to_numeric(x, errors='coerce')
    return x.where((x >= lo) & (x <= hi))


def wave(y):
    g = lambda v: d[f'hrs{y}_{v}'] if f'hrs{y}_{v}' in d else pd.Series(np.nan, index=d.index)
    lb = labs[y].reindex(d['hhidpn']).reset_index(drop=True)
    age = clean(g('ragey_b'), 25, 110); male = d['hrs2006_ragender']
    wt = clean(g('pmwght'), 25, 250); ht = clean(g('pmhght'), 1.2, 2.1)
    cys = clean(lb['cys'], 0.2, 10)
    cvd = np.where((g('hearte') == 1) | (g('stroke') == 1) | (g('conhrtfe') == 1), 1,
                   np.where(g('hearte').notna() | g('stroke').notna(), 0, np.nan))
    x = pd.DataFrame({
        'age': age, 'male': male, 'bmi': wt / ht ** 2, 'waist': clean(g('mwaist'), 40, 200),
        'sbp': clean(g('systo'), 70, 260), 'dbp': clean(g('diasto'), 30, 160),
        'hba1c': clean(lb['hba1c'], 3, 18), 'fpg': np.nan, 'tg': np.nan,
        'tc': clean(lb['tc'], 50, 600), 'hdl': clean(lb['hdl'], 10, 200),
        'egfr': pd.Series(egfr_cys(cys, age, 1 - male)), 'dx_htn': g('hibpe'), 'dx_dm': g('diabe'),
        'rx_htn': g('rxhibp'), 'rx_dm': g('rxdiab'), 'statin': g('rxhchol'), 'smk': g('smoken'), 'cvd': cvd,
    })
    st = stage(x, asian=False)
    out = pd.concat([x.reset_index(drop=True), st.drop(columns=['dm', 'htn']).reset_index(drop=True)], axis=1)
    out['weight'] = wt.values; out['grip'] = clean(g('grp'), 1, 120).values / 2  # grp = sum of both hands max
    out['gripmax'] = np.fmax(clean(g('grpl'), 1, 90), clean(g('grpr'), 1, 90)).values
    out['cancer'] = g('cancre').values
    out['iwy'] = g('iwendy').values; out['iwm'] = g('iwendm').values
    return out


W = {y: wave(y) for y in (2006, 2008, 2010, 2012)}
# half-sample: baseline 2006 if biomarkers present in 2006, else 2008
use06 = W[2006]['hba1c'].notna()
use08 = (~use06) & W[2008]['hba1c'].notna()
rows = []
for flag, t0y in ((use06, 2006), (use08, 2008)):
    t0 = W[t0y][flag.values].add_prefix('t0_'); t1 = W[t0y + 4][flag.values].add_prefix('t1_')
    blk = pd.concat([d.loc[flag.values, ['hhidpn']].reset_index(drop=True), t0.reset_index(drop=True), t1.reset_index(drop=True)], axis=1)
    blk['t0_year'] = t0y
    rows.append(blk)
a = pd.concat(rows, ignore_index=True)
idx = d.set_index('hhidpn')
a['race'] = idx.loc[a['hhidpn'], 'hrs2006_raracem'].values
a['hisp'] = idx.loc[a['hhidpn'], 'hrs2006_rahispan'].values
a['edu'] = idx.loc[a['hhidpn'], 'hrs2006_raeducl'].values

ry = d[[c for c in d if c.endswith('_radyear')]].bfill(axis=1).iloc[:, 0]
rm = d[[c for c in d if c.endswith('_radmonth')]].bfill(axis=1).iloc[:, 0]
dd = pd.Series((ry + (rm.fillna(7) - 0.5) / 12).values, index=d['hhidpn'])
last = pd.Series(np.nan, index=d.index)
for y in range(2006, 2022, 2):
    if f'hrs{y}_iwendy' in d:
        yy = d[f'hrs{y}_iwendy']; mm = d[f'hrs{y}_iwendm']
        last = np.where(yy.notna(), yy + (mm.fillna(7) - 0.5) / 12, last)
last = pd.Series(last, index=d['hhidpn'])
t1d = a['t1_iwy'] + (a['t1_iwm'].fillna(7) - 0.5) / 12
death_d = dd.reindex(a['hhidpn']).values
a['death'] = ((death_d > t1d) & pd.notna(death_d)).astype(int)
a['futime'] = np.where(a['death'] == 1, death_d - t1d, last.reindex(a['hhidpn']).values - t1d)
a['cohort'] = 'HRS'
a.to_csv('derived/hrs_analytic.csv', index=False)
print(a.shape, a['t0_year'].value_counts().to_dict())
print(pd.crosstab(a['t0_ckm'], a['t1_ckm'], dropna=False))
