import numpy as np, pandas as pd, warnings
from lifelines import CoxPHFitter
warnings.filterwarnings('ignore')

p = pd.read_csv('derived/pooled.csv', low_memory=False)
GRIP_DROP = -0.10   # relative decline in grip defining "catabolic" weight loss


def sample(p, excl_t1_cvd=True, excl_cancer=False, min_age=50):
    s = p[(p['t0_age'] >= min_age) & p['t0_ckm'].isin([2, 3])].copy()
    s = s[s['t0_weight'].notna() & s['t1_weight'].notna() & s['t0_grip'].notna() & s['t1_grip'].notna()]
    s = s[s['futime'].notna() & (s['futime'] > 0)]
    if excl_t1_cvd:
        s = s[s['t1_cvd'] != 1]
    if excl_cancer:
        s = s[(s['t0_cancer'] != 1) & (s['t1_cancer'] != 1)]
    s['dwt'] = (s['t1_weight'] - s['t0_weight']) / s['t0_weight']
    s['dgrip'] = (s['t1_grip'] - s['t0_grip']) / s['t0_grip']
    s = s[s['dwt'].between(-0.4, 0.4) & s['dgrip'].between(-0.8, 1.5)]
    s['grp'] = np.select([s['dwt'] >= 0.05, s['dwt'] <= -0.05], ['gain', 'loss'], 'stable')
    s.loc[(s['grp'] == 'loss') & (s['dgrip'] <= GRIP_DROP), 'grp'] = 'loss_cat'
    s.loc[s['grp'] == 'loss', 'grp'] = 'loss_pres'
    return s


COV = ['t0_age', 'male', 'edu_hi', 't0_smk', 't0_bmi', 't0_sbp', 't0_hba1c', 'dm', 't0_ckm3', 't0_grip_z']


def design(s):
    X = pd.DataFrame(index=s.index)
    X['t0_age'] = s['t0_age']; X['male'] = s['t0_male']
    X['edu_hi'] = (s['edu'] >= 2).astype(float).where(s['edu'].notna())
    X['t0_smk'] = s['t0_smk'].fillna(0)
    for v in ['t0_bmi', 't0_sbp', 't0_hba1c']:
        X[v] = s[v].fillna(s.groupby('cohort')[v].transform('median'))
    X['dm'] = ((s['t0_dx_dm'] == 1) | (s['t0_rx_dm'] == 1) | (s['t0_hba1c'] >= 6.5)).astype(float)
    X['t0_ckm3'] = (s['t0_ckm'] == 3).astype(float)
    X['t0_grip_z'] = s.groupby(['cohort', 't0_male'])['t0_grip'].transform(lambda g: (g - g.mean()) / g.std())
    for gname in ['gain', 'loss_pres', 'loss_cat']:
        X[gname] = (s['grp'] == gname).astype(float)
    X = X.fillna(X.median())
    X['T'] = s['futime']; X['E'] = s['death']
    return X


def cox_groups(s, adjust=True):
    X = design(s)
    cols = ['gain', 'loss_pres', 'loss_cat'] + [c for c in (COV if adjust else []) if X[c].std() > 0]
    cph = CoxPHFitter(penalizer=1e-4).fit(X[cols + ['T', 'E']], 'T', 'E')
    return cph.summary.loc[['gain', 'loss_pres', 'loss_cat'], ['coef', 'se(coef)']]


def meta(res):
    """res: dict cohort -> DataFrame(coef, se). DerSimonian-Laird random effects."""
    out = {}
    for g in ['gain', 'loss_pres', 'loss_cat']:
        b = np.array([r.loc[g, 'coef'] for r in res.values()]); se = np.array([r.loc[g, 'se(coef)'] for r in res.values()])
        w = 1 / se ** 2; bf = (w * b).sum() / w.sum(); Q = (w * (b - bf) ** 2).sum(); k = len(b)
        tau2 = max(0, (Q - (k - 1)) / (w.sum() - (w ** 2).sum() / w.sum()))
        wr = 1 / (se ** 2 + tau2); br = (wr * b).sum() / wr.sum(); ser = np.sqrt(1 / wr.sum())
        I2 = max(0, (Q - (k - 1)) / Q) if Q > 0 else 0
        out[g] = (np.exp(br), np.exp(br - 1.96 * ser), np.exp(br + 1.96 * ser), I2)
    return out


def fmt(b, se):
    return f'{np.exp(b):.2f} ({np.exp(b - 1.96 * se):.2f}–{np.exp(b + 1.96 * se):.2f})'


def run(label, **kw):
    print(f'\n=== {label}')
    res = {}
    for co in ['CHARLS', 'HRS', 'ELSA']:
        s = sample(p[p['cohort'] == co], **kw)
        tab = s.groupby('grp').agg(n=('death', 'size'), d=('death', 'sum'), py=('futime', 'sum'))
        tab['rate/1000py'] = (tab['d'] / tab['py'] * 1000).round(1)
        r = cox_groups(s); res[co] = r
        print(co, f'N={len(s)} deaths={s.death.sum()} median FU={s.futime.median():.1f}y')
        print(tab[['n', 'd', 'rate/1000py']].T.to_string())
        print('  adj HR:', {g: fmt(*r.loc[g]) for g in r.index})
    m = meta(res)
    print('  pooled RE:', {g: f'{v[0]:.2f} ({v[1]:.2f}–{v[2]:.2f}) I2={v[3]:.0%}' for g, v in m.items()})
    return res


if __name__ == '__main__':
    s = sample(p)
    print(s.groupby('cohort')['dgrip'].describe())
    run('Primary: stage 2–3 at T0, CVD-free at T1, all-cause death')
    run('Sensitivity: exclude cancer at T0/T1', excl_cancer=True)
    run('Sensitivity: keep incident CVD during window', excl_t1_cvd=False)
