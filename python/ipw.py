"""Main estimator: stabilised multinomial IPTW x attrition IPCW, robust Cox, random-effects meta-analysis."""
import numpy as np, pandas as pd, warnings
import statsmodels.api as sm
from lifelines import CoxPHFitter
from analysis import p, design, COV, meta, fmt, GRIP_DROP
warnings.filterwarnings('ignore')
G = ['gain', 'loss_pres', 'loss_cat']
LEVELS = ['stable'] + G


def eligible(p, excl_t1_cvd=True):
    s = p[(p['t0_age'] >= 50) & p['t0_ckm'].isin([2, 3]) & p['t0_weight'].notna() & p['t0_grip'].notna()].copy()
    s = s[s['t1_iwy'].notna() & s['futime'].notna() & (s['futime'] > 0)]
    if excl_t1_cvd:
        s = s[s['t1_cvd'] != 1]
    s['dwt'] = (s['t1_weight'] - s['t0_weight']) / s['t0_weight']
    s['dgrip'] = (s['t1_grip'] - s['t0_grip']) / s['t0_grip']
    s['complete'] = (s['dwt'].between(-0.4, 0.4) & s['dgrip'].between(-0.8, 1.5)).astype(int)
    return s


def assign(s, grip_rule='rel10'):
    s = s.copy()
    s['grp'] = np.select([s['dwt'] >= 0.05, s['dwt'] <= -0.05], ['gain', 'loss'], 'stable')
    if grip_rule == 'rel10':
        dec = s['dgrip'] <= GRIP_DROP
    elif grip_rule == 'rel20':
        dec = s['dgrip'] <= -0.20
    elif grip_rule == 'abs5':
        dec = (s['t1_grip'] - s['t0_grip']) <= -5
    elif grip_rule == 'low_t1':   # sex-specific low grip at T1 (AWGS/EWGSOP-style: cohort-sex lowest quintile)
        q = s.groupby('t0_male')['t1_grip'].transform(lambda g: g.quantile(0.2))
        dec = (s['dgrip'] < 0) & (s['t1_grip'] <= q)
    s.loc[(s['grp'] == 'loss') & dec, 'grp'] = 'loss_cat'
    s.loc[s['grp'] == 'loss', 'grp'] = 'loss_pres'
    return s


def confounders(s):
    X = design(s.assign(grp=s.get('grp', 'stable')))[COV]
    return X


def weights(s, trunc=(0.01, 0.99), grip_rule="rel10"):
    """s: eligible rows (complete and incomplete). Returns s_complete with column w."""
    Xall = sm.add_constant(confounders(s).loc[:, lambda d: d.std() > 0])
    # IPCW for missing T1 weight/grip among T1 survivors
    lc = sm.Logit(s['complete'], Xall).fit(disp=0)
    pc = lc.predict(Xall)
    ipcw = s['complete'].mean() / pc
    c = s[s['complete'] == 1].copy()
    c = assign(c, grip_rule)
    Xc = Xall.loc[c.index]
    A = pd.Categorical(c['grp'], categories=LEVELS).codes
    mn = sm.MNLogit(A, Xc).fit(disp=0, maxiter=200)
    ps = np.asarray(mn.predict(Xc))
    ps_obs = ps[np.arange(len(c)), A]
    marg = np.bincount(A, minlength=4)[A] / len(A)
    w = marg / ps_obs * ipcw.loc[c.index].values
    lo, hi = np.quantile(w, trunc)
    c['w'] = np.clip(w, lo, hi)
    c['ps_obs'] = ps_obs
    return c, Xall


def smd(c, X, wcol=None):
    out = {}
    w = c[wcol].values if wcol else np.ones(len(c))
    for v in X.columns:
        if v == 'const':
            continue
        x = X.loc[c.index, v].values
        ref = c['grp'].values == 'stable'
        for g in G:
            m = c['grp'].values == g
            m1, m0 = np.average(x[m], weights=w[m]), np.average(x[ref], weights=w[ref])
            v1, v0 = np.average((x[m] - m1) ** 2, weights=w[m]), np.average((x[ref] - m0) ** 2, weights=w[ref])
            out[(v, g)] = abs(m1 - m0) / np.sqrt((v1 + v0) / 2 + 1e-12)
    return pd.Series(out)


def wcox(c, T='futime', E='death', extra=None):
    d = pd.DataFrame({g: (c['grp'] == g).astype(float) for g in G})
    d['T'] = c[T].values if isinstance(T, str) else T
    d['E'] = c[E].values if isinstance(E, str) else E
    d['w'] = c['w'].values
    cph = CoxPHFitter(penalizer=1e-5).fit(d, 'T', 'E', weights_col='w', robust=True)
    return cph.summary.loc[G, ['coef', 'se(coef)']]


if __name__ == '__main__':
    res = {}; dr = {}
    for co in ['CHARLS', 'HRS', 'ELSA']:
        s = eligible(p[p.cohort == co])
        c, X = weights(s)
        b0, b1 = smd(c, X).max(), smd(c, X, 'w').max()
        r = wcox(c); res[co] = r
        # doubly robust: weighted + covariate-adjusted
        Xd = design(c)[G + [v for v in COV if design(c)[v].std() > 0]]
        Xd['T'], Xd['E'], Xd['w'] = c['futime'].values, c['death'].values, c['w'].values
        rr = CoxPHFitter(penalizer=1e-5).fit(Xd, 'T', 'E', weights_col='w', robust=True).summary.loc[G, ['coef', 'se(coef)']]
        dr[co] = rr
        print(f'{co}: eligible {len(s)}, complete {len(c)} ({len(c)/len(s):.0%}), deaths {c.death.sum()}, '
              f'w range {c.w.min():.2f}-{c.w.max():.2f}, max SMD {b0:.2f} -> {b1:.2f}')
        print('   IPW HR :', {g: fmt(*r.loc[g]) for g in G})
        print('   DR  HR :', {g: fmt(*rr.loc[g]) for g in G})
    for lab, rs in [('IPW', res), ('DR', dr)]:
        m = meta(rs)
        print(f'pooled {lab}:', {g: f'{v[0]:.2f} ({v[1]:.2f}–{v[2]:.2f}) I2={v[3]:.0%}' for g, v in m.items()})
        m2 = meta({k: v for k, v in rs.items() if k != 'ELSA'})
        print(f'pooled {lab} CHARLS+HRS:', {g: f'{v[0]:.2f} ({v[1]:.2f}–{v[2]:.2f}) I2={v[3]:.0%}' for g, v in m2.items()})
    pd.to_pickle({'ipw': res, 'dr': dr}, 'derived/ipw_results.pkl')
