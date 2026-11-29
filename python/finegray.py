"""Fine-Gray subdistribution hazard via finegray-style data expansion (Geskus 2011):
competing-event subjects stay in the risk set after their event with weight G(t)/G(T_i).
Fit as weighted Cox with entry times, robust SE clustered on person. Combined with IPTW x IPCW."""
import numpy as np, pandas as pd, warnings
from lifelines import CoxPHFitter, KaplanMeierFitter, AalenJohansenFitter
from analysis import p, meta, fmt
from ipw import eligible, weights, G
warnings.filterwarnings('ignore')


def cvd_outcome(c):
    ev = c.cvd_t.notna() & (c.cvd_t > 0)
    T = np.where(ev, c.cvd_t, np.where(c.death == 1, c.futime, c.cvd_lastneg))
    E = np.where(ev, 1, np.where(c.death == 1, 2, 0))
    ok = np.isfinite(T) & (T > 0)
    c = c[ok].copy(); c['Tc'] = T[ok]; c['Ec'] = E[ok]
    return c


def fg_expand(c, grid=0.25):
    km = KaplanMeierFitter().fit(c['Tc'], (c['Ec'] == 0).astype(int))
    Gf = lambda t: km.survival_function_at_times(np.atleast_1d(t)).values
    tmax = c['Tc'].max()
    rows = []
    for i, r in c.reset_index().iterrows():
        base = {'pid': r['pid'], 'w0': r['w'], **{g: float(r['grp'] == g) for g in G}}
        if r['Ec'] != 2:
            rows.append({**base, 'start': 0.0, 'stop': r['Tc'], 'E': int(r['Ec'] == 1), 'wfg': 1.0})
        else:
            Ti = r['Tc']; GTi = Gf(Ti)[0]
            rows.append({**base, 'start': 0.0, 'stop': Ti, 'E': 0, 'wfg': 1.0})
            cuts = np.arange(Ti, tmax + grid, grid)
            for a, b in zip(cuts[:-1], cuts[1:]):
                wt = Gf(b)[0] / GTi if GTi > 0 else 0
                if wt <= 1e-4:
                    break
                rows.append({**base, 'start': a, 'stop': b, 'E': 0, 'wfg': wt})
    d = pd.DataFrame(rows)
    d['w'] = d['w0'] * d['wfg']
    return d[d['stop'] > d['start']]


def fit_fg(d):
    cph = CoxPHFitter(penalizer=1e-5).fit(d[G + ['start', 'stop', 'E', 'w', 'pid']], duration_col='stop', event_col='E',
                                          entry_col='start', weights_col='w', cluster_col='pid', robust=True)
    return cph.summary.loc[G, ['coef', 'se(coef)']]


if __name__ == '__main__':
    res = {}; cif_store = {}
    for co in ['CHARLS', 'HRS', 'ELSA']:
        c, _ = weights(eligible(p[p.cohort == co]))
        c = cvd_outcome(c)
        d = fg_expand(c)
        r = fit_fg(d); res[co] = r
        print(f'{co}: N={len(c)} CVD={int((c.Ec==1).sum())} competing deaths={int((c.Ec==2).sum())} rows={len(d)}')
        print('   IPW sHR:', {g: fmt(*r.loc[g]) for g in G})
        cif = {}
        for g in ['stable'] + G:
            m = (c.grp == g).values
            for k in (1, 2):
                aj = AalenJohansenFitter(calculate_variance=False).fit(c.Tc[m], c.Ec[m], event_of_interest=k, weights=c.w[m])
                cif[(g, k)] = aj.cumulative_density_
        cif_store[co] = cif
        print('   4y weighted CIF CVD / death-without-CVD:',
              {g: (round(float(cif[(g, 1)].loc[:4].iloc[-1, 0]), 3), round(float(cif[(g, 2)].loc[:4].iloc[-1, 0]), 3)) for g in ['stable'] + G})
    m = meta(res)
    print('pooled sHR CVD:', {g: f'{v[0]:.2f} ({v[1]:.2f}–{v[2]:.2f}) I2={v[3]:.0%}' for g, v in m.items()})
    pd.to_pickle({'fg': res, 'cif': cif_store}, 'derived/fg_results.pkl')


def mirror():
    """Death free of incident CVD as event of interest, CVD as competing."""
    res = {}
    for co in ['CHARLS', 'HRS', 'ELSA']:
        c, _ = weights(eligible(p[p.cohort == co]))
        c = cvd_outcome(c); c['Ec'] = c['Ec'].map({0: 0, 1: 2, 2: 1})
        r = fit_fg(fg_expand(c)); res[co] = r
        print(co, 'sHR death without CVD:', {g: fmt(*r.loc[g]) for g in G})
    m = meta(res)
    print('pooled:', {g: f'{v[0]:.2f} ({v[1]:.2f}–{v[2]:.2f}) I2={v[3]:.0%}' for g, v in m.items()})
    return res
