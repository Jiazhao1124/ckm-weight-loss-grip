import numpy as np, pandas as pd, warnings
from lifelines import CoxPHFitter, AalenJohansenFitter
from analysis import p, sample, design, COV, meta, fmt
import statsmodels.api as sm
warnings.filterwarnings('ignore')
G = ['gain', 'loss_pres', 'loss_cat']

print('=== CKM regression at T1 (stage <=1) and progression (stage 3 from 2) by weight group')
for co in ['CHARLS', 'HRS', 'ELSA']:
    s = sample(p[p.cohort == co]); s = s[s.t1_ckm.notna()]
    s['regress'] = (s.t1_ckm <= 1).astype(int)
    X = design(s); cols = G + [c for c in COV if X[c].std() > 0]
    m = sm.Logit(s['regress'], sm.add_constant(X[cols])).fit(disp=0)
    print(co, s.groupby('grp')['regress'].mean().round(3).to_dict(),
          {g: f'OR {np.exp(m.params[g]):.2f} ({np.exp(m.conf_int().loc[g,0]):.2f}–{np.exp(m.conf_int().loc[g,1]):.2f})' for g in G})

print('\n=== Incident clinical CVD (stage 4), cause-specific Cox, death competing')
res = {}
for co in ['CHARLS', 'HRS', 'ELSA']:
    s = sample(p[p.cohort == co])
    ev = s.cvd_t.notna() & (s.cvd_t > 0)
    T = np.where(ev, s.cvd_t, np.where(s.death == 1, s.futime, s.cvd_lastneg))
    E = np.where(ev, 1, np.where(s.death == 1, 2, 0))
    ok = np.isfinite(T) & (T > 0)
    s, T, E = s[ok], T[ok], E[ok]
    X = design(s); X['T'] = T; X['E'] = (E == 1).astype(int)
    cols = G + [c for c in COV if X[c].std() > 0]
    r = CoxPHFitter(penalizer=1e-4).fit(X[cols + ['T', 'E']], 'T', 'E').summary.loc[G, ['coef', 'se(coef)']]
    res[co] = r
    n = pd.crosstab(s.grp, E)
    print(co, f'N={len(s)} CVD={int((E==1).sum())} competing death={int((E==2).sum())}')
    print('  events by grp:', n[1].to_dict() if 1 in n else {})
    print('  csHR:', {g: fmt(*r.loc[g]) for g in G})
    # cumulative incidence at 4y
    cif = {}
    for g in ['stable'] + G:
        m = (s.grp == g).values
        aj = AalenJohansenFitter(calculate_variance=False, seed=2026).fit(T[m], E[m], event_of_interest=1)
        cif[g] = round(float(aj.cumulative_density_.loc[:4].iloc[-1, 0]), 3)
    print('  4y CIF CVD:', cif)
mres = meta(res)
print('  pooled csHR:', {g: f'{v[0]:.2f} ({v[1]:.2f}–{v[2]:.2f}) I2={v[3]:.0%}' for g, v in mres.items()})

print('\n=== Continuous: per 5% weight loss, effect modification by grip change (death)')
for co in ['CHARLS', 'HRS']:
    s = sample(p[p.cohort == co]); X = design(s)
    X['wloss5'] = (-s['dwt']).clip(lower=0) / 0.05
    X['wgain5'] = s['dwt'].clip(lower=0) / 0.05
    X['gripdec10'] = (-s['dgrip']).clip(lower=0) / 0.10
    X['int'] = X['wloss5'] * X['gripdec10']
    cols = ['wloss5', 'wgain5', 'gripdec10', 'int'] + [c for c in COV if X[c].std() > 0]
    r = CoxPHFitter(penalizer=1e-4).fit(X[cols + ['T', 'E']], 'T', 'E').summary.loc[['wloss5', 'wgain5', 'gripdec10', 'int'], ['exp(coef)', 'p']]
    print(co); print(r.round(3).to_string())
