"""Shared CKM staging utilities (2023 AHA advisory / 2026 AHA/ACC/ADA/ASN guideline, operational)."""
import numpy as np
import pandas as pd

# ---------- PREVENT base 10-year total CVD (Khan et al., Circulation 2024) ----------
PREVENT = {
    # female, male
    'age': (0.793933, 0.768853), 'nonhdl': (0.030524, 0.073617), 'hdl': (-0.160686, -0.095443),
    'sbp_lo': (-0.239400, -0.434735), 'sbp_hi': (0.360078, 0.336266), 'dm': (0.866760, 0.769286),
    'smk': (0.536074, 0.438687), 'egfr_lo': (0.604592, 0.537898), 'egfr_hi': (0.043377, 0.016483),
    'bptx': (0.315167, 0.288879), 'statin': (-0.147765, -0.133735), 'tx_sbp': (-0.066361, -0.047592),
    'tx_nonhdl': (0.119788, 0.150273), 'age_nonhdl': (-0.081972, -0.051787), 'age_hdl': (0.030677, 0.019117),
    'age_sbp': (-0.094635, -0.104948), 'age_dm': (-0.270570, -0.225195), 'age_smk': (-0.078715, -0.089507),
    'age_egfr': (-0.163781, -0.154370), 'const': (-3.307728, -3.031168),
}


def prevent_cvd10(age, male, tc_mgdl, hdl_mgdl, sbp, dm, smk, egfr, bptx, statin):
    """Vectorised PREVENT base model 10-y total CVD risk. Returns NaN outside age 30-79 or missing input."""
    age = np.asarray(age, float); male = np.asarray(male, float)
    tc = np.asarray(tc_mgdl, float) / 38.67; hdl = np.asarray(hdl_mgdl, float) / 38.67
    sbp = np.asarray(sbp, float); egfr = np.asarray(egfr, float)
    dm = np.asarray(dm, float); smk = np.asarray(smk, float); bptx = np.asarray(bptx, float); statin = np.asarray(statin, float)
    a = (age - 55) / 10
    nonhdl = (tc - hdl) - 3.5
    h = (hdl - 1.3) / 0.3
    slo = (np.minimum(sbp, 110) - 110) / 20
    shi = (np.maximum(sbp, 110) - 130) / 20
    elo = (np.minimum(egfr, 60) - 60) / -15
    ehi = (np.maximum(egfr, 60) - 90) / -15
    out = np.full(age.shape, np.nan)
    for sx, idx in ((0, male == 0), (1, male == 1)):
        c = {k: v[sx] for k, v in PREVENT.items()}
        x = (c['const'] + c['age'] * a + c['nonhdl'] * nonhdl + c['hdl'] * h + c['sbp_lo'] * slo + c['sbp_hi'] * shi
             + c['dm'] * dm + c['smk'] * smk + c['egfr_lo'] * elo + c['egfr_hi'] * ehi + c['bptx'] * bptx
             + c['statin'] * statin + c['tx_sbp'] * bptx * shi + c['tx_nonhdl'] * statin * nonhdl
             + c['age_nonhdl'] * a * nonhdl + c['age_hdl'] * a * h + c['age_sbp'] * a * shi + c['age_dm'] * a * dm
             + c['age_smk'] * a * smk + c['age_egfr'] * a * elo)
        out[idx] = (np.exp(x) / (1 + np.exp(x)))[idx]
    out[(age < 30) | (age > 79)] = np.nan
    return out


# ---------- eGFR (CKD-EPI 2021 creatinine; 2012 cystatin; 2021 creatinine-cystatin) ----------
def egfr_cr(scr, age, female):
    scr = np.asarray(scr, float); age = np.asarray(age, float); f = np.asarray(female, float) == 1
    k = np.where(f, 0.7, 0.9); a = np.where(f, -0.241, -0.302)
    return 142 * np.minimum(scr / k, 1) ** a * np.maximum(scr / k, 1) ** -1.200 * 0.9938 ** age * np.where(f, 1.012, 1)


def egfr_cys(cys, age, female):
    cys = np.asarray(cys, float); age = np.asarray(age, float); f = np.asarray(female, float) == 1
    return 133 * np.minimum(cys / 0.8, 1) ** -0.499 * np.maximum(cys / 0.8, 1) ** -1.328 * 0.996 ** age * np.where(f, 0.932, 1)


def egfr_crcys(scr, cys, age, female):
    scr = np.asarray(scr, float); cys = np.asarray(cys, float); age = np.asarray(age, float); f = np.asarray(female, float) == 1
    k = np.where(f, 0.7, 0.9); a = np.where(f, -0.219, -0.144)
    return (135 * np.minimum(scr / k, 1) ** a * np.maximum(scr / k, 1) ** -0.544 * np.minimum(cys / 0.8, 1) ** -0.323
            * np.maximum(cys / 0.8, 1) ** -0.778 * 0.9961 ** age * np.where(f, 0.963, 1))


def _any(*cols):
    """Row-wise OR treating NaN as False; NaN only if every input is NaN."""
    m = pd.concat([pd.Series(c).reset_index(drop=True).astype(float) for c in cols], axis=1)
    r = (m == 1).any(axis=1).astype(float)
    r[m.isna().all(axis=1)] = np.nan
    return r.values


def stage(df, asian=False):
    """df columns (any may be NaN): age, male, bmi, waist, sbp, dbp, hba1c, fpg (fasting only), tg, tc, hdl,
    egfr, dx_htn, dx_dm, rx_htn, rx_dm, statin, smk, cvd (self-report CHD/HF/stroke).
    Returns DataFrame with component flags, prevent risk and ckm stage (0-4)."""
    d = df.reset_index(drop=True)
    f = d['male'] == 0
    bmi_cut = 23 if asian else 25
    wc_hi = np.where(f, 80 if asian else 88, 90 if asian else 102)
    adip = _any(d['bmi'] >= bmi_cut, d['waist'] >= wc_hi)
    predm = _any((d['hba1c'] >= 5.7) & (d['hba1c'] < 6.5), (d['fpg'] >= 100) & (d['fpg'] < 126))
    dm = _any(d['hba1c'] >= 6.5, d['fpg'] >= 126, d['dx_dm'], d['rx_dm'])
    htn = _any(d['sbp'] >= 130, d['dbp'] >= 80, d['dx_htn'], d['rx_htn'])
    hitg = (d['tg'] >= 135).astype(float).where(d['tg'].notna())
    ckd = (d['egfr'] < 60).astype(float).where(d['egfr'].notna())
    # metabolic syndrome (harmonised ATP III/IDF): >=3 of 5
    ms_c = pd.DataFrame({
        'wc': (d['waist'] >= wc_hi).astype(float).where(d['waist'].notna()),
        'tg': (d['tg'] >= 150).astype(float).where(d['tg'].notna()),
        'hdl': (d['hdl'] < np.where(f, 50, 40)).astype(float).where(d['hdl'].notna()),
        'bp': _any(d['sbp'] >= 130, d['dbp'] >= 85, d['rx_htn']),
        'glu': _any(d['fpg'] >= 100, d['hba1c'] >= 5.7, d['rx_dm']),
    })
    mets = (ms_c.fillna(0).sum(axis=1) >= 3).astype(float)
    risk = prevent_cvd10(d['age'], d['male'], d['tc'], d['hdl'], d['sbp'], np.nan_to_num(dm), d['smk'].fillna(0),
                         d['egfr'], d['rx_htn'].fillna(0), d['statin'].fillna(0))
    st3 = _any(d['egfr'] < 30, risk >= 0.20)
    st2 = _any(htn, dm, hitg, ckd, mets)
    st1 = _any(adip, predm)
    s = np.where(d['cvd'] == 1, 4, np.where(st3 == 1, 3, np.where(st2 == 1, 2, np.where(st1 == 1, 1, 0)))).astype(float)
    # stage undeterminable when core biomarkers missing
    core_missing = d[['hba1c', 'sbp', 'bmi']].isna().any(axis=1) & (d['cvd'] != 1)
    s[core_missing.values] = np.nan
    return pd.DataFrame({'adip': adip, 'predm': predm, 'dm': dm, 'htn': htn, 'hitg': hitg, 'ckd': ckd, 'mets': mets,
                         'prevent': risk, 'ckm': s})
