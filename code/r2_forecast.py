#!/usr/bin/env python3
"""R2: pre-registered forecast of the 2026 and 2027 CO2 growth (RESEARCH_DESIGN_20261105.md 3.3; ADDENDUM_2 D-F; ADDENDUM_3), read-only.

Model: the selected M1 (analysis/r2_model_selection.json): CGR = b0 + b1 E + b2 N, N = mean ERSSTv5 Nino-3.4 anomaly over months
(Jan_y - 5) .. (Dec_y - 5). Targets: NOAA global annual growth rate and the Mauna Loa annual-mean increase, each fitted on 1980-2025
without 1982, 1983, 1991, 1992, with its own leave-one-event-out RMSE.
Inputs: Jul-Oct 2026 Nino-3.4 by (a) ONI recursion with the base offset delta, or (b) OISST monthly means mapped to the ERSSTv5 scale by
the 1982-2026-06 regression (ADDENDUM_3 sections 1-2); Nov 2026 - Jun 2027 from the six NMME models of the 2026-10 initialization, each
shifted so that its Oct 2026 value equals the observed Oct value of the chosen basis, Jul 2027 = Jun 2027 (ADDENDUM_3 section 3).
Emissions: 2026 fossil = 2025 fossil x Carbon Monitor Jan-Aug 2026 / Jan-Aug 2025; 2027 = 2026 x (1 + mean 2015-2024 GCB2025 fossil
growth); land-use change 2026, 2027 = GCB2025 2025 estimate (4.1 GtCO2).
Monte Carlo (10000 draws, fixed seed): basis (a)/(b) with p = 0.5, one NMME model at random, residual N(0, LOEO RMSE of the target),
emissions x (1 + N(0, 0.02)); also the chance of exceeding the largest observed value (1980-2025). Output analysis/r2_forecast_2027.json. Usage: python3 -B r2_forecast.py
"""

from pathlib import Path
import os
RELEASE_ROOT = Path(__file__).resolve().parents[1]
RELEASE_MODEL_ROOT = Path(os.environ.get("GCB2D_ROOT", RELEASE_ROOT / "external" / "gcb2d"))

import csv
import datetime as dt
import json
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import enso_io as io  # noqa: E402
import r1r2_global as rg  # noqa: E402  (definitions only)

sys.path.insert(0, str(RELEASE_MODEL_ROOT / 'science_restart_20260929/main_line/holdout_201808'))
from ncreader import NC  # noqa: E402

OUT = io.ROOT/'analysis/r2_forecast_2027.json'
ADD3_SHA = '35be99aa3c1032b0068b337ac0fb93a718ab191f4916c8fd155f2a6cd845496b'
MODELS = ['CanESM5', 'CFSv2', 'GEM5.2_NEMO', 'NASA_GEOS5v2', 'NCAR_CCSM4', 'NCAR_CESM1']
LUC_2025 = 4.1/3.664
NDRAW, SEED, SIG_E = 10000, 20261106, 0.02


def observed_jul_oct(n34, oni):
    """(a) ONI recursion on the ERSSTv5 91-20 base, (b) OISST mapped to ERSSTv5; plus the diagnostics."""
    d = [oni[(2026, m)]-(n34[rg.shift(2026, m, -1)]+n34[(2026, m)]+n34[rg.shift(2026, m, 1)])/3
         for m in range(1, 13) if (2026, m) in oni and rg.shift(2026, m, 1) in n34 and rg.shift(2026, m, -1) in n34]
    delta = float(np.mean(d))
    a = {(2026, 5): n34[(2026, 5)], (2026, 6): n34[(2026, 6)]}
    for m in range(6, 10):            # x(m+1) = 3 (ONI(m) - delta) - x(m-1) - x(m)
        a[(2026, m+1)] = 3*(oni[(2026, m)]-delta)-a[(2026, m-1)]-a[(2026, m)]
    oi = io.nino34_weekly_monthly()
    keys = sorted(k for k in oi if k in n34 and k >= (1982, 1))
    c = np.polyfit([oi[k][0] for k in keys], [n34[k] for k in keys], 1)
    resid = np.array([n34[k]-np.polyval(c, oi[k][0]) for k in keys])
    b = {(2026, m): float(np.polyval(c, oi[(2026, m)][0])) for m in range(7, 11)}
    return ({k: v for k, v in a.items() if k[1] >= 7}, b,
            {'delta': delta, 'delta_months': len(d), 'oisst_map_intercept_slope': [float(c[1]), float(c[0])],
             'oisst_map_resid_sd': float(resid.std()), 'oisst_map_n': len(keys),
             'oisst_monthly_2026_jul_oct': {'%d-%02d' % k: oi[k][0] for k in sorted(b)}})


def nmme():
    out = {}
    for m in MODELS:
        with NC(io.path('nmme_2026100800', '%s.tmpsfc.202610.ENSMEAN.anom.nc' % m)) as f:
            t = np.asarray(f.read('target'), float)
            lat, lon = np.asarray(f.read('lat'), float), np.asarray(f.read('lon'), float)
            x = np.asarray(f.read('fcst'), float)
        la, lo = (lat >= -5) & (lat <= 5), (lon >= 190) & (lon <= 240)
        w = np.cos(np.radians(lat[la]))[:, None]*np.ones(lo.sum())[None]
        ser = {}
        for k, tt in enumerate(t):
            mm = int(round(tt))
            ser[(1960+mm//12, mm % 12+1)] = float((x[k][np.ix_(la, lo)]*w).sum()/w.sum())
        assert (2026, 10) in ser and (2027, 6) in ser, (m, sorted(ser)[:2], sorted(ser)[-2:])
        out[m] = ser
    return out


def series_for(n34, obs, model, basis_oct):
    s = {k: v for k, v in n34.items()}
    s.update(obs)
    shift = basis_oct-model[(2026, 10)]
    for k, v in model.items():
        if k >= (2026, 11):
            s[k] = v+shift
    s[(2027, 7)] = s[(2027, 6)]
    return s


def fit_target(target, tot, n34, L):
    years = [y for y in range(1980, 2026) if y not in rg.VOLCANIC and y in target]
    X = np.array([[tot[y]/io.PGC_PER_PPM, rg.window_mean(n34, y, L)] for y in years])
    Y = np.array([target[y] for y in years])
    b, fit = rg.fit_predict(X, Y, X)
    errs = []
    for y0 in rg.EVENTS:
        idx = [i for i, y in enumerate(years) if y in (y0, y0+1)]
        if len(idx) < 2:
            continue
        keep = np.setdiff1d(np.arange(len(Y)), idx)
        _, p = rg.fit_predict(X[keep], Y[keep], X[idx])
        errs += list(p-Y[idx])
    return b, float(np.sqrt(np.mean(np.square(errs)))), float(np.sqrt(np.mean((fit-Y)**2)))


def carbon_monitor_ratio():
    p = io.path('carbon_monitor', 'carbonmonitor_global_20261105.csv')
    tot = {2025: 0., 2026: 0.}
    last = None
    with open(p) as f:
        for row in csv.reader(f):
            if len(row) >= 4 and row[0] == 'WORLD':
                d = dt.datetime.strptime(row[1], '%d/%m/%Y').date()
                last = max(last or d, d)
                if d.year in tot and (d.month, d.day) <= (8, 31):
                    tot[d.year] += float(row[3])
    return tot[2026]/tot[2025], str(last)


def q(x):
    return {'median': float(np.median(x)), 'p10_p90': [float(np.percentile(x, 10)), float(np.percentile(x, 90))],
            'p2.5_p97.5': [float(np.percentile(x, 2.5)), float(np.percentile(x, 97.5))]}


def main():
    io.check_docs()
    assert io.sha(io.DOCS/'ADDENDUM_3_FORECAST_INPUTS_20261106.md') == ADD3_SHA
    assert not OUT.exists(), OUT
    sel = json.loads((io.ROOT/'analysis/r2_model_selection.json').read_text())
    prev = json.loads((io.ROOT/'analysis/r1r2_global.json').read_text())
    for p in ('r2_model_selection.json', 'r1r2_global.json'):
        io.USED[str(io.ROOT/'analysis'/p)] = io.sha(io.ROOT/'analysis'/p)
    assert sel['selected'] == 'M1_nino34_ersst', sel['selected']
    L = prev['lag']['lag_months']
    n34, oni = io.nino34_ersst(), io.oni()
    tot = {int(k): v for k, v in prev['total_emissions_PgC'].items()}
    gcb = io.gcb2025_global()
    fos = {y: gcb['fossil emissions excluding carbonation'][y]-gcb['cement carbonation sink'][y] for y in range(2015, 2025)}
    g = (fos[2024]/fos[2015])**(1/9.)-1
    r26, cm_last = carbon_monitor_ratio()
    fos25 = tot[2025]-LUC_2025
    E = {2026: fos25*r26+LUC_2025, 2027: fos25*r26*(1+g)+LUC_2025}
    gl = io.noaa_growth('co2_gr_gl.txt')
    mlo_mean = io.noaa_growth('co2_annmean_mlo.txt')
    mlo_inc = {y: mlo_mean[y]-mlo_mean[y-1] for y in mlo_mean if y-1 in mlo_mean}
    fit_targets = {'global_growth': gl, 'mlo_annual_mean_increase': mlo_inc}
    fits = {name: fit_target(t, tot, n34, L) for name, t in fit_targets.items()}
    obs_a, obs_b, diag = observed_jul_oct(n34, oni)
    nm = nmme()
    bases = {'a_oni_recursion': obs_a, 'b_oisst_mapped': obs_b}
    central = {}
    for bn, obs in bases.items():
        for m, ser in nm.items():
            s = series_for(n34, obs, ser, obs[(2026, 10)])
            N = {y: rg.window_mean(s, y, L) for y in (2026, 2027)}
            central[(bn, m)] = N
    rng = np.random.default_rng(SEED)
    keys = list(central)
    pick = rng.integers(0, 2, NDRAW)
    mod = rng.integers(0, len(MODELS), NDRAW)
    eps = rng.normal(0, SIG_E, NDRAW)
    res = {'design_sha256': io.DESIGN_SHA, 'addendum1_sha256': io.ADD1_SHA, 'addendum2_sha256': io.ADD2_SHA, 'addendum3_sha256': ADD3_SHA,
           'script_sha256': io.sha(Path(__file__).resolve()), 'model': 'M1_nino34_ersst', 'lag_months': L,
           'fits': {k: {'coef_intercept_E_N': v[0].tolist(), 'loeo_rmse': v[1], 'fit_rmse': v[2]} for k, v in fits.items()},
           'emissions_PgC': {'fossil_2025': fos25, 'luc_2025_2026_2027': LUC_2025, 'carbon_monitor_jan_aug_2026_over_2025': r26,
                             'carbon_monitor_last_day': cm_last, 'fossil_growth_2015_2024_per_yr': g, 'E_2026': E[2026], 'E_2027': E[2027]},
           'observed_nino34_jul_oct_2026': {'a_oni_recursion': {'%d-%02d' % k: v for k, v in sorted(obs_a.items())},
                                            'b_oisst_mapped': {'%d-%02d' % k: v for k, v in sorted(obs_b.items())}, 'diagnostics': diag},
           'nmme_raw_nino34': {m: {'%d-%02d' % k: v for k, v in sorted(s.items())} for m, s in nm.items()},
           'N_window_by_basis_and_model': {'%s|%s' % k: v for k, v in central.items()}, 'forecasts': {}}
    for name, (b, sig, _) in fits.items():
        resid = rng.normal(0, sig, (NDRAW, 2))
        out = {}
        for j, y in enumerate((2026, 2027)):
            Nd = np.array([central[(list(bases)[pick[i]], MODELS[mod[i]])][y] for i in range(NDRAW)])
            Ed = E[y]*(1+eps)/io.PGC_PER_PPM
            val = b[0]+b[1]*Ed+b[2]*Nd+resid[:, j]
            enso = b[2]*Nd*io.PGC_PER_PPM
            by_basis = {bn: float(np.median(val[pick == k])) for k, bn in enumerate(bases)}
            rec_year = max((yy for yy in fit_targets[name] if yy <= 2025), key=lambda yy: fit_targets[name][yy])
            out[str(y)] = {'ppm_per_yr': q(val), 'median_by_basis': by_basis, 'enso_attributable_PgC': q(enso),
                           'record_observed': {'year': rec_year, 'value': fit_targets[name][rec_year],
                                               'p_exceed': float(np.mean(val > fit_targets[name][rec_year]))},
                           'central_by_basis_model': {'%s|%s' % kk: float(b[0]+b[1]*E[y]/io.PGC_PER_PPM+b[2]*central[kk][y]) for kk in keys}}
        res['forecasts'][name] = out
    last = max(mlo_mean)
    m26 = mlo_mean[last]+np.median(res['forecasts']['mlo_annual_mean_increase']['2026']['ppm_per_yr']['median'])
    res['mlo_annual_mean_ppm'] = {'2025_observed': mlo_mean[last], '2026_median': float(m26),
                                  '2027_median': float(m26+res['forecasts']['mlo_annual_mean_increase']['2027']['ppm_per_yr']['median'])}
    res['inputs_sha256'] = io.USED
    OUT.write_text(json.dumps(res, indent=1))
    f = res['forecasts']
    print(json.dumps({'delta': round(diag['delta'], 3), 'obs_a': {k: round(v, 2) for k, v in res['observed_nino34_jul_oct_2026']['a_oni_recursion'].items()},
                      'obs_b': {k: round(v, 2) for k, v in res['observed_nino34_jul_oct_2026']['b_oisst_mapped'].items()},
                      'E': {k: round(v, 3) for k, v in res['emissions_PgC'].items() if isinstance(v, float)},
                      'global_2026': f['global_growth']['2026']['ppm_per_yr'], 'global_2027': f['global_growth']['2027']['ppm_per_yr'],
                      'global_2027_by_basis': f['global_growth']['2027']['median_by_basis'],
                      'mlo_2027': f['mlo_annual_mean_increase']['2027']['ppm_per_yr'], 'enso_2027_PgC': f['global_growth']['2027']['enso_attributable_PgC'],
                      'mlo_ppm': res['mlo_annual_mean_ppm'], 'fits': res['fits']}, indent=1))


if __name__ == '__main__':
    main()
