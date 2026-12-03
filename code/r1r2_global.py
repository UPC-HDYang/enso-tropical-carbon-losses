#!/usr/bin/env python3
"""R1 global and the R2 regression (RESEARCH_DESIGN_20261105.md sections 3.1-3.3; ADDENDUM_1 A, B, E), read-only on the data.

1. Lag L between Nino-3.4 (ERSSTv5) and the detrended NOAA global CO2 growth rate g(t) = trend(t+6) - trend(t-6), 1980-2025, L = 0..12.
2. GCB2025 annual anomalies (1980-2024) of atmospheric growth, emissions, ocean and land sinks and the imbalance for each strong
   El Nino: linear trend fitted on ENSO-neutral years (|annual-mean ONI| < 0.5) as the baseline; sensitivity baseline = mean of the
   two nearest neutral years before y0 and after y0+1.
3. R2 regression CGR_y = b0 + b1 E_y + b2 N_y + e on 1980-2025 without 1982, 1983, 1991, 1992; E = GCB2025 fossil (incl. the cement
   carbonation sink, as GCB) + land-use change in ppm/yr (2.124 PgC/ppm; 2025 = 2024 x 42.1/42.4, the GCB2025 preliminary total);
   N_y = mean predictor over months (Jan_y - L) .. (Dec_y - L); M1 Nino-3.4 (ERSSTv5), M2 RONI; M3 (ERA5 tropical land temperature)
   is run by a separate script once ERA5 is complete. Leave-one-event-out and leave-one-year-out cross validation.
Output analysis/r1r2_global.json. Usage: python3 -B r1r2_global.py
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import enso_io as io  # noqa: E402

OUT = io.ROOT/'analysis/r1r2_global.json'
EVENTS = [1972, 1982, 1987, 1991, 1997, 2009, 2015, 2023]   # y0 (ONI peak >= 1.5), design section 3.1
VOLCANIC = {1982, 1983, 1991, 1992}
TOTAL_2025_OVER_2024 = 42.1/42.4   # GCB2025 press release: total CO2 emissions 42.4 GtCO2 (2024), 42.1 (2025 preliminary)


def shift(y, m, k):
    i = y*12+(m-1)+k
    return (i//12, i % 12+1)


def lag_analysis():
    co2 = io.noaa_monthly_gl()
    trend = {(int(y), int(m)): t for y, m, t in zip(co2['year'], co2['month'], co2['trend'])}
    n34 = io.nino34_ersst()
    keys = [(y, m) for y in range(1980, 2026) for m in range(1, 13)]
    g = np.array([trend[shift(y, m, 6)]-trend[shift(y, m, -6)] for y, m in keys])
    t = np.arange(len(keys), dtype=float)
    gd = g-np.polyval(np.polyfit(t, g, 1), t)
    volc = np.array([1982 <= y <= 1984 or 1991 <= y <= 1993 for y, m in keys])
    corr, corr_nv = {}, {}
    for L in range(13):
        x = np.array([n34[shift(y, m, -L)] for y, m in keys])
        corr[L] = float(np.corrcoef(gd, x)[0, 1])
        corr_nv[L] = float(np.corrcoef(gd[~volc], x[~volc])[0, 1])
    L = max(corr, key=corr.get)
    return {'lag_months': L, 'corr_by_lag': corr, 'corr_by_lag_without_volcanic_descriptive': corr_nv,
            'lag_without_volcanic_descriptive': max(corr_nv, key=corr_nv.get), 'n_months': len(keys)}


def annual_oni():
    o = io.oni()
    acc = {}
    for (y, m), v in o.items():
        acc.setdefault(y, []).append(v)
    return {y: float(np.mean(v)) for y, v in acc.items() if len(v) == 12}


def gcb_anomalies(neutral):
    g = io.gcb2025_global()
    years = list(range(1980, 2025))
    out = {}
    for var, series in g.items():
        yv = np.array([series[y] for y in years])
        nm = np.array([y in neutral for y in years])
        coef = np.polyfit(np.array(years)[nm], yv[nm], 1)
        base = np.polyval(coef, years)
        an = dict(zip(years, (yv-base).tolist()))
        ev = {}
        for y0 in EVENTS:
            if y0 < 1980 or y0+1 > 2024:
                continue
            before = [y for y in sorted(neutral, reverse=True) if y < y0 and y >= 1980][:2]
            after = [y for y in sorted(neutral) if y > y0+1 and y <= 2024][:2]
            alt = float(np.mean([series[y] for y in before+after])) if before and after else None
            ev[str(y0)] = {'y0': an[y0], 'y0_plus_1': an[y0+1], 'two_year_sum': an[y0]+an[y0+1],
                           'value_y0': series[y0], 'value_y0_plus_1': series[y0+1],
                           'alt_baseline_years': before+after,
                           'alt_anomaly_y0': None if alt is None else series[y0]-alt,
                           'alt_anomaly_y0_plus_1': None if alt is None else series[y0+1]-alt}
        out[var] = {'trend_per_year': float(coef[0]), 'events': ev}
    return out, g


def window_mean(series, y, L):
    vals = [series.get(shift(y, m, -L)) for m in range(1, 13)]
    return None if any(v is None for v in vals) else float(np.mean(vals))


def fit_predict(X, y, Xp):
    A = np.column_stack([np.ones(len(X)), X])
    b, *_ = np.linalg.lstsq(A, y, rcond=None)
    return b, np.column_stack([np.ones(len(Xp)), Xp])@b


def regression(L, gcb):
    cgr = io.noaa_growth()
    tot = {y: gcb['fossil emissions excluding carbonation'][y]-gcb['cement carbonation sink'][y]+gcb['land-use change emissions'][y]
           for y in range(1980, 2025)}
    tot[2025] = tot[2024]*TOTAL_2025_OVER_2024
    preds = {'M1_nino34_ersst': io.nino34_ersst(), 'M2_roni': io.oni('RONI.ascii.txt')}
    years = [y for y in range(1980, 2026) if y not in VOLCANIC]
    res = {}
    for name, series in preds.items():
        rows = [(y, tot[y]/io.PGC_PER_PPM, window_mean(series, y, L), cgr[y]) for y in years]
        rows = [r for r in rows if r[2] is not None]
        yr = np.array([r[0] for r in rows])
        X = np.array([[r[1], r[2]] for r in rows])
        Y = np.array([r[3] for r in rows])
        b, fit = fit_predict(X, Y, X)
        loyo = np.array([fit_predict(np.delete(X, i, 0), np.delete(Y, i), X[i:i+1])[1][0] for i in range(len(Y))])
        held, errs = {}, []
        for y0 in EVENTS:
            idx = [i for i, y in enumerate(yr) if y in (y0, y0+1)]
            if len(idx) < 2:
                continue
            keep = np.setdiff1d(np.arange(len(Y)), idx)
            _, p = fit_predict(X[keep], Y[keep], X[idx])
            held[str(y0)] = {int(yr[i]): {'observed': float(Y[i]), 'predicted': float(pi)} for i, pi in zip(idx, p)}
            errs += list(p-Y[idx])
        res[name] = {'coef_intercept_E_N': b.tolist(), 'n_years': len(Y), 'years': yr.tolist(),
                     'fit_rmse': float(np.sqrt(np.mean((fit-Y)**2))), 'r2': float(1-np.var(fit-Y)/np.var(Y)),
                     'loyo_rmse': float(np.sqrt(np.mean((loyo-Y)**2))),
                     'loeo_rmse': float(np.sqrt(np.mean(np.square(errs)))), 'loeo_heldout': held,
                     'N_by_year': {int(r[0]): r[2] for r in rows}, 'E_ppm_by_year': {int(r[0]): r[1] for r in rows}}
    return res, tot


def main():
    io.check_docs()
    out = {'design_sha256': io.DESIGN_SHA, 'addendum1_sha256': io.ADD1_SHA, 'script_sha256': io.sha(Path(__file__).resolve())}
    out['lag'] = lag_analysis()
    aoni = annual_oni()
    neutral = sorted(y for y, v in aoni.items() if abs(v) < 0.5)
    out['neutral_years'] = neutral
    out['annual_oni'] = aoni
    out['gcb_anomalies'], gcb = gcb_anomalies(set(neutral))
    out['regression'], tot = regression(out['lag']['lag_months'], gcb)
    out['total_emissions_PgC'] = tot
    out['inputs_sha256'] = io.USED
    OUT.parent.mkdir(parents=True, exist_ok=True)
    assert not OUT.exists(), OUT
    OUT.write_text(json.dumps(out, indent=1))
    print(json.dumps({'lag': out['lag']['lag_months'], 'corr': round(out['lag']['corr_by_lag'][out['lag']['lag_months']], 3),
                      'lag_nv': out['lag']['lag_without_volcanic_descriptive'],
                      'models': {k: {x: round(v[x], 3) for x in ('fit_rmse', 'r2', 'loyo_rmse', 'loeo_rmse')} for k, v in out['regression'].items()}},
                     indent=1))


if __name__ == '__main__':
    main()
