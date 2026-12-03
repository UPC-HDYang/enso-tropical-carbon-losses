#!/usr/bin/env python3
"""M3 and the model selection of R2 (RESEARCH_DESIGN_20261105.md 3.3; ADDENDUM_1 E; ADDENDUM_2 B, C), read-only.

T = ERA5 monthly 2 m temperature anomaly (1991-2020 calendar-month climatology) averaged with cos(latitude) weights over ERA5 grid points
within 24S-24N whose land fraction (mean of the 4 touching cells of gcb2d/data/aux/land_sea_mask_0.5deg.nc) is >= 0.5. M3: CGR = b0 +
b1 E + b2 N + b3 T with N and T averaged over the same 12-month window lagged by L (analysis/r1r2_global.json); same years and cross
validation as M1/M2 (functions of r1r2_global.py). Selection: smallest leave-one-event-out RMSE among M1-M3; within 0.02 ppm/yr the
model with fewer predictors. Output analysis/r2_model_selection.json (with the monthly T series). Usage: python3 -B r2_m3_select.py
"""

from pathlib import Path
import os
RELEASE_ROOT = Path(__file__).resolve().parents[1]
RELEASE_MODEL_ROOT = Path(os.environ.get("GCB2D_ROOT", RELEASE_ROOT / "external" / "gcb2d"))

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

OUT = io.ROOT/'analysis/r2_model_selection.json'
MASK = Path(str(RELEASE_MODEL_ROOT / 'data/aux/land_sea_mask_0.5deg.nc'))
NPRED = {'M1_nino34_ersst': 1, 'M2_roni': 1, 'M3_nino34_plus_tropical_land_t2m': 2}


def land_fraction_at_nodes(lat, lon):
    with NC(MASK) as f:
        lf = np.asarray(f.read('land_fraction'), float)
        mlat, mlon = np.asarray(f.read('lat'), float), np.asarray(f.read('lon'), float)
    io.USED[str(MASK)] = io.sha(MASK)
    assert mlat[0] < mlat[-1] and mlon[0] < mlon[-1] and abs(mlat[1]-mlat[0]-0.5) < 1e-9
    out = np.full((len(lat), len(lon)), np.nan)
    lon180 = np.where(lon >= 180., lon-360., lon)
    for i, la in enumerate(lat):
        if abs(la) > 30:
            continue
        rows = [int(np.argmin(abs(mlat-(la-0.25)))), int(np.argmin(abs(mlat-(la+0.25))))]
        for j, lo in enumerate(lon180):
            cols = [int(np.argmin(abs(mlon-((lo+d+180.) % 360.-180.)))) for d in (-0.25, 0.25)]
            out[i, j] = lf[np.ix_(rows, cols)].mean()
    return out


def tropical_land_t2m():
    series = {}
    sel = w = None
    for name in ('era5_monthly_2m_temperature_1979-2025_0.5deg.nc', 'era5_monthly_2m_temperature_2026-01-09_0.5deg.nc'):
        with NC(io.path('era5_monthly', name)) as f:
            t2m = np.asarray(f.read('t2m'), float)
            vt = np.asarray(f.read('valid_time'), float)
            lat, lon = np.asarray(f.read('latitude'), float), np.asarray(f.read('longitude'), float)
        if sel is None:
            lf = land_fraction_at_nodes(lat, lon)
            sel = (np.abs(lat)[:, None] <= 24.) & (lf >= 0.5)
            w = np.cos(np.radians(lat))[:, None]*np.ones(len(lon))[None]
            w = np.where(sel, w, 0.)
            n_points = int(sel.sum())
        for k, s in enumerate(vt):
            d = dt.datetime(1970, 1, 1)+dt.timedelta(seconds=s)
            series[(d.year, d.month)] = float((t2m[k]*w).sum()/w.sum())
    clim = {m: np.mean([v for (y, mm), v in series.items() if mm == m and 1991 <= y <= 2020]) for m in range(1, 13)}
    return {k: v-clim[k[1]] for k, v in sorted(series.items())}, n_points


def main():
    io.check_docs()
    assert not OUT.exists(), OUT
    prev = json.loads((io.ROOT/'analysis/r1r2_global.json').read_text())
    io.USED[str(io.ROOT/'analysis/r1r2_global.json')] = io.sha(io.ROOT/'analysis/r1r2_global.json')
    L = prev['lag']['lag_months']
    T, npts = tropical_land_t2m()
    gcb = io.gcb2025_global()
    cgr = io.noaa_growth()
    tot = {int(k): v for k, v in prev['total_emissions_PgC'].items()}
    n34 = io.nino34_ersst()
    years = [y for y in range(1980, 2026) if y not in rg.VOLCANIC]
    rows = [(y, tot[y]/io.PGC_PER_PPM, rg.window_mean(n34, y, L), rg.window_mean(T, y, L), cgr[y]) for y in years]
    rows = [r for r in rows if r[2] is not None and r[3] is not None]
    yr = np.array([r[0] for r in rows])
    X = np.array([[r[1], r[2], r[3]] for r in rows])
    Y = np.array([r[4] for r in rows])
    b, fit = rg.fit_predict(X, Y, X)
    loyo = np.array([rg.fit_predict(np.delete(X, i, 0), np.delete(Y, i), X[i:i+1])[1][0] for i in range(len(Y))])
    held, errs = {}, []
    for y0 in rg.EVENTS:
        idx = [i for i, y in enumerate(yr) if y in (y0, y0+1)]
        if len(idx) < 2:
            continue
        keep = np.setdiff1d(np.arange(len(Y)), idx)
        _, p = rg.fit_predict(X[keep], Y[keep], X[idx])
        held[str(y0)] = {int(yr[i]): {'observed': float(Y[i]), 'predicted': float(pi)} for i, pi in zip(idx, p)}
        errs += list(p-Y[idx])
    m3 = {'coef_intercept_E_N_T': b.tolist(), 'n_years': len(Y), 'fit_rmse': float(np.sqrt(np.mean((fit-Y)**2))),
          'r2': float(1-np.var(fit-Y)/np.var(Y)), 'loyo_rmse': float(np.sqrt(np.mean((loyo-Y)**2))),
          'loeo_rmse': float(np.sqrt(np.mean(np.square(errs)))), 'loeo_heldout': held,
          'T_by_year': {int(r[0]): r[3] for r in rows}, 'n_era5_points': npts}
    models = {k: {'loeo_rmse': v['loeo_rmse'], 'loyo_rmse': v['loyo_rmse'], 'r2': v['r2']} for k, v in prev['regression'].items()}
    models['M3_nino34_plus_tropical_land_t2m'] = {'loeo_rmse': m3['loeo_rmse'], 'loyo_rmse': m3['loyo_rmse'], 'r2': m3['r2']}
    best = min(models, key=lambda k: models[k]['loeo_rmse'])
    close = [k for k in models if models[k]['loeo_rmse']-models[best]['loeo_rmse'] < 0.02]
    chosen = min(close, key=lambda k: (NPRED[k], models[k]['loeo_rmse']))
    out = {'design_sha256': io.DESIGN_SHA, 'addendum1_sha256': io.ADD1_SHA, 'addendum2_sha256': io.ADD2_SHA,
           'script_sha256': io.sha(Path(__file__).resolve()), 'lag_months': L, 'M3': m3, 'models': models,
           'best_loeo': best, 'within_0.02': close, 'selected': chosen,
           'T_monthly_anomaly_K': {'%d-%02d' % k: v for k, v in T.items()}, 'inputs_sha256': io.USED}
    OUT.write_text(json.dumps(out, indent=1))
    print(json.dumps({'models': {k: {x: round(v[x], 3) for x in v} for k, v in models.items()}, 'selected': chosen,
                      'M3_coef': [round(c, 3) for c in m3['coef_intercept_E_N_T']], 'n_points': npts,
                      'T_2026': {k: round(v, 2) for k, v in out['T_monthly_anomaly_K'].items() if k.startswith('2026')}}, indent=1))


if __name__ == '__main__':
    main()
