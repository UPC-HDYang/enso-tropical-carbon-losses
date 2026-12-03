#!/usr/bin/env python3
"""ADDENDUM_8 B: two-year global ocean-sink anomalies of the strong El Ninos from several sources (read-only).

Sources: GCB2025 'Ocean Sink' sheet (GCB, ocean-model mean, fCO2-product average, single models and products); SeaFlux v2021.04 (mean of
6 products x 5 wind sets, file 1990-2019); CAMS surface/satellite (flux_apos_ocean), CT2026 (ocn_flux_opt), Jena r57 v2025
(co2flux_ocean), OCO-2 v10 MIP ensemble mean (ocean, 2015-2020). Global annual totals, PgC/yr, positive = ocean uptake; complete years in
1980-2024. Anomaly as ADDENDUM_1 B: minus a linear trend fitted on the neutral years (r1r2_global.json) inside the coverage (>= 5), two-year
sums for the events; MIP: (2015 + 2016) - 2 x mean(2017, 2018, 2020). Output analysis/r1_ocean_sources.json.
Usage: python3 -B r1_ocean_sources.py
"""

from pathlib import Path
import os
RELEASE_ROOT = Path(__file__).resolve().parents[1]
RELEASE_MODEL_ROOT = Path(os.environ.get("GCB2D_ROOT", RELEASE_ROOT / "external" / "gcb2d"))

import ctypes as ct
import datetime as dt
import json
import os
import shutil
import sys
import tarfile
import tempfile
import zipfile
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import enso_io as io  # noqa: E402
import r1_regional_products as rp  # noqa: E402
import split_lib as sl  # noqa: E402
import ncreader  # noqa: E402
from ncreader import NC  # noqa: E402

OUT = io.ROOT/'analysis/r1_ocean_sources.json'
ADD8_SHA = 'f0a97088c2f325bf35b4be8722cb9c7718eada41fe4b8108c7a019bb2750246f'
SEAFLUX = Path(str(RELEASE_MODEL_ROOT / 'data/priors/ocean_seaflux'))
EVENTS = [1982, 1987, 1991, 1997, 2009, 2015, 2023]
Y0, Y1 = 1980, 2024


def annual(months, monthly):
    out = {}
    for y in sorted({y for y, m in months}):
        idx = [i for i, (yy, m) in enumerate(months) if yy == y]
        if len(idx) == 12 and Y0 <= y <= Y1:
            out[y] = float(np.sum(monthly[idx]))
    return out


def as_sink(series, documented_upward=None):
    """Positive = ocean uptake. Upward-positive files are negated; undocumented files take the sign of the long-term mean."""
    mean = np.mean(list(series.values()))
    flip = documented_upward if documented_upward is not None else mean < 0
    out = {y: (-v if flip else v) for y, v in series.items()}
    assert np.mean(list(out.values())) > 0, 'ocean sink not positive after sign handling'
    return out, bool(flip)


def gcb_sheet():
    rows = io.xlsx_sheet(io.path('gcb2025', 'Global_Carbon_Budget_2025_v1.0.xlsx'), 'Ocean Sink')
    hdr = next(r for r in rows if r and r[0] == 'year')
    data = [r for r in rows if r and isinstance(r[0], float)]
    col = lambda name: {int(r[0]): float(r[hdr.index(name)]) for r in data  # noqa: E731
                        if hdr.index(name) < len(r) and isinstance(r[hdr.index(name)], float) and Y0 <= r[0] <= Y1}
    i_m0, i_m1 = hdr.index('GCB unadjusted')+1, hdr.index('Multi-model mean')
    i_p0, i_p1 = hdr.index('Model Spread (sd)')+1, hdr.index('Average fCO2-products')
    models = [h for h in hdr[i_m0:i_m1] if isinstance(h, str)]
    products = [h for h in hdr[i_p0:i_p1] if isinstance(h, str)]
    return {'GCB': col('GCB'), 'model_mean': col('Multi-model mean'), 'fco2_product_mean': col('Average fCO2-products')}, \
        {m: col(m) for m in models}, {p: col(p) for p in products}


def strings(f, name):
    n = f.shape(name)[0]
    arr = (ct.c_char_p*n)()
    if ncreader._lib.nc_get_var_string(f.id, f._vid(name), arr):
        return ['%s_%d' % (name, i) for i in range(n)]
    out = [arr[i].decode() for i in range(n)]
    ncreader._lib.nc_free_string(ct.c_size_t(n), arr)
    return out


def seaflux():
    p, a = SEAFLUX/'SeaFlux_v2021.04_fgco2_all_winds_products.nc', SEAFLUX/'SeaFlux_v2021.04_area_ocean.nc'
    for q in (p, a):
        io.USED[str(q)] = io.sha(q)
    with NC(a) as f:
        area, alat = np.nan_to_num(f.read('area_ocean')), f.read('lat')
    with NC(p) as f:
        t, lat = f.read('time'), f.read('lat')
        assert np.allclose(lat, alat)
        npr, nw, nt = f.shape('fgco2')[:3]
        names, winds = strings(f, 'product'), strings(f, 'wind')
        tot = np.zeros((npr, nw, nt))
        for i in range(npr):
            for j in range(nw):
                x = f.read('fgco2', start=(i, j, 0, 0, 0), count=(1, 1, nt, len(lat), area.shape[1]))[0, 0]
                tot[i, j] = np.nansum(x*area[None], axis=(1, 2))                       # mol/yr: fgco2 is mol m-2 yr-1 (see below)
    dates = [dt.datetime(1981, 12, 15)+dt.timedelta(days=float(v)) for v in t]
    months = [(d.year, d.month) for d in dates]
    # The file has no units attribute. SeaFlux (Fay et al. 2021) maps fluxes in mol m-2 yr-1; read as mol m-2 s-1 the global mean sink
    # came out as 6.4e7 PgC/yr (first run, kept as r1_ocean_sources.*.failed1), i.e. 3.16e7 (seconds per year) too large.
    yfrac = np.array([(dt.date(y+(m == 12), m % 12+1, 1)-dt.date(y, m, 1)).days/365.25 for y, m in months])
    pg = tot*yfrac*12.011e-15                                                          # PgC per month
    assert 0.5 < -pg.mean(axis=(0, 1)).sum()/(len(months)/12.) < 5., 'SeaFlux mean sink outside 0.5-5 PgC/yr'
    per_product = {names[i]: annual(months, pg[i].mean(axis=0)) for i in range(npr)}
    return annual(months, pg.mean(axis=(0, 1))), per_product, {'products': names, 'winds': winds,
                                                               'first_month': '%d-%02d' % months[0], 'last_month': '%d-%02d' % months[-1]}


def cams_ocean(obs, y0, y1):
    months, vals = [], []
    tmp = tempfile.mkdtemp(prefix='camso_', dir='/tmp')
    try:
        for y in range(y0, y1+1):
            with zipfile.ZipFile(io.path('cams_inversion', 'cams_co2_surface_flux_monthly_%s_latest_%d.zip' % (obs, y))) as zf:
                for n in sorted(x for x in zf.namelist() if x.endswith('.nc')):
                    q = zf.extract(n, tmp)
                    with NC(q) as f:
                        vals.append(float(np.nansum(f.read('flux_apos_ocean')*f.read('area'))*1e-12))     # PgC/month, upward
                    os.remove(q)
                    months.append((y, int(n[-5:-3])))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    return annual(months, np.array(vals))


def jena_ocean():
    with NC(rp.JENA) as f:
        t = f.read('mtime')
        flux = np.asarray(f.read('co2flux_ocean'), np.float32)                         # PgC/yr per cell, daily output
    io.USED[str(rp.JENA)] = io.sha(rp.JENA)
    dates = [dt.datetime(2000, 1, 1)+dt.timedelta(seconds=float(s)) for s in t]
    tot = flux.sum(axis=(1, 2), dtype=np.float64)
    dur = np.array([1./(366. if d.year % 4 == 0 and (d.year % 100 or d.year % 400 == 0) else 365.) for d in dates])
    months = sorted({(d.year, d.month) for d in dates})
    key = {ym: i for i, ym in enumerate(months)}
    mon = np.zeros(len(months))
    for d, v, w in zip(dates, tot, dur):
        mon[key[(d.year, d.month)]] += v*w
    return annual(months, mon)


def mip_ocean():
    tmp = tempfile.mkdtemp(prefix='mipo_', dir='/tmp')
    try:
        with tarfile.open(io.path('oco2_v10mip', 'OCO-2-v10MIP.gridded_fluxes.LNLGOGIS.tar.gz')) as tf:
            tf.extract('EnsMean_gridded_fluxes_LNLGOGIS.nc4', tmp)
        with NC(os.path.join(tmp, 'EnsMean_gridded_fluxes_LNLGOGIS.nc4')) as f:
            oc, sd = np.nan_to_num(f.read('ocean')), f.read('start_date')
            lat, lon = f.read('latitude'), f.read('longitude')
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    lat_, lon_, oc = rp.oriented(lat, lon, oc)
    area = sl.cell_area(np.clip(rp.edges_from_centers(lat_), -90, 90), rp.edges_from_centers(lon_))
    months = [(int(a), int(b)) for a, b, c in sd]
    days = np.array([(dt.date(y+(m == 12), m % 12+1, 1)-dt.date(y, m, 1)).days for y, m in months], float)
    return annual(months, (oc*area[None]).sum(axis=(1, 2))*1e-15*days/365.25)          # gC m-2 yr-1 -> PgC per month


def anomalies(series, neutral):
    nyrs = [y for y in sorted(series) if y in neutral]
    if len(nyrs) < 5:
        return None, len(nyrs)
    b = np.polyfit(nyrs, [series[y] for y in nyrs], 1)
    an = {y: v-np.polyval(b, y) for y, v in series.items()}
    return {str(y0): float(an[y0]+an[y0+1]) for y0 in EVENTS if y0 in an and y0+1 in an}, len(nyrs)


def main():
    io.check_docs()
    assert io.sha(io.DOCS/'ADDENDUM_8_R1_PROCESS_OCEAN_SPLIT_20261106.md') == ADD8_SHA
    assert not OUT.exists(), OUT
    g = json.loads((io.ROOT/'analysis/r1r2_global.json').read_text())
    neutral = set(g['neutral_years'])
    main_series, models, products = gcb_sheet()
    sf, sf_prod, sf_meta = seaflux()
    m, le, oe, ctf = sl.ct_flux1x1('CT2026.flux1x1-monthly.nc')
    raw = {'SeaFlux_v2021.04_mean': (sf, None), 'CAMS_surface': (cams_ocean('surface', 1979, 2025), True),
           'CAMS_satellite': (cams_ocean('satellite', 2015, 2025), True), 'CT2026': (annual(m, ctf['ocean'].sum(axis=(1, 2))), True),
           'Jena_r57_v2025': (jena_ocean(), None)}
    del ctf
    res = {'design_sha256': io.DESIGN_SHA, 'addendum8_sha256': ADD8_SHA, 'script_sha256': io.sha(Path(__file__).resolve()),
           'years': [Y0, Y1], 'events': EVENTS, 'seaflux_meta': sf_meta, 'sources': {}}
    for k, s in main_series.items():
        ev, n = anomalies(s, neutral)
        res['sources']['GCB2025_'+k] = {'two_year_anomaly_PgC': ev, 'n_neutral_years': n, 'years': [min(s), max(s)]}
    for k, (s, up) in raw.items():
        s2, flipped = as_sink(s, up)
        ev, n = anomalies(s2, neutral)
        res['sources'][k] = {'two_year_anomaly_PgC': ev, 'n_neutral_years': n, 'years': [min(s2), max(s2)], 'negated': flipped,
                             'mean_sink_PgC_yr': float(np.mean(list(s2.values())))}
    mo, flipped = as_sink(mip_ocean(), None)
    res['sources']['MIP_LNLGOGIS_EnsMean'] = {'two_year_anomaly_PgC': {'2015': mo[2015]+mo[2016]-2*np.mean([mo[2017], mo[2018], mo[2020]])},
                                              'definition': '(2015+2016) - 2 x mean(2017, 2018, 2020)', 'negated': flipped}
    counts = {}
    for label, group in (('gcb_models', models), ('gcb_fco2_products', products),
                         ('seaflux_products', {k: as_sink(v, None)[0] for k, v in sf_prod.items()})):
        evs = [anomalies(s, neutral)[0] for s in group.values() if len(s) > 10]
        counts[label] = {str(y0): {'n': sum(1 for e in evs if e and str(y0) in e),
                                   'n_uptake_up': sum(1 for e in evs if e and str(y0) in e and e[str(y0)] > 0)} for y0 in EVENTS}
    res['counts_positive_anomaly'] = counts
    ref = {y0: e['two_year_sum'] for y0, e in g['gcb_anomalies']['ocean sink']['events'].items()}
    res['check_GCB_vs_r1r2_global_max_abs'] = max(abs(res['sources']['GCB2025_GCB']['two_year_anomaly_PgC'][y0]-v) for y0, v in ref.items())
    res['inputs_sha256'] = io.USED
    OUT.write_text(json.dumps(res, indent=1, default=float))
    for k, v in res['sources'].items():
        print(k, {y: round(x, 2) for y, x in (v['two_year_anomaly_PgC'] or {}).items()}, v.get('negated', ''), v.get('years', ''))
    print('counts', json.dumps(counts))
    print('check vs r1r2', res['check_GCB_vs_r1r2_global_max_abs'])


if __name__ == '__main__':
    main()
