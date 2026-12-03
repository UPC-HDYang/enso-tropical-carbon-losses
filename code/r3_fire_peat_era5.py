#!/usr/bin/env python3
"""R3 supplement: ERA5 Jul-Sep drought normalisation of Equatorial-Asia fire (ADDENDUM_7), read-only.

User-requested supplement after the addendum-4 results (GPCP v2.3 only reaches 2026-06). ERA5 monthly-mean tp (m/day -> mm/day, 0.5 deg;
the CDS files are zips, extracted once to processed/era5_unzip/ and checked here against the zip members). EQAS weight = share of the
0.25-deg GFED cells (basis region 13) within the 0.5-deg box around each node x cos(lat). Deficit = (1991-2020 Jul-Sep mean - Jul-Sep
mean) x 92 days (positive = drier). Fire totals from analysis/r3_fire_peat.json (2026 = 1 Jan - 3 Nov lower bound). Policy comparison
with and without 2026; consistency vs GPCP Jul-Sep and Jul-Oct deficits 1991-2025 (GPCP weights rebuilt and checked against
r3_fire_peat.json). Output analysis/r3_fire_peat_era5.json. Usage: python3 -B r3_fire_peat_era5.py
"""

from pathlib import Path
import os
RELEASE_ROOT = Path(__file__).resolve().parents[1]
RELEASE_MODEL_ROOT = Path(os.environ.get("GCB2D_ROOT", RELEASE_ROOT / "external" / "gcb2d"))

import datetime as dt
import hashlib
import json
import sys
import zipfile
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import enso_io as io  # noqa: E402

sys.path.insert(0, str(RELEASE_MODEL_ROOT / 'science_restart_20260929/main_line/holdout_201808'))
from ncreader import NC  # noqa: E402

OUT = io.ROOT/'analysis/r3_fire_peat_era5.json'
R3 = io.ROOT/'analysis/r3_fire_peat.json'
ADD4_SHA = '34694f9418c46c081b2922beeb51a33f588e24078bcd4cf65c6953cc47b0da5d'
ADD7_SHA = '683639320f769c6016a5123e3258c703c60b8559e75480b15c53603c0463f803'
EQAS = 13
PRE, POST = (1997, 2006, 2015), (2019, 2023, 2026)
ERA5 = {'era5_monthly_2m_dewpoint_temperature+total_precipitation_1991-2025_0.5deg.nc': set(range(1991, 2026)),
        'era5_monthly_6vars_2026-01-09_0.5deg.nc': {2026}}
MEMBER = 'data_stream-moda_stepType-avgad.nc'


def member(name):
    """Extracted accumulated-variable file of a CDS zip, checked against the zip member (the zip itself against the manifest)."""
    raw = io.path('era5_monthly', name)
    p = io.ROOT/'processed/era5_unzip'/Path(name).stem/MEMBER
    h = hashlib.sha256()
    with zipfile.ZipFile(raw) as z, z.open(MEMBER) as f:
        for b in iter(lambda: f.read(8 << 20), b''):
            h.update(b)
    assert io.sha(p) == h.hexdigest(), p
    io.USED[str(p)] = h.hexdigest()
    return p


def weights(lat, lon, mask, lat0, lon0, half):
    """EQAS share of the 0.25-deg cells within +-half deg of each node (as in r3_fire_peat.py) x cos(lat)."""
    lon0p = np.where(lon0 < 0, lon0+360., lon0)
    rr, cc = np.where(mask)
    la_lo, la_hi = lat0[rr].min()-half, lat0[rr].max()+half
    frac = np.zeros((len(lat), len(lon)))
    for i, la in enumerate(lat):
        if not la_lo <= la <= la_hi:
            continue
        rows = np.abs(lat0-la) < half
        for j, lo in enumerate(lon):
            cols = np.abs(((lon0p-lo+180.) % 360.)-180.) < half
            sub = mask[np.ix_(rows, cols)]
            frac[i, j] = sub.mean() if sub.size else 0.
    return frac*np.cos(np.radians(lat))[:, None]


def era5_series(mask, lat0, lon0):
    series, wsum = {}, None
    for name, years in ERA5.items():
        p = member(name)
        with NC(p) as f:
            lat, lon = f.read('latitude'), f.read('longitude')
            assert f.attr('units', 'valid_time') == 'seconds since 1970-01-01'
            t = [dt.datetime(1970, 1, 1)+dt.timedelta(seconds=float(v)) for v in f.read('valid_time')]
            assert f.attr('units', 'tp') == 'm'
            w = weights(lat, lon, mask, lat0, lon0, 0.25)
            ii, jj = np.where(w > 0)
            i0, i1, j0, j1 = ii.min(), ii.max(), jj.min(), jj.max()
            tp = f.read('tp', start=(0, i0, j0), count=(len(t), i1-i0+1, j1-j0+1))*1000.     # mm/day
        ws = w[i0:i1+1, j0:j1+1]
        assert not np.isnan(tp[:, ws > 0]).any()
        assert {m.year for m in t} == years and len(t) == len(set((m.year, m.month) for m in t))
        wsum = float(w.sum()) if wsum is None else wsum
        assert abs(w.sum()-wsum) < 1e-9*wsum, 'ERA5 grids differ'
        for n, m in enumerate(t):
            series[(m.year, m.month)] = float((tp[n]*ws).sum()/ws.sum())
    return series, wsum


def gpcp_series(mask, lat0, lon0):
    with NC(io.path('gpcp_v23', 'precip.mon.mean.nc')) as f:
        pr = f.read('precip')
        glat, glon = f.read('lat'), f.read('lon')
        tt = f.read('time')
        tunits = f.attr('units', 'time')
    base = dt.datetime.strptime(tunits.split('since')[1].strip().split()[0], '%Y-%m-%d')
    months = [(base+dt.timedelta(days=v)) for v in tt] if 'day' in tunits else [(base+dt.timedelta(hours=v)) for v in tt]
    w = weights(glat, glon, mask, lat0, lon0, 1.25)
    return {(m.year, m.month): float(np.nansum(pr[n]*w)/w.sum()) for n, m in enumerate(months)}, float(w.sum())


def window_deficit(series, months, days, years):
    """(1991-2020 mean - year mean) of the window x days, mm (positive = drier); years with a missing month are left out."""
    def mean(y):
        v = [series.get((y, m)) for m in months]
        return None if any(x is None for x in v) else float(np.mean(v))
    clim = float(np.mean([mean(y) for y in range(1991, 2021)]))
    return clim, {y: (clim-mean(y))*days for y in years if mean(y) is not None}


def policy(norm, pre, post):
    a, b = [norm[y] for y in pre if y in norm], [norm[y] for y in post if y in norm]
    return {'years_pre': [y for y in pre if y in norm], 'years_post': [y for y in post if y in norm],
            'pre_mean': float(np.mean(a)) if a else None, 'post_mean': float(np.mean(b)) if b else None,
            'upper_bound_effect': float(1-np.mean(b)/np.mean(a)) if a and b else None}


def main():
    io.check_docs()
    assert io.sha(io.DOCS/'ADDENDUM_4_R3_FIRE_PEAT_20261106.md') == ADD4_SHA
    assert io.sha(io.DOCS/'ADDENDUM_7_R3_ERA5_JAS_20261106.md') == ADD7_SHA
    assert not OUT.exists(), OUT
    r3 = json.loads(R3.read_text())
    with NC(io.path('gfed5.1_ecosystem', 'GFED5.1_ecosystem_2015.nc')) as f:
        mask = f.read('basis_regions') == EQAS
        lat0, lon0 = f.read('lat'), f.read('lon')
    assert int(mask.sum()) == r3['eqas_cells_0.25deg']
    era5, era5_w = era5_series(mask, lat0, lon0)
    gpcp, gpcp_w = gpcp_series(mask, lat0, lon0)
    assert abs(gpcp_w/r3['gpcp']['eqas_weight_sum']-1) < 1e-9, 'GPCP weights differ from r3_fire_peat.py'
    yrs = range(1991, 2027)
    e_clim, e_def = window_deficit(era5, (7, 8, 9), 92., yrs)
    g_clim, g_def = window_deficit(gpcp, (7, 8, 9), 92., yrs)
    g4_clim, g4_def = window_deficit(gpcp, (7, 8, 9, 10), 123., range(1979, 2027))
    for y, v in r3['gpcp']['jaso_deficit_mm'].items():
        assert abs(g4_def[int(y)]-v) < 1e-6, ('GPCP Jul-Oct deficit differs from r3_fire_peat.json', y)
    unit_ratio = e_clim/g_clim
    assert 0.5 < unit_ratio < 2., unit_ratio
    both = [y for y in range(1991, 2026) if y in e_def and y in g_def]
    r_jas = float(np.corrcoef([e_def[y] for y in both], [g_def[y] for y in both])[0, 1])
    r_jaso = float(np.corrcoef([e_def[y] for y in both], [g4_def[y] for y in both])[0, 1])
    yr = r3['years']
    fire = {int(y): (v['total_TgC_grid'] if int(y) == 2026 else v['total_TgC_table']) for y, v in yr.items()}
    norm = {y: fire[y]/e_def[y] for y in PRE+POST if y in e_def and e_def[y] > 0}
    res = {'design_sha256': io.DESIGN_SHA, 'addendum4_sha256': ADD4_SHA, 'addendum7_sha256': ADD7_SHA,
           'script_sha256': io.sha(Path(__file__).resolve()), 'r3_fire_peat_json_sha256': io.sha(R3),
           'label': 'supplement (user-requested 2026-11-06 after the addendum-4 results); addendum-4 GPCP Jul-Oct stays primary',
           'era5': {'eqas_weight_sum': era5_w, 'jas_clim_mm_per_day_1991_2020': e_clim, 'jas_deficit_mm': e_def,
                    'last_month': '%d-%02d' % max(era5), 'note_2026': 'ERA5T (preliminary) months'},
           'gpcp_check': {'jas_clim_mm_per_day_1991_2020': g_clim, 'jas_deficit_mm': g_def, 'jaso_deficit_mm': g4_def,
                          'era5_over_gpcp_jas_clim': unit_ratio, 'n_years': len(both),
                          'r_era5_jas_vs_gpcp_jas_1991_2025': r_jas, 'r_era5_jas_vs_gpcp_jaso_1991_2025': r_jaso},
           'fire_TgC': fire, 'normalised_TgC_per_mm': norm,
           'policy_with_2026': policy(norm, PRE, POST), 'policy_without_2026': policy(norm, PRE, POST[:2]),
           'addendum4_gpcp_jaso_policy': r3['policy_comparison']}
    res['inputs_sha256'] = io.USED
    OUT.write_text(json.dumps(res, indent=1, default=float))
    print('unit ratio %.3f, r(JAS) %.3f, r(JASO) %.3f, n %d' % (unit_ratio, r_jas, r_jaso, len(both)))
    for y in PRE+POST:
        print(y, 'fire %.1f' % fire[y], 'ERA5 JAS def %.1f' % e_def[y], 'GPCP JAS def %s' % (round(g_def[y], 1) if y in g_def else None),
              'norm %s' % (round(norm[y], 3) if y in norm else None))
    print(json.dumps({k: res[k] for k in ('policy_with_2026', 'policy_without_2026', 'addendum4_gpcp_jaso_policy')}, indent=1, default=float))


if __name__ == '__main__':
    main()
