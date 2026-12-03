#!/usr/bin/env python3
"""ADDENDUM_9: IMERG check of the 2026 Equatorial-Asia drought (read-only; run after all yearly IMERG tars are on analysis server).

IMERG V07 Late daily, EQAS box subset (data/raw/imerg_late_v07_eqas/imerg_late_v07_eqas_YYYY.tar, 2001-2026): EQAS weight = 1 where the
0.25-deg GFED cell containing the 0.1-deg cell centre is basis region 13, x cos(lat); daily area mean over valid cells; monthly mean if
>= 25 valid days. Anomalies vs the 2001-2020 calendar-month means for IMERG, ERA5 and GPCP (same EQAS weights as r3_fire_peat_era5.py).
Check 1: 2026-01..06 anomalies, mean absolute ERA5-IMERG and GPCP-IMERG differences, six-month sums; 2001-2025 monthly-anomaly
correlations. Check 2: IMERG Jul-Sep (92 d) and Jul-Oct (123 d) deficits vs 2001-2020, 2026 rank; ERA5 Jul-Sep deficit on the same base.
Supplement: fire (analysis/r3_fire_peat.json) / IMERG deficit, pre 2006, 2015 vs post 2019, 2023, 2026. Output analysis/r3_imerg_check.json.
Usage: python3 -B r3_imerg_check.py
"""
import datetime as dt
import hashlib
import io as _io
import json
import sys
import tarfile
import tempfile
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import enso_io as io  # noqa: E402
import r3_fire_peat_era5 as r  # noqa: E402

OUT = io.ROOT/'analysis/r3_imerg_check.json'
ADD9_SHA = 'cae06f7733b92a67e2e0998ea0f9e657a36f0f5fdd507faf4ae6cba656fb248c'
YEARS = range(2001, 2027)
PRE, POST = ('2006', '2015'), ('2019', '2023', '2026')


def eqas_weights(lat, lon, mask):
    i = np.floor((lat+90.)/0.25).astype(int)
    j = np.floor((lon+180.)/0.25).astype(int)
    return (mask[np.ix_(i, j)]*np.cos(np.radians(lat))[:, None]).T            # (lon, lat) as the IMERG arrays


def imerg_daily(mask):
    daily, w = {}, None
    tmp = Path(tempfile.mkdtemp(prefix='imerg_', dir='/tmp'))
    for y in YEARS:
        tar = io.path('imerg_late_v07_eqas', 'imerg_late_v07_eqas_%d.tar' % y)
        with tarfile.open(tar) as t:
            sums = dict(reversed(l.split()) for l in t.extractfile('%d/SHA256SUMS' % y).read().decode().splitlines())
            for m in t.getmembers():
                if not m.name.endswith('.eqas.nc4'):
                    continue
                b = t.extractfile(m).read()
                assert hashlib.sha256(b).hexdigest() == sums[Path(m.name).name], m.name
                p = tmp/'day.nc4'
                p.write_bytes(b)
                with r.NC(p) as f:
                    if w is None:
                        w = eqas_weights(f.read('lat'), f.read('lon'), mask)
                    pr = f.read('precipitation')[0]                                 # (lon, lat), mm/day, fill -> NaN
                ok = np.isfinite(pr) & (w > 0)
                d = Path(m.name).name[23:31]
                daily[dt.date(int(d[:4]), int(d[4:6]), int(d[6:]))] = float((pr[ok]*w[ok]).sum()/w[ok].sum())
        p.unlink(missing_ok=True)
    tmp.rmdir()
    return daily, float(w.sum())


def monthly(daily):
    out = {}
    for y in YEARS:
        for m in range(1, 13):
            v = [x for d, x in daily.items() if d.year == y and d.month == m]
            if len(v) >= 25:
                out[(y, m)] = float(np.mean(v))
    return out


def anomalies(s):
    clim = {m: np.mean([s[(y, m)] for y in range(2001, 2021) if (y, m) in s]) for m in range(1, 13)}
    return {k: v-clim[k[1]] for k, v in s.items()}, clim


def deficit(anom, months, days, years):
    """(base mean - year mean) of the window anomaly x days; anomalies are already relative to 2001-2020."""
    out = {}
    for y in years:
        v = [anom.get((y, m)) for m in months]
        if all(x is not None for x in v):
            out[str(y)] = -float(np.mean(v))*days
    return out


def main():
    io.check_docs()
    assert io.sha(io.DOCS/'ADDENDUM_9_IMERG_CHECK_20261106.md') == ADD9_SHA
    assert not OUT.exists(), OUT
    with r.NC(io.path('gfed5.1_ecosystem', 'GFED5.1_ecosystem_2015.nc')) as f:
        mask = f.read('basis_regions') == r.EQAS
        lat0, lon0 = f.read('lat'), f.read('lon')
    assert lat0[0] == -89.875 and lon0[0] == -179.875
    daily, wsum = imerg_daily(mask.astype(float))
    im = monthly(daily)
    e5, _ = r.era5_series(mask, lat0, lon0)
    gp, _ = r.gpcp_series(mask, lat0, lon0)
    ia, iclim = anomalies(im)
    ea, _ = anomalies({k: v for k, v in e5.items() if k[0] in YEARS})
    ga, _ = anomalies({k: v for k, v in gp.items() if k[0] in YEARS})
    jj = [(2026, m) for m in range(1, 7)]
    c1 = {'months': {'2026-%02d' % m: {'imerg': ia.get((2026, m)), 'era5': ea.get((2026, m)), 'gpcp': ga.get((2026, m))} for y, m in jj}}
    have = [k for k in jj if k in ia and k in ea and k in ga]
    c1['n_months'] = len(have)
    c1['mean_abs_era5_minus_imerg'] = float(np.mean([abs(ea[k]-ia[k]) for k in have]))
    c1['mean_abs_gpcp_minus_imerg'] = float(np.mean([abs(ga[k]-ia[k]) for k in have]))
    c1['sum_anom'] = {n: float(sum(s[k] for k in have)) for n, s in (('imerg', ia), ('era5', ea), ('gpcp', ga))}
    hist = [k for k in ia if k[0] <= 2025]
    c1['r_monthly_anom_2001_2025'] = {n: float(np.corrcoef([ia[k] for k in hist if k in s], [s[k] for k in hist if k in s])[0, 1])
                                      for n, s in (('imerg_vs_era5', ea), ('imerg_vs_gpcp', ga))}
    d_jas, d_jaso = deficit(ia, (7, 8, 9), 92., YEARS), deficit(ia, (7, 8, 9, 10), 123., YEARS)
    e_jas = deficit(ea, (7, 8, 9), 92., YEARS)
    rank = lambda d: 1+sum(v > d['2026'] for k, v in d.items() if k != '2026')  # noqa: E731
    c2 = {'imerg_jas_deficit_mm': d_jas, 'imerg_jaso_deficit_mm': d_jaso, 'era5_jas_deficit_mm_base2001_2020': e_jas,
          'rank_2026_of': {'imerg_jas': [rank(d_jas), len(d_jas)], 'imerg_jaso': [rank(d_jaso), len(d_jaso)], 'era5_jas': [rank(e_jas), len(e_jas)]}}
    yr = json.loads((io.ROOT/'analysis/r3_fire_peat.json').read_text())['years']
    io.USED[str(io.ROOT/'analysis/r3_fire_peat.json')] = io.sha(io.ROOT/'analysis/r3_fire_peat.json')
    fire = {y: (v['total_TgC_grid'] if y == '2026' else v['total_TgC_table']) for y, v in yr.items()}
    sup = {}
    for tag, d in (('jas', d_jas), ('jaso', d_jaso)):
        norm = {y: fire[y]/d[y] for y in PRE+POST if y in d and d[y] > 0}
        a, b = [norm[y] for y in PRE if y in norm], [norm[y] for y in POST if y in norm]
        sup[tag] = {'normalised_TgC_per_mm': norm, 'pre_mean': float(np.mean(a)) if a else None, 'post_mean': float(np.mean(b)) if b else None,
                    'upper_bound_effect': float(1-np.mean(b)/np.mean(a)) if a and b else None}
    miss = sorted(set(dt.date(2001, 1, 1)+dt.timedelta(days=i) for i in range((dt.date(2026, 10, 31)-dt.date(2001, 1, 1)).days+1))-set(daily))
    res = {'design_sha256': io.DESIGN_SHA, 'addendum9_sha256': ADD9_SHA, 'script_sha256': io.sha(Path(__file__).resolve()),
           'label': 'check / supplement (ADDENDUM_9); addendum-4 GPCP Jul-Oct stays primary', 'imerg_weight_sum': wsum,
           'n_days': len(daily), 'missing_days': [d.isoformat() for d in miss], 'n_months_valid': len(im),
           'imerg_clim_mm_per_day_2001_2020': {str(m): float(v) for m, v in iclim.items()},
           'check1_jan_jun_2026': c1, 'check2_drought_2026': c2, 'supplement_normalisation': sup, 'inputs_sha256': io.USED}
    OUT.write_text(json.dumps(res, indent=1, default=float))
    print(json.dumps({k: res[k] for k in ('n_days', 'n_months_valid', 'check1_jan_jun_2026')}, indent=1, default=lambda v: round(float(v), 3)))
    print({k: round(v, 1) for k, v in d_jas.items() if k in PRE+POST}, c2['rank_2026_of'])
    print(json.dumps(sup, indent=1, default=lambda v: round(float(v), 3)))


if __name__ == '__main__':
    main()
