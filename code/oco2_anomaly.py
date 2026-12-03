#!/usr/bin/env python3
"""OCO-2 observation anomalies by mode over the tropical regions (RESEARCH_DESIGN_20261105.md 3.2; ADDENDUM_6), read-only.

Input processed/oco2_modes/oco2_modes_YYYY-MM.npz (code/oco2_modes.py). Cell enhancement = cell-mean XCO2 of the mode (>= 10 soundings)
minus the month's 4-degree latitude-row median of all good soundings. Regions: the 4 TransCom tropical land regions (cells with land
weight >= 0.5) for LN and LG; tropical Atlantic, Pacific and Indian Ocean (oco_ogbasin/basins.json) for OG. Region enhancement = mean of
the cell enhancements (equal weights; missing if < 3 cells). Anomaly = minus the calendar-month mean over ENSO-neutral months
(|ONI| < 0.5) of 2015-01..2025-12. Event windows 2015-07..2016-06, 2023-07..2024-06, 2026-07..2026-09; standard error
= SD(neutral-month anomalies) x sqrt((1+rho)/(1-rho)) / sqrt(n), rho = lag-1 autocorrelation of the 2015-2025 anomaly series;
detected if |mean| > 2 SE. Also the same-months (Jul-Sep) comparison of 2015, 2023 and 2026, and sign agreement with the R1 inversion
anomalies (analysis/r1_regional_products.json). Output analysis/oco2_anomaly.json. Usage: python3 -B oco2_anomaly.py
"""

from pathlib import Path
import os
RELEASE_ROOT = Path(__file__).resolve().parents[1]
RELEASE_MODEL_ROOT = Path(os.environ.get("GCB2D_ROOT", RELEASE_ROOT / "external" / "gcb2d"))

import json
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import enso_io as io  # noqa: E402

sys.path.insert(0, str(RELEASE_MODEL_ROOT / 'science_restart_20260929/main_line/holdout_201808'))
from ncreader import NC  # noqa: E402

OUT = io.ROOT/'analysis/oco2_anomaly.json'
ADD6_SHA = 'fcc94ce55b14ed07bfe4da0ec4a4016faf5e3d89900931ff7784cb7f7c3ee5bd'
MD = io.ROOT/'processed/oco2_modes'
ML = Path(str(RELEASE_MODEL_ROOT / 'science_restart_20260929/main_line'))
WEIGHTS = ML/'fullyear_2018/transcom_land_weights_4x5.nc'
BASINS = ML/'multiyear_2015_2020/oco_ogbasin/basins.json'
LAND = {'SA_tropical': 3, 'N_Africa': 5, 'S_Africa': 6, 'Trop_Asia': 9}
OCEAN = {'trop_Atlantic': 'atl', 'trop_Pacific': 'pac', 'trop_Indian': 'ind'}
WINDOWS = {'2015-16': ((2015, 7), (2016, 6)), '2023-24': ((2023, 7), (2024, 6)), '2026_Jul_Sep': ((2026, 7), (2026, 9))}


def months():
    out, y, m = [], 2014, 9
    while (y, m) <= (2026, 9):
        out.append((y, m))
        y, m = (y+1, 1) if m == 12 else (y, m+1)
    return out


def main():
    io.check_docs()
    assert io.sha(io.DOCS/'ADDENDUM_6_OCO2_OBS_ANOMALY_20261106.md') == ADD6_SHA
    assert not OUT.exists(), OUT
    with NC(WEIGHTS) as f:
        W = {k: np.asarray(f.read('R%02d' % i), float)[0] >= 0.5 for k, i in LAND.items()}
    b = json.loads(BASINS.read_text())
    io.USED[str(WEIGHTS)], io.USED[str(BASINS)] = io.sha(WEIGHTS), io.sha(BASINS)
    O = {}
    for k, code in OCEAN.items():
        msk = np.zeros(46*72, bool)
        for c, v in b['cell_to_basin'].items():
            if v == code:
                msk[int(c)] = True
        O[k] = msk.reshape(46, 72)
    regions = [(k, 'LN', W[k]) for k in LAND]+[(k, 'LG', W[k]) for k in LAND]+[(k, 'OG', O[k]) for k in OCEAN]
    ms = months()
    enh = {('%s|%s' % (r, md)): np.full(len(ms), np.nan) for r, md, _ in regions}
    files = {}
    for t, (y, m) in enumerate(ms):
        p = MD/('oco2_modes_%d-%02d.npz' % (y, m))
        if not p.exists():
            continue
        files[str(p)] = io.sha(p)
        d = np.load(p)
        s, n, med = d['sum'], d['count'], d['row_median']
        modes = list(d['modes'])
        for r, md, mask in regions:
            i = modes.index(md)
            ok = mask & (n[i] >= 10)
            if ok.sum() < 3:
                continue
            cell = s[i][ok]/n[i][ok]-np.broadcast_to(med[:, None], s[i].shape)[ok]
            enh['%s|%s' % (r, md)][t] = float(cell.mean())
    oni = io.oni()
    neutral = np.array([(2015, 1) <= ym <= (2025, 12) and abs(oni.get(ym, 9.)) < 0.5 for ym in ms])
    in_base = np.array([(2015, 1) <= ym <= (2025, 12) for ym in ms])
    res = {'design_sha256': io.DESIGN_SHA, 'addendum6_sha256': ADD6_SHA, 'script_sha256': io.sha(Path(__file__).resolve()),
           'n_months_with_file': len(files), 'n_neutral_months': int(neutral.sum()), 'series': {}, 'windows': {}}
    for key, e in enh.items():
        clim = np.array([np.nanmean(e[[t for t, ym in enumerate(ms) if neutral[t] and ym[1] == m]]) for m in range(1, 13)])
        a = e-clim[[ym[1]-1 for ym in ms]]
        base = a[in_base]
        ok = np.isfinite(base[:-1]) & np.isfinite(base[1:])
        rho = float(np.corrcoef(base[:-1][ok], base[1:][ok])[0, 1]) if ok.sum() > 10 else 0.
        sd = float(np.nanstd(a[neutral]))
        res['series'][key] = {'%d-%02d' % ym: (None if not np.isfinite(v) else float(v)) for ym, v in zip(ms, a)}
        res['windows'][key] = {'rho': rho, 'sd_neutral': sd}
        for w, (s0, s1) in WINDOWS.items():
            idx = [t for t, ym in enumerate(ms) if s0 <= ym <= s1 and np.isfinite(a[t])]
            if not idx:
                res['windows'][key][w] = None
                continue
            mean = float(np.mean(a[idx]))
            se = sd*np.sqrt((1+rho)/(1-rho))/np.sqrt(len(idx)) if rho < 1 else np.inf
            res['windows'][key][w] = {'mean_ppm': mean, 'se_ppm': float(se), 'n_months': len(idx), 'detected': bool(abs(mean) > 2*se)}
        jas = {}
        for y in (2015, 2023, 2026):
            idx = [t for t, ym in enumerate(ms) if ym[0] == y and 7 <= ym[1] <= 9 and np.isfinite(a[t])]
            jas[str(y)] = float(np.mean(a[idx])) if idx else None
        res['windows'][key]['Jul_Sep_same_months'] = jas
    prod = json.loads((io.ROOT/'analysis/r1_regional_products.json').read_text())
    io.USED[str(io.ROOT/'analysis/r1_regional_products.json')] = io.sha(io.ROOT/'analysis/r1_regional_products.json')
    agree = {}
    for w, y0 in (('2015-16', '2015'), ('2023-24', '2023')):
        agree[w] = {}
        for r in LAND:
            inv = {p: ev[y0]['event_Jul_y0_Jun_y1']['regions'][r] > 0 for p, ev in prod['products'].items()
                   if y0 in ev and 'event_Jul_y0_Jun_y1' in ev[y0]}
            obs = {md: (res['windows']['%s|%s' % (r, md)][w] or {}).get('mean_ppm') for md in ('LN', 'LG')}
            agree[w][r] = {'oco2_LN_LG_same_sign': None if None in obs.values() else bool(np.sign(obs['LN']) == np.sign(obs['LG'])),
                           'oco2_mean_ppm': obs, 'inversions_source': inv}
    res['sign_agreement'] = agree
    res['inputs_sha256'] = dict(io.USED, **files)
    OUT.write_text(json.dumps(res, indent=1))
    for key in enh:
        wv = res['windows'][key]
        print(key.ljust(20), ' | '.join('%s %s' % (w, ('%+.2f±%.2f%s' % (wv[w]['mean_ppm'], wv[w]['se_ppm'], '*' if wv[w]['detected'] else '')) if wv[w] else 'n/a')
                                       for w in WINDOWS), '| JAS', {y: (None if v is None else round(v, 2)) for y, v in wv['Jul_Sep_same_months'].items()})


if __name__ == '__main__':
    main()
