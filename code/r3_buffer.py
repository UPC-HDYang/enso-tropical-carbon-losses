#!/usr/bin/env python3
"""R3 step 2: correlated El Nino losses and their size against the land sink and offset buffer rates (ADDENDUM_5), read-only.

A. Per product and event (2015-16, 2023-24), number of the 4 tropical land regions with a source anomaly in the event window
   (analysis/r1_regional_products.json); GFED5.1 table: number of the 7 tropical basis regions whose fire carbon exceeds 1.5x their
   2001-2025 ENSO-neutral-year mean in 1997, 2015, 2023 and 2026 (to 28 Sep, lower bound).
B. Two-year residual land anomaly (GCB2025: emissions - growth - ocean; analysis/r1r2_global.json) of each strong event in years of the
   2015-2024 mean residual land sink; the same for the 2027 forecast El Nino term (analysis/r2_forecast_2027.json).
C. k strong El Ninos per 30-year crediting period (ONI peak >= 1.5 frequency 1980-2026, plus k = 1..5) x mean loss in sink-years / 30,
   against the ~2 % average natural-risk buffer of Verra REDD+ projects (Anderegg et al. 2025). Global-sink analogy, upper bound.
Output analysis/r3_buffer.json. Usage: python3 -B r3_buffer.py
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import enso_io as io  # noqa: E402

OUT = io.ROOT/'analysis/r3_buffer.json'
ADD5_SHA = '1b189e53b8652156cde29988be8c23ef46bcdbde013806001eb7a13a376704ce'
TROP_REG = ['SA_tropical', 'N_Africa', 'S_Africa', 'Trop_Asia']
TROP_GFED = ['CEAM', 'NHSA', 'SHSA', 'NHAF', 'SHAF', 'SEAS', 'EQAS']
EVENTS3 = (1997, 2015, 2023)
BUFFER = 0.02


def main():
    io.check_docs()
    assert io.sha(io.DOCS/'ADDENDUM_5_R3_BUFFER_20261106.md') == ADD5_SHA
    assert not OUT.exists(), OUT
    A = io.ROOT/'analysis'
    prod = json.loads((A/'r1_regional_products.json').read_text())
    glob = json.loads((A/'r1r2_global.json').read_text())
    fc = json.loads((A/'r2_forecast_2027.json').read_text())
    for p in ('r1_regional_products.json', 'r1r2_global.json', 'r2_forecast_2027.json'):
        io.USED[str(A/p)] = io.sha(A/p)
    res = {'design_sha256': io.DESIGN_SHA, 'addendum5_sha256': ADD5_SHA, 'script_sha256': io.sha(Path(__file__).resolve())}
    # A1 inversions
    co = {}
    for y0 in ('2015', '2023'):
        co[y0] = {}
        for name, ev in prod['products'].items():
            if y0 in ev and 'event_Jul_y0_Jun_y1' in ev[y0]:
                r = ev[y0]['event_Jul_y0_Jun_y1']['regions']
                co[y0][name] = {'n_source_of_4': sum(1 for k in TROP_REG if r[k] > 0), 'values': {k: r[k] for k in TROP_REG}}
    res['A_inversions_tropical_regions_with_source'] = co
    # A2 GFED
    t = open(io.path('gfed5_tables', 'GFED5.1_C.txt')).read().splitlines()
    i = next(k for k, l in enumerate(t) if l.startswith('Year'))
    hdr = t[i].split()
    tab = {}
    for l in t[i+1:]:
        f = l.split()
        if not f or not f[0].isdigit():
            break
        tab[int(f[0])] = dict(zip(hdr[1:], map(float, f[1:])))
    aoni = {int(k): v for k, v in glob['annual_oni'].items()}
    neutral = [y for y in range(2001, 2026) if abs(aoni[y]) < 0.5]
    base = {r: float(np.mean([tab[y][r] for y in neutral])) for r in TROP_GFED}
    fire = {}
    for y in EVENTS3+(2026,):
        ratio = {r: tab[y][r]/base[r] for r in TROP_GFED}
        fire[str(y)] = {'ratio_to_neutral_mean': ratio, 'n_regions_above_1.5x': sum(1 for v in ratio.values() if v > 1.5),
                        'partial_year': y == 2026}
    res['A_gfed_tropical_regions_above_1.5x'] = {'neutral_years': neutral, 'neutral_mean_TgC': base, 'years': fire}
    # B
    ga = glob['gcb_anomalies']
    g = io.gcb2025_global()
    resid = {y: g['fossil emissions excluding carbonation'][y]-g['cement carbonation sink'][y]+g['land-use change emissions'][y]
             - g['atmospheric growth'][y]-g['ocean sink'][y] for y in range(2015, 2025)}
    sink = float(np.mean(list(resid.values())))
    loss = {}
    for y0 in EVENTS3:
        e = {v: ga[v]['events'][str(y0)]['two_year_sum'] for v in ('fossil emissions excluding carbonation', 'cement carbonation sink',
                                                                      'land-use change emissions', 'atmospheric growth', 'ocean sink')}
        land = e['fossil emissions excluding carbonation']-e['cement carbonation sink']+e['land-use change emissions']-e['atmospheric growth']-e['ocean sink']
        loss[str(y0)] = {'two_year_residual_land_anomaly_PgC': land, 'sink_years': -land/sink}
    f27 = fc['forecasts']['global_growth']['2027']['enso_attributable_PgC']
    res['B'] = {'mean_residual_land_sink_2015_2024_PgC_yr': sink, 'events': loss,
                'forecast_2027_enso_sink_years': {'median': f27['median']/sink, 'p10_p90': [v/sink for v in f27['p10_p90']]}}
    # C
    oni = io.oni()
    peaks, cur = [], []
    for (y, m) in sorted(oni):
        if y < 1980:
            continue
        v = oni[(y, m)]
        if v >= 0.5:
            cur.append(v)
        elif cur:
            peaks.append(max(cur))
            cur = []
    if cur:
        peaks.append(max(cur))
    n_strong = sum(1 for p in peaks if p >= 1.5)
    years_span = 2026-1980+1
    k_emp = n_strong*30./years_span
    sy = [loss[str(y0)]['sink_years'] for y0 in EVENTS3]
    mean_sy = float(np.mean(sy))
    res['C'] = {'n_strong_events_1980_2026': n_strong, 'k_per_30yr_empirical': k_emp, 'loss_sink_years_mean': mean_sy,
                'loss_sink_years_range': [min(sy), max(sy)], 'buffer_reference': BUFFER,
                'loss_fraction_of_30yr_sink': {('k_emp' if k is None else str(k)): (k_emp if k is None else k)*mean_sy/30.
                                               for k in (None, 1, 2, 3, 4, 5)},
                'note': 'global land-sink analogy, upper bound (no recovery subtracted); not a project-level estimate'}
    res['inputs_sha256'] = io.USED
    OUT.write_text(json.dumps(res, indent=1))
    print(json.dumps({'A_inv': {y: {p: v['n_source_of_4'] for p, v in d.items()} for y, d in co.items()},
                      'A_gfed': {y: (v['n_regions_above_1.5x'], {r: round(x, 2) for r, x in v['ratio_to_neutral_mean'].items()}) for y, v in fire.items()},
                      'B': {'sink': round(sink, 2), 'events': {y: (round(v['two_year_residual_land_anomaly_PgC'], 2), round(v['sink_years'], 2)) for y, v in loss.items()},
                            'f27': {k: (round(v, 2) if isinstance(v, float) else [round(x, 2) for x in v]) for k, v in res['B']['forecast_2027_enso_sink_years'].items()}},
                      'C': {k: (round(v, 3) if isinstance(v, float) else v) for k, v in res['C'].items() if k != 'note'}}, indent=1, default=str))


if __name__ == '__main__':
    main()
