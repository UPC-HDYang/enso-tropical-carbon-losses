#!/usr/bin/env python3
"""ADDENDUM_8 D (spatial correlation) and E (conversions of past events), read-only, from stored results.

D: per product of analysis/r1_regional_products.json, Pearson correlation over the 11 TransCom land regions between the event-window
anomalies of two events (2009-15, 2009-23, 2015-23), where the product covers both. E: for every event of r1r2_global.json, the two-year
atmospheric-growth anomaly and the two-year residual-land anomaly as GtCO2, share of the remaining 1.5 C budget from 2026 (170 / 130
GtCO2), days of the y0 global fossil emissions, and multiples of Indonesia's y0 fossil emissions (GCB2025 national table).
Output analysis/r1r3_descriptive.json. Usage: python3 -B r1r3_descriptive.py
"""
import itertools
import json
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import enso_io as io  # noqa: E402

OUT = io.ROOT/'analysis/r1r3_descriptive.json'
ADD8_SHA = 'f0a97088c2f325bf35b4be8722cb9c7718eada41fe4b8108c7a019bb2750246f'
BUDGET = {'GCB2025': 170., 'IGCC2025': 130.}
GT = 3.664


def indonesia():
    rows = io.xlsx_sheet(io.path('gcb2025', 'National_Fossil_Carbon_Emissions_2025_v1.0.xlsx'), 'Territorial Emissions')
    names = next(r for r in rows if r and r[0] is None and 'Indonesia' in [x for x in r if isinstance(x, str)])
    col = names.index('Indonesia')
    return {int(r[0]): r[col] for r in rows if r and isinstance(r[0], float) and isinstance(r[col], float)}   # MtC/yr


def main():
    io.check_docs()
    assert io.sha(io.DOCS/'ADDENDUM_8_R1_PROCESS_OCEAN_SPLIT_20261106.md') == ADD8_SHA
    assert not OUT.exists(), OUT
    rp = json.loads((io.ROOT/'analysis/r1_regional_products.json').read_text())
    g = json.loads((io.ROOT/'analysis/r1r2_global.json').read_text())
    for p in ('r1_regional_products.json', 'r1r2_global.json'):
        io.USED[str(io.ROOT/'analysis'/p)] = io.sha(io.ROOT/'analysis'/p)
    corr = {}
    for name, ev in rp['products'].items():
        vec = {y0: np.array(list(e['event_Jul_y0_Jun_y1']['regions'].values())) for y0, e in ev.items() if 'event_Jul_y0_Jun_y1' in e}
        pairs = {'%s-%s' % (a, b): float(np.corrcoef(vec[a], vec[b])[0, 1]) for a, b in itertools.combinations(sorted(vec), 2)}
        if pairs:
            corr[name] = pairs
    idn = indonesia()
    a = g['gcb_anomalies']
    conv = {}
    for y0, e in a['atmospheric growth']['events'].items():
        s = {k: v['events'][y0]['two_year_sum'] for k, v in a.items()}
        land = (s['fossil emissions excluding carbonation']+s['land-use change emissions']-s['atmospheric growth']-s['ocean sink']
                - s['cement carbonation sink'])
        fossil_y0 = a['fossil emissions excluding carbonation']['events'][y0]['value_y0']
        conv[y0] = {}
        for k, v in (('atmospheric_growth', s['atmospheric growth']), ('residual_land', land)):
            conv[y0][k] = {'PgC': v, 'GtCO2': v*GT, 'budget_share': {b: v*GT/x for b, x in BUDGET.items()},
                           'days_of_y0_global_fossil': v/fossil_y0*365., 'x_indonesia_y0_fossil': v*1000./idn[int(y0)]}
        conv[y0]['fossil_y0_PgC'], conv[y0]['indonesia_y0_MtC'] = fossil_y0, idn[int(y0)]
    res = {'design_sha256': io.DESIGN_SHA, 'addendum8_sha256': ADD8_SHA, 'script_sha256': io.sha(Path(__file__).resolve()),
           'spatial_correlation_11_regions': corr, 'conversions': conv, 'inputs_sha256': io.USED}
    OUT.write_text(json.dumps(res, indent=1))
    print(json.dumps(corr, indent=1, default=lambda x: round(x, 2)))
    for y0, c in conv.items():
        ag = c['atmospheric_growth']
        print(y0, 'growth %.2f PgC = %.1f GtCO2, %.1f%%/%.1f%% budget, %.0f days fossil, %.1fx Indonesia' % (
            ag['PgC'], ag['GtCO2'], 100*ag['budget_share']['GCB2025'], 100*ag['budget_share']['IGCC2025'], ag['days_of_y0_global_fossil'],
            ag['x_indonesia_y0_fossil']), '| land %.2f PgC' % c['residual_land']['PgC'])


if __name__ == '__main__':
    main()
