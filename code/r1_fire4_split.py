#!/usr/bin/env python3
"""Addendum 14 (with 14a, 14b): the fire / non-fire split of r1_process_split.py with GFED4.1s fire (post hoc, descriptive). Fire: the
13-region monthly GFED4.1s totals of processed/repay/gfed41s_regional_monthly.npz (repay_posthoc_b6_fire.py, sha256 checked); for each
product, the months of its record with GFED4.1s data, R1 anomalies with the product's base years (r1_process_split.main_anom), July-June
sums for 2009, 2015 and 2023 (r1_process_split.windows); non-fire = the stored net anomaly minus the GFED4.1s fire anomaly.
Output analysis/r1_fire4_split.json. Usage (analysis server): python3 -B r1_fire4_split.py
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import enso_io as io  # noqa: E402
import r1_process_split as ps  # noqa: E402
OUT = io.ROOT/'analysis/r1_fire4_split.json'
NPZ = io.ROOT/'processed/repay/gfed41s_regional_monthly.npz'
DOCS = {'ADDENDUM_14_R1_FIRE4_SPLIT_20261121.md': '2eb94cf6ce1a21359ae1fc56af054f921e628b720b138ed6a9ac835e228e0ccd',
        'ADDENDUM_B6a_14a_FIRE4_ON_SERVER_20261121.md': '59c4ac5d5293444e828d974b4c69b68de3dbf7077c043419e4353188180eafea',
        'ADDENDUM_B6b_14b_GFED41S_BETA_CLASSES_20261121.md': '4ef198ab2c24b68ac4edcae35bfd0d5ec99048ac82215bd79ae40a0fcb340758'}
PRODUCTS = ('CT2026_grid', 'CAMS_surface', 'CAMS_satellite', 'Jena_r57_v2025', 'MIP_LNLGOGIS_EnsMean')


def month_list(span):
    a, b = span.split('..')
    (y0, m0), (y1, m1) = (tuple(map(int, s.split('-'))) for s in (a, b))
    out, y, m = [], y0, m0
    while (y, m) <= (y1, m1):
        out.append((y, m))
        y, m = (y+1, 1) if m == 12 else (y, m+1)
    return out


def main():
    for n, s in DOCS.items():
        assert io.sha(io.DOCS/n) == s, n
    assert not OUT.exists(), OUT
    b6 = json.loads((io.ROOT/'analysis/repay_posthoc_b6_fire.json').read_text())
    io.USED[str(io.ROOT/'analysis/repay_posthoc_b6_fire.json')] = io.sha(io.ROOT/'analysis/repay_posthoc_b6_fire.json')
    assert io.sha(NPZ) == b6['npz_sha256']
    io.USED[str(NPZ)] = io.sha(NPZ)
    z = np.load(NPZ)
    fm = [tuple(map(int, x)) for x in z['months']]
    fire = z['regional'][:, 0, :]                                       # total GFED4.1s fire per region (n_months, 13)
    assert list(z['names13']) == ps.sl.NAMES13
    S = json.loads((io.ROOT/'analysis/r1_process_split.json').read_text())
    io.USED[str(io.ROOT/'analysis/r1_process_split.json')] = io.sha(io.ROOT/'analysis/r1_process_split.json')
    key = {mm: i for i, mm in enumerate(fm)}
    res = {'label': 'post hoc, not pre-specified (addendum 14, 14a, 14b); GFED4.1s, 2017-2025 beta', 'docs_sha256': DOCS,
           'design_sha256': ps.io.sha(io.DOCS/'RESEARCH_DESIGN_20261105.md'), 'script_sha256': io.sha(Path(__file__).resolve()), 'products': {}}
    for p in PRODUCTS:
        d = S['products'][p]
        months = [mm for mm in month_list(d['months']) if mm in key]
        af, nn = ps.main_anom(months, fire[[key[mm] for mm in months]], tuple(d['base_years']))
        w = ps.windows(months, af)
        out = {'base_years': d['base_years'], 'n_neutral_months': nn, 'months_used': '%d-%02d..%d-%02d' % (months[0]+months[-1]), 'events': {}}
        for y0, e in w.items():
            if y0 not in d['net']:
                continue
            net = d['net'][y0]
            f4, f5 = e['tropical_land'], d['fire_gfed51'][y0]['tropical_land']
            out['events'][y0] = {'net_tropical': net['tropical_land'], 'fire_gfed41s_tropical': f4, 'fire_gfed51_tropical': f5,
                                 'nonfire_gfed41s_tropical': net['tropical_land']-f4, 'share_gfed41s': f4/net['tropical_land'],
                                 'share_gfed51': f5/net['tropical_land'], 'eqas_net': net['regions']['TA_EQAS_part'],
                                 'eqas_fire_gfed41s': e['regions']['TA_EQAS_part'], 'eqas_fire_gfed51': d['fire_gfed51'][y0]['regions']['TA_EQAS_part']}
        res['products'][p] = out
    for y0 in ('2009', '2015', '2023'):
        sh4 = [v['events'][y0]['share_gfed41s'] for v in res['products'].values() if y0 in v['events']]
        sh5 = [v['events'][y0]['share_gfed51'] for v in res['products'].values() if y0 in v['events']]
        res.setdefault('summary', {})[y0] = {'n_products': len(sh4), 'share_gfed41s_range': [min(sh4), max(sh4)], 'share_gfed51_range': [min(sh5), max(sh5)]}
    res['inputs_sha256'] = io.USED
    OUT.write_text(json.dumps(res, indent=1))
    OUT.chmod(0o444)
    print(json.dumps(res['summary'], indent=1))
    for p, v in res['products'].items():
        print(p, {y0: (round(e['fire_gfed41s_tropical'], 3), round(e['fire_gfed51_tropical'], 3), round(e['eqas_fire_gfed41s'], 3), round(e['eqas_net'], 3))
                  for y0, e in v['events'].items()})
    print('OUTPUT sha256', io.sha(OUT))


if __name__ == '__main__':
    main()
