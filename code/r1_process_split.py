#!/usr/bin/env python3
"""ADDENDUM_8 A, C and D (alternative baseline): fire vs non-fire land-flux anomalies per TransCom region and product, Tropical Asia split
into its EQAS part and the rest, CT-NRT, and the alternative-baseline sensitivity. Read-only.

Products as in r1_regional_products.py (CAMS surface/satellite, Jena, MIP ensemble mean) plus CarbonTracker CT2026 and CT-NRT v2025-1
from the flux1x1 files, all split with split_lib.Remap13. Fire: GFED5.1 monthly (1997-2022) + NRT monthly (2023-2025), anomalies with the
same base period as each product. Non-fire = net - fire. Alternative baseline: minus the calendar-month mean of the alt_baseline_years of
r1r2_global.json inside the product's coverage (>= 2 years), no trend. Output analysis/r1_process_split.json.
Usage: python3 -B r1_process_split.py
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import enso_io as io  # noqa: E402
import r1_regional_products as rp  # noqa: E402
import split_lib as sl  # noqa: E402
from r3_fire_peat import table  # noqa: E402

OUT = io.ROOT/'analysis/r1_process_split.json'
ADD8_SHA = 'f0a97088c2f325bf35b4be8722cb9c7718eada41fe4b8108c7a019bb2750246f'
TROP = rp.TROP
rp.Remap = sl.Remap13          # the product readers of r1_regional_products build their remapper by this name


def main_anom(months, reg, base):
    oni = io.oni()
    b = np.array([base[0] <= y <= base[1] for y, m in months])
    clim = np.array([reg[[i for i in range(len(months)) if b[i] and months[i][1] == m]].mean(axis=0) for m in range(1, 13)])
    a = reg-clim[[m-1 for y, m in months]]
    neutral = np.array([b[i] and abs(oni.get(months[i], 9.)) < 0.5 for i in range(len(months))])
    tt = np.arange(len(months), dtype=float)
    tr = np.array([np.polyval(np.polyfit(tt[neutral], a[neutral, r], 1), tt) for r in range(a.shape[1])]).T
    return a-tr, int(neutral.sum())


def windows(months, a, events=rp.EVENTS):
    out = {}
    for y0 in events:
        idx = [i for i, (y, m) in enumerate(months) if (y == y0 and m >= 7) or (y == y0+1 and m <= 6)]
        if len(idx) == 12:
            s = a[idx].sum(axis=0)
            out[str(y0)] = {'regions': dict(zip(sl.NAMES13, s.tolist())), 'tropical_land': float(s[TROP].sum())}
    return out


def alt_windows(months, reg, alt):
    out = {}
    for y0 in rp.EVENTS:
        yrs = [y for y in alt[str(y0)] if sum(1 for yy, m in months if yy == y) == 12]
        if len(yrs) < 2:
            continue
        clim = np.array([reg[[i for i, (y, mm) in enumerate(months) if y in yrs and mm == m]].mean(axis=0) for m in range(1, 13)])
        w = windows(months, reg-clim[[m-1 for y, m in months]], events=[y0])
        if w:
            out[str(y0)] = dict(w[str(y0)], baseline_years=yrs)
    return out


def minus(a, b):
    return {y0: {'regions': {k: a[y0]['regions'][k]-b[y0]['regions'][k] for k in sl.NAMES13},
                 'tropical_land': a[y0]['tropical_land']-b[y0]['tropical_land']} for y0 in a if y0 in b}


def analyse(months, land, fire_m, fire, base, alt, own_fire=None):
    keep = [i for i, ym in enumerate(months) if ym in fire_m]
    months = [months[i] for i in keep]
    land = land[keep]
    fi = np.array([fire[fire_m.index(ym)] for ym in months])
    a, nn = main_anom(months, land, base)
    af, _ = main_anom(months, fi, base)
    res = {'net': windows(months, a), 'fire_gfed51': windows(months, af), 'net_alt_baseline': alt_windows(months, land, alt),
           'n_neutral_months': nn, 'base_years': list(base), 'months': '%d-%02d..%d-%02d' % (months[0]+months[-1])}
    res['nonfire_gfed51'] = minus(res['net'], res['fire_gfed51'])
    if own_fire is not None:
        ao, _ = main_anom(months, own_fire[keep], base)
        res['fire_ct_own'] = windows(months, ao)
        res['nonfire_ct_own'] = minus(res['net'], res['fire_ct_own'])
    return res


def main():
    io.check_docs()
    assert io.sha(io.DOCS/'ADDENDUM_8_R1_PROCESS_OCEAN_SPLIT_20261106.md') == ADD8_SHA
    assert not OUT.exists(), OUT
    g = json.loads((io.ROOT/'analysis/r1r2_global.json').read_text())
    alt = {y0: g['gcb_anomalies']['atmospheric growth']['events'][y0]['alt_baseline_years'] for y0 in map(str, rp.EVENTS)}
    fire_m, fire, nrt = sl.gfed_fire()
    tab = table()
    chk = {'%d_%s' % (y, k): nrt[(y, k)]/tab[y][k]-1 for y in (2023, 2024, 2025) for k in sl.GFED_CODES}
    if max(abs(v) for v in chk.values()) > 0.05:
        raise SystemExit('NRT vs GFED5.1 table differs by > 5%% (ADDENDUM_8 A): %s' % json.dumps(chk))
    res = {'design_sha256': io.DESIGN_SHA, 'addendum8_sha256': ADD8_SHA, 'script_sha256': io.sha(Path(__file__).resolve()),
           'regions': sl.NAMES13, 'nrt_vs_table_rel': chk, 'eqas_share_in_transcom_trop_asia': sl.eqas_captured(),
           'alt_baseline_years': alt, 'products': {}}
    m, le, oe, ct = sl.ct_flux1x1('CT2026.flux1x1-monthly.nc')
    r13 = sl.Remap13(le, oe)
    ct_land, ct_fire = r13.regions(ct['land'])[0], r13.regions(ct['fire'])[0]
    res['products']['CT2026_grid'] = analyse(m, ct_land, fire_m, fire, (2001, 2024), alt, ct_fire)
    res['products']['CT2026_grid_base2021'] = analyse(m, ct_land, fire_m, fire, (2021, 2024), alt, ct_fire)
    m, le, oe, nr = sl.ct_flux1x1('CT-NRT.v2025-1.flux1x1-monthly.nc')
    r13 = sl.Remap13(le, oe)
    res['products']['CT_NRT_v2025_1'] = analyse(m, r13.regions(nr['land'])[0], fire_m, fire, (2021, 2024), alt, r13.regions(nr['fire'])[0])
    del ct, nr
    for name, fn, base in (('CAMS_surface', lambda: rp.cams('surface', 1979, 2025), (2001, 2024)),
                           ('CAMS_satellite', lambda: rp.cams('satellite', 2015, 2025), (2015, 2024)),
                           ('Jena_r57_v2025', rp.jena, (2001, 2024)),
                           ('MIP_LNLGOGIS_EnsMean', lambda: rp.mip('EnsMean'), (2015, 2020))):
        months, reg, _ = fn()
        assert reg.shape[1] == 13
        res['products'][name] = analyse(months, reg, fire_m, fire, base, alt)
        print(name, {y0: (round(e['tropical_land'], 2), round(res['products'][name]['fire_gfed51'][y0]['tropical_land'], 2))
                     for y0, e in res['products'][name]['net'].items()}, flush=True)
    stored = json.loads((io.ROOT/'analysis/r1_regional_ct2026.json').read_text())['events']
    res['ct2026_grid_vs_tc23_tropical_land'] = {y0: [res['products']['CT2026_grid']['net'][y0]['tropical_land'],
                                                     stored[y0]['event_Jul_y0_Jun_y1']['tropical_land_net']] for y0 in stored}
    own = rp.own_inversion()['2015']['annual_mean_2015_2016_minus_2017_2018_2020']
    ann = {y: fire[[i for i, (yy, mm) in enumerate(fire_m) if yy == y]].sum(axis=0) for y in range(2015, 2021)}
    fa = np.mean([ann[2015], ann[2016]], axis=0)-np.mean([ann[2017], ann[2018], ann[2020]], axis=0)
    res['own_inversion_2015'] = {'net_tropical_land': own['tropical_land'], 'fire_tropical_land': float(fa[TROP].sum()),
                                 'nonfire_tropical_land': own['tropical_land']-float(fa[TROP].sum()),
                                 'fire_regions': dict(zip(sl.NAMES13, fa.tolist()))}
    res['inputs_sha256'] = io.USED
    OUT.write_text(json.dumps(res, indent=1))
    for name, p in res['products'].items():
        print(name, {y0: {'net': round(p['net'][y0]['tropical_land'], 2), 'fire': round(p['fire_gfed51'][y0]['tropical_land'], 2),
                          'EQAS_net': round(p['net'][y0]['regions']['TA_EQAS_part'], 2),
                          'EQAS_fire': round(p['fire_gfed51'][y0]['regions']['TA_EQAS_part'], 2),
                          'alt': round(p['net_alt_baseline'][y0]['tropical_land'], 2) if y0 in p['net_alt_baseline'] else None}
                     for y0 in p['net']})
    print('own 2015', res['own_inversion_2015']['net_tropical_land'], res['own_inversion_2015']['fire_tropical_land'])
    print('CT grid vs tc23', res['ct2026_grid_vs_tc23_tropical_land'], 'EQAS captured', res['eqas_share_in_transcom_trop_asia'])


if __name__ == '__main__':
    main()
