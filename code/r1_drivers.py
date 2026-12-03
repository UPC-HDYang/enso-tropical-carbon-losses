#!/usr/bin/env python3
"""ADDENDUM_10: drivers (ERA5) of the tropical land-flux anomalies of the strong El Ninos, descriptive, read-only.

Drivers per region (drivers_lib): 2 m temperature, VPD (Tetens, from T and Td at the nodes), precipitation (mm/day), root-zone soil
water (layers 1-3 weighted 7/21/72 cm), downward shortwave (W/m2). Anomalies: minus the 2001-2024 calendar-month means, minus a linear
trend fitted on the 2001-2024 ENSO-neutral months (extended to 2025-2026); event-window means (Jul y0 - Jun y0+1; 2026 Jul-Sep) also
in units of the SD of the neutral-month anomalies. GHCN-CAMS temperature as a descriptive check. Flux relation: monthly non-fire land
flux anomalies of CT2026 / CAMS surface / Jena (r1_process_split method) vs the driver anomalies: Pearson r and a standardised
multiple regression (T, VPD, root-zone soil water, shortwave). Output analysis/r1_drivers.json. Usage: python3 -B r1_drivers.py
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import enso_io as io  # noqa: E402
import drivers_lib as dl  # noqa: E402
import r1_process_split as ps  # noqa: E402  product readers with the Tropical-Asia split (rp.Remap = Remap13), main_anom
import split_lib as sl  # noqa: E402

OUT = io.ROOT/'analysis/r1_drivers.json'
ADD10_SHA = 'fafe48ddeee2a82c35057e06eb1ac72c705d139f1888433eee0375b2b04faf46'
DRIVERS = ['t2m_K', 'vpd_kPa', 'precip_mm_day', 'soilwater_root_m3m3', 'sw_down_Wm2']
FLUX_REG = {'SA_tropical': 'SA_tropical', 'N_Africa': 'N_Africa', 'S_Africa': 'S_Africa', 'Trop_Asia': 'Trop_Asia', 'EQAS': 'TA_EQAS_part'}
EVENTS = [2009, 2015, 2023]


def es(t_k):
    t = t_k-273.15
    return 0.6108*np.exp(17.27*t/(t+237.3))


def era5_drivers():
    months, lat, lon, t2m = dl.read('t2m')
    w = dl.region_weights(lat, lon)
    out = {'t2m_K': dl.regional(t2m, w)}
    _, _, _, d2m = dl.read('d2m')
    out['vpd_kPa'] = dl.regional(es(t2m)-es(d2m), w)
    del t2m, d2m
    _, _, _, tp = dl.read('tp')
    out['precip_mm_day'] = dl.regional(tp*1000., w)
    del tp
    sw = 0.
    for v, h in (('swvl1', 7.), ('swvl2', 21.), ('swvl3', 72.)):
        sw = sw+h*dl.read(v)[3]
    out['soilwater_root_m3m3'] = dl.regional(sw/100., w)
    del sw
    out['sw_down_Wm2'] = dl.regional(dl.read('ssrd')[3]/86400., w)
    return months, out, {k: int((v > 0).sum()) for k, v in w.items()}


def anomalies(months, s):
    """Calendar-month means and neutral-month trend from 2001-2024, applied to every month; SD of the neutral-month anomalies."""
    oni = io.oni()
    s = np.asarray(s, float)
    base = np.array([2001 <= y <= 2024 for y, m in months])
    clim = np.array([s[base & (np.array([m for y, m in months]) == mm)].mean() for mm in range(1, 13)])
    a = s-clim[[m-1 for y, m in months]]
    neu = base & np.array([abs(oni.get(k, 9.)) < 0.5 for k in months])
    tt = np.arange(len(months), dtype=float)
    a = a-np.polyval(np.polyfit(tt[neu], a[neu], 1), tt)
    return a, float(a[neu].std(ddof=1))


def windows(months, a):
    idx = {str(y0): [i for i, (y, m) in enumerate(months) if (y == y0 and m >= 7) or (y == y0+1 and m <= 6)] for y0 in EVENTS}
    idx['2026_Jul_Sep'] = [i for i, (y, m) in enumerate(months) if y == 2026 and 7 <= m <= 9]
    return {k: float(a[v].mean()) for k, v in idx.items() if len(v) in (12, 3)}


def ghcn(w_ref):
    p = io.path('ghcn_cams', 'air.mon.mean.nc')
    with dl.NC(p) as f:
        lat, lon, t = f.read('lat'), f.read('lon'), f.read('time')
        ii = np.where(np.abs(lat) <= dl.LATMAX)[0]
        air = f.read('air', start=(0, ii[0], 0), count=(len(t), len(ii), len(lon)))
    lat = lat[ii]
    import datetime as dt
    months = [((dt.datetime(1800, 1, 1)+dt.timedelta(hours=float(h))).year, (dt.datetime(1800, 1, 1)+dt.timedelta(hours=float(h))).month) for h in t]
    w = dl.region_weights(lat, lon)
    reg = {k: np.array([np.nansum(a*w[k])/w[k][np.isfinite(a)].sum() for a in air]) for k in w}
    keep = [i for i, (y, m) in enumerate(months) if y >= 1991]
    return [months[i] for i in keep], {k: v[keep] for k, v in reg.items()}


def products_nonfire():
    """Monthly non-fire land-flux anomalies (PgC/month, 13 regions) of CT2026 (grid), CAMS surface, Jena: base 2001-2024 (ADDENDUM_8 A)."""
    fire_m, fire, _ = sl.gfed_fire()
    out = {}
    m, le, oe, ct = sl.ct_flux1x1('CT2026.flux1x1-monthly.nc')
    readers = {'CT2026_grid': lambda: (m, sl.Remap13(le, oe).regions(ct['land'])[0]),
               'CAMS_surface': lambda: ps.rp.cams('surface', 1979, 2025)[:2], 'Jena_r57_v2025': lambda: ps.rp.jena()[:2]}
    for name, fn in readers.items():
        months, land = fn()
        keep = [i for i, ym in enumerate(months) if ym in fire_m and 2001 <= ym[0] <= 2024]
        months = [months[i] for i in keep]
        fi = np.array([fire[fire_m.index(ym)] for ym in months])
        a, _ = ps.main_anom(months, land[keep], (2001, 2024))
        af, _ = ps.main_anom(months, fi, (2001, 2024))
        out[name] = (months, a-af)
    return out


def relation(dmonths, danom, fmonths, nonfire):
    pos = {ym: i for i, ym in enumerate(dmonths)}
    sel = [pos[ym] for ym in fmonths]
    res = {}
    for reg, freg in FLUX_REG.items():
        y = nonfire[:, sl.NAMES13.index(freg)]
        X = np.column_stack([danom[d][reg][sel] for d in DRIVERS])
        r = {d: float(np.corrcoef(X[:, k], y)[0, 1]) for k, d in enumerate(DRIVERS)}
        cols = [DRIVERS.index(d) for d in ('t2m_K', 'vpd_kPa', 'soilwater_root_m3m3', 'sw_down_Wm2')]
        Z = (X[:, cols]-X[:, cols].mean(axis=0))/X[:, cols].std(axis=0)
        yz = (y-y.mean())/y.std()
        beta, *_ = np.linalg.lstsq(np.column_stack([np.ones(len(yz)), Z]), yz, rcond=None)
        r2 = 1-np.sum((yz-np.column_stack([np.ones(len(yz)), Z])@beta)**2)/np.sum(yz**2)
        res[reg] = {'pearson_r': r, 'std_regression': dict(zip([DRIVERS[c] for c in cols], beta[1:].tolist())), 'R2': float(r2),
                    'n_months': len(y)}
    return res


def main():
    io.check_docs()
    assert io.sha(io.DOCS/'ADDENDUM_10_R1_DRIVERS_20261107.md') == ADD10_SHA
    assert not OUT.exists(), OUT
    months, raw, ncells = era5_drivers()
    anom, sd, ev, evz = {}, {}, {}, {}
    for d, regs in raw.items():
        anom[d], sd[d], ev[d], evz[d] = {}, {}, {}, {}
        for reg, s in regs.items():
            anom[d][reg], sd[d][reg] = anomalies(months, s)
            ev[d][reg] = windows(months, anom[d][reg])
            evz[d][reg] = {k: v/sd[d][reg] for k, v in ev[d][reg].items()}
    mech = {reg: {k: max(DRIVERS, key=lambda d: abs(evz[d][reg].get(k, 0.))) for k in evz['t2m_K'][reg]} for reg in raw['t2m_K']}
    gm, greg = ghcn(None)
    ghcn_ev = {}
    for reg, s in greg.items():
        a, gsd = anomalies(gm, s)
        ghcn_ev[reg] = windows(gm, a)
    prods = products_nonfire()
    rel = {name: relation(months, anom, fm, nf) for name, (fm, nf) in prods.items()}
    res = {'design_sha256': io.DESIGN_SHA, 'addendum10_sha256': ADD10_SHA, 'script_sha256': io.sha(Path(__file__).resolve()),
           'n_era5_nodes_per_region': ncells, 'drivers': DRIVERS, 'event_window_anomaly': ev, 'event_window_anomaly_in_sd': evz,
           'neutral_month_sd': sd, 'largest_standardised_driver': mech, 'ghcn_cams_t2m_event_anomaly_K': ghcn_ev,
           'flux_relation_nonfire': rel, 'inputs_sha256': io.USED}
    OUT.write_text(json.dumps(res, indent=1))
    for reg in raw['t2m_K']:
        print(reg, {k: {d[:5]: round(evz[d][reg][k], 1) for d in DRIVERS} for k in evz['t2m_K'][reg]}, mech[reg])
    for name, r in rel.items():
        print(name, {reg: (round(v['R2'], 2), {k[:5]: round(b, 2) for k, b in v['std_regression'].items()}) for reg, v in r.items()})
    print('GHCN vs ERA5 T (2015, 2023):', {reg: (round(ghcn_ev[reg].get('2015', np.nan), 2), round(ev['t2m_K'][reg]['2015'], 2),
                                                 round(ghcn_ev[reg].get('2023', np.nan), 2), round(ev['t2m_K'][reg]['2023'], 2)) for reg in greg})


if __name__ == '__main__':
    main()
