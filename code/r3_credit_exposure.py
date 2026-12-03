#!/usr/bin/env python3
"""ADDENDUM_12 (written and frozen before this computation; NOT pre-specified): exposure of REDD+ credits to strong El Nino land carbon
losses at the country scale, read-only. Country raster (0.25 deg, Natural Earth 1:50m) and REDD+ credits per country (CarbonPlan
OffsetsDB snapshot) come from data/aux_credit (made by manuscript/scripts/credit_prep.py). Net land fluxes of CT2026 (flux1x1), CAMS
surface/satellite, Jena r57 and the OCO-2 MIP mean (readers of r1_regional_products / split_lib, with a country remapper instead of the
TransCom one), GFED5.1 / NRT fire, ERA5 root-zone soil water; anomalies and windows as ADDENDUM_8 A / ADDENDUM_10 C.
Output analysis/r3_credit_exposure.json. Usage: OMP_NUM_THREADS=4 python3 -B r3_credit_exposure.py
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import enso_io as io  # noqa: E402
import r1_regional_products as rp  # noqa: E402
import r1_process_split as ps  # noqa: E402  (main_anom; sets rp.Remap = Remap13, replaced below)
import split_lib as sl  # noqa: E402
import drivers_lib as dl  # noqa: E402
import r1_drivers as r10  # noqa: E402  (ERA5 anomalies and windows of ADDENDUM_10)
from ncreader import NC  # noqa: E402

ADD12_SHA = 'fc090ca13734f6f1ebab345f5c83e431e2cdcf870026e823b0e9ea06995136c4'
AUX = io.ROOT/'data/aux_credit'
OUT = io.ROOT/'analysis/r3_credit_exposure.json'
EVENTS = [2009, 2015, 2023]
GRID = np.load(AUX/'country_grid_0p25.npy')
NAMES = json.loads((AUX/'country_names.json').read_text())
CRED = json.loads((AUX/'credits_by_country.json').read_text())
COUNTRIES = sorted({c for w in CRED['weights'].values() for c in w})
CIDX = [NAMES.index(c) for c in COUNTRIES]
LAT_C = -90+0.125+0.25*np.arange(720)
LON_C = -180+0.125+0.25*np.arange(1440)
A025 = sl.cell_area(np.arange(-90., 90.01, 0.25), np.arange(-180., 180.01, 0.25))
LAND = GRID > 0
AREA = {c: float(A025[GRID == i].sum()) for c, i in zip(COUNTRIES, CIDX)}


class CountryRemap:
    """Native cell totals -> country totals: a cell's flux is split over countries by the share of the cell's land (0.25-deg raster)."""
    def __init__(self, lat_edges, lon_edges):
        le, oe = np.asarray(lat_edges, float), np.asarray(lon_edges, float)
        assert le[0] < le[-1] and oe[0] < oe[-1]
        ii = np.clip(np.searchsorted(le, LAT_C, side='right')-1, 0, len(le)-2)
        x = (LON_C-oe[0]) % 360.+oe[0]
        jj = np.clip(np.searchsorted(oe, x, side='right')-1, 0, len(oe)-2)
        nlon = len(oe)-1
        cell = (ii[:, None]*nlon+jj[None, :]).ravel()
        n = (len(le)-1)*nlon
        land = np.bincount(cell, weights=(A025*LAND).ravel(), minlength=n)
        F = np.array([np.bincount(cell, weights=(A025*(GRID == ci)).ravel(), minlength=n) for ci in CIDX])
        self.F = np.where(land > 0, F/np.where(land > 0, land, 1.), 0.)

    def regions(self, cell_totals):
        a = np.asarray(cell_totals, float)
        flat = a.reshape(a.shape[:-2]+(-1,))
        return flat @ self.F.T, np.zeros(flat.shape[:-1]), flat.sum(axis=-1)


rp.Remap = CountryRemap          # the CAMS / Jena / MIP readers build their remapper by this name


def fire_by_country():
    """Monthly GFED fire carbon per country (PgC/month): GFED5.1 monthly 0.25 deg 2001-2022, NRT monthly 2023-2025."""
    months, rows = [], []
    lab = GRID.ravel()

    def per_country(c):
        return np.array([np.bincount(lab, weights=m.ravel(), minlength=len(NAMES))[CIDX] for m in c])
    for y in range(2001, 2023):
        with NC(io.path('gfed5.1_monthly', 'GFED5.1_monthly_%d.nc' % y)) as f:
            lat, lon = f.read('lat'), f.read('lon')
            assert len(lat) == 720 and lat[0] < 0 and lon[0] < 0
            c = np.nan_to_num(f.read('C'))*1e-15
        rows += list(per_country(c))
        months += [(y, m) for m in range(1, 13)]
    for y in (2023, 2024, 2025):
        for m in range(1, 13):
            with NC(io.path('gfed5.1nrt_monthly_eco_cmb', 'GFED5NRTeco_CMB_%d-%02d.nc' % (y, m))) as f:
                e = np.nan_to_num(f.read('EM'))[0].sum(axis=0)*1e-15
            rows += list(per_country(e[None]))
            months.append((y, m))
    return months, np.array(rows)


def soilwater_by_country():
    sw, months, lat, lon = 0., None, None, None
    for v, h in (('swvl1', 7.), ('swvl2', 21.), ('swvl3', 72.)):
        months, lat, lon, a = dl.read(v)
        sw = sw+h*a
    sw = sw/100.
    with NC(dl.MASK) as f:
        lf, mlat, mlon = f.read('land_fraction'), f.read('lat'), f.read('lon')
    lon180 = np.where(lon >= 180., lon-360., lon)
    land = np.zeros((len(lat), len(lon)))
    for i, la in enumerate(lat):                    # mean of the 4 touching 0.5-deg mask cells (drivers_lib.region_weights)
        rows = [int(np.argmin(abs(mlat-(la-0.25)))), int(np.argmin(abs(mlat-(la+0.25))))]
        for j, lo in enumerate(lon180):
            cols = [int(np.argmin(abs(mlon-((lo+d+180.) % 360.-180.)))) for d in (-0.25, 0.25)]
            land[i, j] = lf[np.ix_(rows, cols)].mean()
    gi = np.clip(np.floor((lat+90.)/0.25).astype(int), 0, 719)
    gj = np.floor((lon180+180.)/0.25).astype(int) % 1440
    cid = GRID[np.ix_(gi, gj)]
    cosw = np.cos(np.radians(lat))[:, None]*np.ones(len(lon))[None]
    out, nodes = {}, {}
    for c, ci in zip(COUNTRIES, CIDX):
        w = np.where((land >= 0.5) & (cid == ci), cosw, 0.)
        nodes[c] = int((w > 0).sum())
        if w.sum() == 0:
            continue
        s = (sw*w[None]).sum(axis=(1, 2))/w.sum()
        a, sd = r10.anomalies(months, s)
        out[c] = {k: v/sd for k, v in r10.windows(months, a).items()}
    return out, nodes
def country_windows(months, a):
    out = {}
    for y0 in EVENTS:
        idx = [i for i, (y, m) in enumerate(months) if (y == y0 and m >= 7) or (y == y0+1 and m <= 6)]
        if len(idx) == 12:
            out[str(y0)] = dict(zip(COUNTRIES, a[idx].sum(axis=0).tolist()))
    return out


def analyse(months, land, fire_m, fire, base):
    keep = [i for i, ym in enumerate(months) if ym in fire_m]
    months = [months[i] for i in keep]
    land = land[keep]
    fi = np.array([fire[fire_m.index(ym)] for ym in months])
    a, nn = ps.main_anom(months, land, base)
    af, _ = ps.main_anom(months, fi, base)
    net, fw = country_windows(months, a), country_windows(months, af)
    return {'net': net, 'fire': fw, 'nonfire': {e: {c: net[e][c]-fw[e][c] for c in COUNTRIES} for e in net if e in fw},
            'base_years': list(base), 'n_neutral_months': nn, 'months': '%d-%02d..%d-%02d' % (months[0]+months[-1])}


START = {'2015': '2015-07-01', '2023': '2023-07-01'}
FLAGS = ('net_all_source', 'net_majority_source', 'nonfire_all_source', 'soil_below_minus1sd')


def exposure(prods, soil):
    res = {}
    for ev in map(str, EVENTS):
        P = [k for k in prods if ev in prods[k]['net']]
        if not P:
            continue
        flags = {}
        for c in COUNTRIES:
            net = [prods[k]['net'][ev][c] for k in P]
            nf = [prods[k]['nonfire'][ev][c] for k in P]
            sw = soil.get(c, {}).get(ev)
            flags[c] = {'net_all_source': all(v > 0 for v in net), 'net_majority_source': sum(v > 0 for v in net) >= len(net)/2.,
                        'nonfire_all_source': all(v > 0 for v in nf), 'soil_below_minus1sd': sw is not None and sw < -1.,
                        'net_PgC': dict(zip(P, net)), 'nonfire_PgC': dict(zip(P, nf)),
                        'net_median_gC_m2': float(np.median(net))*1e15/AREA[c], 'soil_sd': sw}
        shares = {}
        for wname, w in CRED['weights'].items():
            if (wname.startswith('W1') and (ev not in START or not wname.endswith(START[ev]))) or \
               (wname.startswith('W2') and not wname.startswith('W2_vintage_%s' % ev)):
                continue
            tot = sum(w.values())
            shares[wname] = {'total_credits': tot, 'n_countries': len(w),
                             **{f: sum(v for c, v in w.items() if flags[c][f])/tot for f in FLAGS}}
        res[ev] = {'products': P, 'countries': flags, 'credit_shares': shares}
    return res


def main():
    io.check_docs()
    assert io.sha(io.DOCS/'ADDENDUM_12_R3_CREDIT_EXPOSURE_20261109.md') == ADD12_SHA
    assert CRED['addendum12_sha256'] == ADD12_SHA
    assert not OUT.exists(), OUT
    fire_m, fire = fire_by_country()
    print('fire done', flush=True)
    prods = {}
    m, le, oe, ct = sl.ct_flux1x1('CT2026.flux1x1-monthly.nc')
    prods['CT2026_grid'] = analyse(m, CountryRemap(le, oe).regions(ct['land'])[0], fire_m, fire, (2001, 2024))
    del ct
    for name, fn, base in (('CAMS_surface', lambda: rp.cams('surface', 1979, 2025), (2001, 2024)),
                           ('CAMS_satellite', lambda: rp.cams('satellite', 2015, 2025), (2015, 2024)),
                           ('Jena_r57_v2025', rp.jena, (2001, 2024)),
                           ('MIP_LNLGOGIS_EnsMean', lambda: rp.mip('EnsMean'), (2015, 2020))):
        months, reg, _ = fn()
        assert reg.shape[1] == len(COUNTRIES), reg.shape
        prods[name] = analyse(months, reg, fire_m, fire, base)
        print(name, 'done', flush=True)
    soil, nodes = soilwater_by_country()
    print('soil done', flush=True)
    for p in sorted(AUX.glob('*')):
        io.USED[str(p)] = io.sha(p)
    res = {'design_sha256': io.DESIGN_SHA, 'addendum12_sha256': ADD12_SHA, 'script_sha256': io.sha(Path(__file__).resolve()),
           'label': 'NOT pre-specified (ADDENDUM_12, designed after the addendum-5/11 results)', 'countries': COUNTRIES,
           'country_land_area_m2': AREA, 'era5_nodes': nodes, 'credits': CRED, 'products': prods, 'soil_water_sd': soil,
           'exposure': exposure(prods, soil), 'inputs_sha256': io.USED}
    OUT.write_text(json.dumps(res, indent=1))
    for ev, e in res['exposure'].items():
        print(ev, e['products'], {w: {f: round(v, 3) for f, v in s.items() if f in FLAGS} for w, s in e['credit_shares'].items()})


if __name__ == '__main__':
    main()
