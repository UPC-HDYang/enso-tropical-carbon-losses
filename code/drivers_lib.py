#!/usr/bin/env python3
"""ERA5 / GHCN-CAMS driver readers for r1_drivers.py (ADDENDUM_10), read-only; no output of its own.
Regional monthly means (cos-lat weights, ERA5 nodes with land fraction >= 0.5) for the four tropical TransCom land regions (node centre
-> its 4x5 cell -> region of largest weight) and EQAS (node centre -> 0.25-deg GFED cell in basis region 13)."""

from pathlib import Path
import os
RELEASE_ROOT = Path(__file__).resolve().parents[1]
RELEASE_MODEL_ROOT = Path(os.environ.get("GCB2D_ROOT", RELEASE_ROOT / "external" / "gcb2d"))

import datetime as dt
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import enso_io as io  # noqa: E402
import r1_regional_products as rp  # noqa: E402
import r3_fire_peat_era5 as r7  # noqa: E402  member(): zip member checked against the zip
from ncreader import NC  # noqa: E402

MASK = Path(str(RELEASE_MODEL_ROOT / 'data/aux/land_sea_mask_0.5deg.nc'))
REG = {'SA_tropical': 2, 'N_Africa': 4, 'S_Africa': 5, 'Trop_Asia': 8}
LATMAX = 40.
F91 = {'d2m': 'era5_monthly_2m_dewpoint_temperature+total_precipitation_1991-2025_0.5deg.nc',
       'tp': 'era5_monthly_2m_dewpoint_temperature+total_precipitation_1991-2025_0.5deg.nc',
       'swvl1': 'era5_monthly_volumetric_soil_water_layer_1+volumetric_soil_water_layer_2_1991-2025_0.5deg.nc',
       'swvl2': 'era5_monthly_volumetric_soil_water_layer_1+volumetric_soil_water_layer_2_1991-2025_0.5deg.nc',
       'swvl3': 'era5_monthly_volumetric_soil_water_layer_3+surface_solar_radiation_downwards_1991-2025_0.5deg.nc',
       'ssrd': 'era5_monthly_volumetric_soil_water_layer_3+surface_solar_radiation_downwards_1991-2025_0.5deg.nc',
       't2m': 'era5_monthly_2m_temperature_1979-2025_0.5deg.nc'}
F26 = {v: 'era5_monthly_6vars_2026-01-09_0.5deg.nc' for v in ('d2m', 'tp', 'swvl1', 'swvl2', 'swvl3', 'ssrd')}
F26['t2m'] = 'era5_monthly_2m_temperature_2026-01-09_0.5deg.nc'
ACCUM = ('tp', 'ssrd')


def source(name, var):
    """Path of the netCDF holding var: plain file, or the checked zip member (avgad for accumulations, avgua otherwise)."""
    raw = io.path('era5_monthly', name)
    with open(raw, 'rb') as f:
        is_zip = f.read(2) == b'PK'
    if not is_zip:
        return raw
    r7.MEMBER = 'data_stream-moda_stepType-%s.nc' % ('avgad' if var in ACCUM else 'avgua')
    return r7.member(name)


def read(var, rows=None):
    """Monthly field 1991-01..2026-09 of one ERA5 variable on the band |lat| <= LATMAX; returns months, lat, lon, array."""
    out, months = [], []
    for name in (F91[var], F26[var]):
        with NC(source(name, var)) as f:
            lat, lon = f.read('latitude'), f.read('longitude')
            t = [dt.datetime(1970, 1, 1)+dt.timedelta(seconds=float(s)) for s in f.read('valid_time')]
            ii = np.where(np.abs(lat) <= LATMAX)[0]
            keep = [k for k, d in enumerate(t) if d.year >= 1991]
            a = f.read(var, start=(keep[0], ii[0], 0), count=(len(keep), len(ii), len(lon)))
        out.append(a)
        months += [(t[k].year, t[k].month) for k in keep]
        lat_b = lat[ii]
    assert months == [(y, m) for y in range(1991, 2027) for m in range(1, 13)][:len(months)] and months[-1] == (2026, 9)
    return months, lat_b, lon, np.concatenate(out)


def region_weights(lat, lon):
    """cos-lat weights (0 outside) per region on the ERA5 nodes."""
    with NC(MASK) as f:
        lf, mlat, mlon = f.read('land_fraction'), f.read('lat'), f.read('lon')
    io.USED[str(MASK)] = io.sha(MASK)
    lon180 = np.where(lon >= 180., lon-360., lon)
    land = np.zeros((len(lat), len(lon)))
    for i, la in enumerate(lat):          # mean of the 4 touching 0.5-deg mask cells (method of r2_m3_select.py, no latitude cut)
        rows = [int(np.argmin(abs(mlat-(la-0.25)))), int(np.argmin(abs(mlat-(la+0.25))))]
        for j, lo in enumerate(lon180):
            cols = [int(np.argmin(abs(mlon-((lo+d+180.) % 360.-180.)))) for d in (-0.25, 0.25)]
            land[i, j] = lf[np.ix_(rows, cols)].mean()
    with NC(rp.WEIGHTS) as f:
        W = np.array([np.asarray(f.read('R%02d' % k), float)[0] for k in range(1, 12)])
    a = np.clip(np.searchsorted(rp.LAT45, lat, side='right')-1, 0, 45)
    b = np.searchsorted(rp.LON45, np.where(lon180 >= rp.LON45[-1], lon180-360., lon180), side='right')-1
    b = np.where(b >= 72, b-72, b) % 72
    best = W[:, a][:, :, b].argmax(axis=0)
    has = W[:, a][:, :, b].sum(axis=0) > 0
    with NC(io.path('gfed5.1_ecosystem', 'GFED5.1_ecosystem_2015.nc')) as f:
        breg = f.read('basis_regions')
    gi = np.floor((lat+90.)/0.25).astype(int)
    gj = np.floor((lon180+180.)/0.25).astype(int) % 1440
    eqas = breg[np.ix_(gi, gj)] == 13
    cosw = np.cos(np.radians(lat))[:, None]*np.ones(len(lon))[None]
    ok = land >= 0.5
    w = {name: np.where(ok & has & (best == k), cosw, 0.) for name, k in REG.items()}
    w['EQAS'] = np.where(ok & eqas, cosw, 0.)
    return w


def regional(arr, w):
    return {name: (arr*ww[None]).sum(axis=(1, 2))/ww.sum() for name, ww in w.items()}
