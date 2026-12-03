#!/usr/bin/env python3
"""Monthly OCO-2 Lite FP XCO2 sums by observation mode on the GEOS-Chem 4x5 grid, read-only on the Lite files.

Per sounding with xco2_quality_flag == 0: mode LN (Sounding/operation_mode 0 and Sounding/land_water_indicator 0), LG (1 and 0),
OG (1 and 1); other combinations only enter the background. Per month: sum and count of XCO2 per mode and 4x5 cell, and the median
XCO2 of all good soundings in each 4-degree latitude row of the 4x5 grid (the zonal background). Files: 2014-09..2025-12 from
gcb2d/data/raw/oco/OCO2_L2_Lite_FP, 2026 from enso_carbon/data/raw/oco2_lite_fp_v11.3r_2026; if both hold a day, the newer build wins.
Output processed/oco2_modes/oco2_modes_YYYY-MM.npz (refuses to overwrite). Usage: python3 -B oco2_modes.py YYYY-MM [YYYY-MM ...]
"""

from pathlib import Path
import os
RELEASE_ROOT = Path(__file__).resolve().parents[1]
RELEASE_MODEL_ROOT = Path(os.environ.get("GCB2D_ROOT", RELEASE_ROOT / "external" / "gcb2d"))

import ctypes as ct
import glob
import os
import sys
import time
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(RELEASE_MODEL_ROOT / 'science_restart_20260929/main_line/holdout_201808'))
import ncreader  # noqa: E402

LIB = ncreader._lib
DIRS = [str(RELEASE_MODEL_ROOT / 'data/raw/oco/OCO2_L2_Lite_FP'), str(RELEASE_ROOT / 'data/raw/oco2_lite_fp_v11.3r_2026')]
OUTD = Path(str(RELEASE_ROOT / 'processed/oco2_modes'))
LAT_EDGES = np.concatenate([[-90.], -88.+4.*np.arange(45), [90.]])
MODES = ('LN', 'LG', 'OG')


def var(ncid, group, name, dtype, ctype, getter):
    gid, vid, n = ct.c_int(), ct.c_int(), ct.c_int()
    g = ncid
    if group:
        assert LIB.nc_inq_grp_ncid(ncid, group.encode(), ct.byref(gid)) == 0, group
        g = gid
    assert LIB.nc_inq_varid(g, name.encode(), ct.byref(vid)) == 0, name
    dimid = (ct.c_int*1)()
    LIB.nc_inq_vardimid(g, vid, dimid)
    ln = ct.c_size_t()
    LIB.nc_inq_dimlen(g, dimid[0], ct.byref(ln))
    a = np.empty(ln.value, dtype)
    assert getattr(LIB, getter)(g, vid, a.ctypes.data_as(ct.POINTER(ctype))) == 0, name
    return a


def read(path):
    ncid = ct.c_int()
    assert LIB.nc_open(str(path).encode(), 0, ct.byref(ncid)) == 0, path
    try:
        lat = var(ncid, None, 'latitude', np.float32, ct.c_float, 'nc_get_var_float')
        lon = var(ncid, None, 'longitude', np.float32, ct.c_float, 'nc_get_var_float')
        x = var(ncid, None, 'xco2', np.float32, ct.c_float, 'nc_get_var_float')
        qf = var(ncid, None, 'xco2_quality_flag', np.int8, ct.c_byte, 'nc_get_var_schar')
        op = var(ncid, 'Sounding', 'operation_mode', np.int8, ct.c_byte, 'nc_get_var_schar')
        lw = var(ncid, 'Sounding', 'land_water_indicator', np.int8, ct.c_byte, 'nc_get_var_schar')
    finally:
        LIB.nc_close(ncid)
    return lat, lon, x, qf, op, lw


def files_for(month):
    yymm = month[2:4]+month[5:7]
    by_day = {}
    for d in DIRS:
        for p in sorted(glob.glob(os.path.join(d, 'oco2_LtCO2_%s??_*.nc4' % yymm))):
            day = os.path.basename(p).split('_')[2]
            by_day[day] = max(by_day.get(day, p), p, key=lambda q: os.path.basename(q).split('_')[3])   # newer build wins
    return [by_day[k] for k in sorted(by_day)]


def month(m):
    out = OUTD/('oco2_modes_%s.npz' % m)
    assert not out.exists(), out
    t0 = time.time()
    s = np.zeros((3, 46, 72))
    n = np.zeros((3, 46, 72), np.int64)
    rows = [[] for _ in range(46)]
    files = files_for(m)
    for p in files:
        lat, lon, x, qf, op, lw = read(p)
        good = (qf == 0) & (lat > -90) & (x > 0)
        lat, lon, x, op, lw = lat[good], lon[good], x[good], op[good], lw[good]
        r = np.clip(np.searchsorted(LAT_EDGES, lat, side='right')-1, 0, 45)
        c = (np.floor((lon+182.5)/5.).astype(int)) % 72
        for k in range(46):
            sel = r == k
            if sel.any():
                rows[k].append(x[sel])
        for i, (o, w) in enumerate(((0, 0), (1, 0), (1, 1))):
            sel = (op == o) & (lw == w)
            np.add.at(s[i], (r[sel], c[sel]), x[sel].astype(float))
            np.add.at(n[i], (r[sel], c[sel]), 1)
    med = np.array([np.median(np.concatenate(v)) if v else np.nan for v in rows])
    cnt = np.array([sum(len(a) for a in v) for v in rows])
    OUTD.mkdir(parents=True, exist_ok=True)
    tmp = OUTD/('oco2_modes_%s.partial.npz' % m)
    np.savez_compressed(tmp, sum=s, count=n, row_median=med, row_count=cnt, modes=np.array(MODES),
                        files=np.array([os.path.basename(p) for p in files]))
    os.replace(tmp, out)
    print(m, len(files), 'files', int(n.sum()), 'mode soundings', int(cnt.sum()), 'good', '%.1f s' % (time.time()-t0), flush=True)


if __name__ == '__main__':
    for m in sys.argv[1:]:
        month(m)
