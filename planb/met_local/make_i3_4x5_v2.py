#!/usr/bin/env python3
"""Version 2 (PLANB_ADDENDUM_3a, sha 059f5ce6): as version 1 plus levels flipped bottom-up and polar rows set to zonal means.
PLANB_ADDENDUM_3 (sha 525bcc24): MERRA-2 I3 4x5 file for GEOS-Chem from the GES DISC raw MERRA2_400.inst3_3d_asm_Nv daily file.
PS, QV, T, EPV (-> PV); first-order conservative horizontal remapping (longitude: overlap length, periodic, first box -182.5..-177.5;
latitude: overlap in sin(lat), edges -90, -88, -84, ..., 84, 88, 90); 72 levels unchanged; double arithmetic, float32 output.
Layout copied from the official file given as template (dims, coordinates, variable order, attributes, zlib 5, chunks).
  --validate RAW OFFICIAL OUTJSON : remap RAW and compare with OFFICIAL (addendum 3 section 3 gate), write OUTJSON
  --make RAW TEMPLATE OUT         : remap RAW and write OUT in the layout of TEMPLATE (refuses to overwrite)
"""
import hashlib
import json
import sys
from pathlib import Path

import netCDF4 as nc
import numpy as np

VARS = [('PS', 'PS'), ('PV', 'EPV'), ('QV', 'QV'), ('T', 'T')]   # (output name, raw name)
TOL_FIELD, TOL_PS_CELL = 1e-5, 1e-6


def overlap(a0, a1, b0, b1):
    return np.clip(np.minimum(a1[:, None], b1[None, :])-np.maximum(a0[:, None], b0[None, :]), 0, None)


def weights(raw_lat, raw_lon):
    assert raw_lat.size == 361 and raw_lon.size == 576
    assert np.allclose(raw_lat, -90+0.5*np.arange(361)) and np.allclose(raw_lon, -180+0.625*np.arange(576))
    rl0, rl1 = raw_lon-0.3125, raw_lon+0.3125
    tl = -180.+5.*np.arange(72)
    wx = sum(overlap(tl-2.5, tl+2.5, rl0+s, rl1+s) for s in (-360., 0., 360.))
    ye = np.concatenate([[-90.], np.arange(-89.75, 90., 0.5), [90.]])
    te = np.concatenate([[-90.], np.arange(-88., 89., 4.), [90.]])
    s = np.sin(np.deg2rad(ye))
    st = np.sin(np.deg2rad(te))
    wy = overlap(st[:-1], st[1:], s[:-1], s[1:])
    assert wx.shape == (72, 576) and wy.shape == (46, 361)
    assert np.allclose(wx.sum(axis=1), 5.) and np.allclose(wx.sum(axis=0), 0.625)
    assert np.allclose(wy.sum(axis=1), np.diff(st)) and np.allclose(wy.sum(axis=0), np.diff(s))
    return wx/wx.sum(axis=1, keepdims=True), wy/wy.sum(axis=1, keepdims=True)


def remap(raw_path):
    with nc.Dataset(raw_path) as d:
        d.set_auto_mask(False)
        wx, wy = weights(np.asarray(d['lat'][:], float), np.asarray(d['lon'][:], float))
        out, info = {}, {'raw_time': [int(x) for x in d['time'][:]], 'raw_time_units': d['time'].units,
                         'raw_lev': [float(x) for x in d['lev'][:]]}
        for name, rname in VARS:
            v = d[rname]
            fill = getattr(v, '_FillValue', None)
            shp = v.shape
            res = np.empty(shp[:-2]+(46, 72), np.float32)
            for t in range(shp[0]):
                x = np.asarray(v[t], np.float64)
                assert np.isfinite(x).all() and (fill is None or not (x == fill).any()), (rname, t)
                y = np.matmul(np.matmul(wy, x), wx.T)
                y[..., 0, :] = y[..., 0, :].mean(axis=-1, keepdims=True)    # polar rows: zonal mean (Map_A2A)
                y[..., -1, :] = y[..., -1, :].mean(axis=-1, keepdims=True)
                if y.ndim == 3:
                    y = y[::-1]                                             # levels bottom-up as the official files
                res[t] = y.astype(np.float32)
            out[name] = res
            info[name] = {'raw_units': getattr(v, 'units', ''), 'raw_shape': list(shp)}
    return out, info


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def validate(raw, official, outjson):
    mine, info = remap(raw)
    res = {'addendum': 'PLANB_ADDENDUM_3_MERRA2_20260901_20261108.md', 'raw': str(raw), 'raw_sha256': sha(raw),
           'official': str(official), 'official_sha256': sha(official), 'script_sha256': sha(__file__), 'info': info, 'vars': {}}
    with nc.Dataset(official) as d:
        d.set_auto_mask(False)
        for name, _ in VARS:
            o = np.asarray(d[name][:], np.float64)
            m = mine[name].astype(np.float64)
            assert o.shape == m.shape, (name, o.shape, m.shape)
            diff = np.abs(m-o)
            r = {'max_abs_diff': float(diff.max()), 'max_abs_official': float(np.abs(o).max()),
                 'field_rel': float(diff.max()/np.abs(o).max()), 'bitwise_identical_fraction': float((m == o).mean())}
            nz = o != 0
            r['max_cell_rel'] = float((diff[nz]/np.abs(o[nz])).max())
            r['mean_cell_rel'] = float((diff[nz]/np.abs(o[nz])).mean())
            res['vars'][name] = r
    ok = all(v['field_rel'] <= TOL_FIELD for v in res['vars'].values()) and res['vars']['PS']['max_cell_rel'] <= TOL_PS_CELL
    res['gate'] = {'tol_field_rel': TOL_FIELD, 'tol_ps_cell_rel': TOL_PS_CELL, 'pass': bool(ok)}
    Path(outjson).write_text(json.dumps(res, indent=1))
    print(json.dumps({k: res['vars'][k] for k in res['vars']}, indent=1), '\nGATE', res['gate'])
    return ok


def make(raw, template, out):
    out = Path(out)
    assert not out.exists(), out
    mine, info = remap(raw)
    day = Path(raw).name.split('.')[-2]
    assert len(day) == 8 and day.isdigit()
    with nc.Dataset(template) as t, nc.Dataset(out, 'w', format='NETCDF4') as o:
        t.set_auto_mask(False)
        for k, dim in t.dimensions.items():
            o.createDimension(k, len(dim))
        for k, v in t.variables.items():
            kw = {'zlib': True, 'complevel': 5, 'shuffle': False} if v.filters().get('zlib') else {}
            if v.chunking() != 'contiguous':
                kw['chunksizes'] = v.chunking()
            fill = getattr(v, '_FillValue', None)
            w = o.createVariable(k, v.dtype, v.dimensions, fill_value=fill, **kw)
            for a in v.ncattrs():
                if a == '_FillValue':
                    continue
                val = getattr(v, a)
                if k == 'time' and a == 'units':
                    val = 'minutes since %s-%s-%s 00:00:00.0' % (day[:4], day[4:6], day[6:])
                if k == 'time' and a == 'begin_date':
                    val = day
                w.setncattr(a, val)
            if k in ('time', 'lev', 'lat', 'lon'):
                w[:] = t[k][:]
            else:
                w[:] = mine[k]
        for a in t.ncattrs():
            val = getattr(t, a)
            if a in ('Start_Date', 'End_Date'):
                val = day
            if a in ('History', 'ProductionDateTime', 'ModificationDateTime'):
                val = ('LOCAL FILE, NOT an official GEOS-Chem file: generated 2026-11-08 by planb/met_local/make_i3_4x5.py '
                       '(sha %s) from GES DISC %s (version 2: first-order conservative regridding, levels bottom-up, polar zonal means; PLANB_ADDENDUM_3a)' % (sha(__file__)[:12], Path(raw).name))
            o.setncattr(a, val)
    assert info['raw_time'] == [0, 180, 360, 540, 720, 900, 1080, 1260], info['raw_time']
    print(json.dumps({'out': str(out), 'sha256': sha(out), 'size': out.stat().st_size}))


if __name__ == '__main__':
    if sys.argv[1] == '--validate':
        sys.exit(0 if validate(*sys.argv[2:5]) else 1)
    elif sys.argv[1] == '--make':
        make(*sys.argv[2:5])
    else:
        raise SystemExit(__doc__)
