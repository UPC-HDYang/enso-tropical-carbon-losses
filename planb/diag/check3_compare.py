#!/usr/bin/env python3
"""PLANB_ADDENDUM_1 section 3 (written before the rerun). Read-only.
P2 (decides): the monthly HEMCO diagnostics of the segB rerun (2023-09, 2023-10) vs the segA files of m09 and m10, fields
EmisCO2_<8 categories> and EmisCO2_Total: max cell relative difference <= 1e-6 and global relative difference <= 1e-6 for every
field and both months -> 'hypothesis holds', else 'hypothesis rejected'. Bitwise-identical cell fractions are reported.
P1 (reported only): rerun restart 2023-11-01 vs production m08 restart, every SpeciesRst_CO2* field, bitwise.
Output planb/diag/check3_result.json. Usage: python3 -B check3_compare.py
"""

from pathlib import Path
import os
RELEASE_ROOT = Path(__file__).resolve().parents[2]
RELEASE_MODEL_ROOT = Path(os.environ.get("GCB2D_ROOT", RELEASE_ROOT / "external" / "gcb2d"))

import json
import os
import sys
from pathlib import Path

os.environ['GCB_YEAR'] = '2023'
sys.path.insert(0, str(RELEASE_ROOT / 'planb/code'))
import numpy as np  # noqa: E402

import my_prior_inputs as mp  # noqa: E402

pm, NC = mp.pm, mp.pc.NC
R = Path(str(RELEASE_MODEL_ROOT / 'rundirs'))
D = R/'pbdiag_check3_fy2023_m08segB_20261107'
PROD = 'fy2023_K11_prod_20261106_m%02d'
FIELDS = ['EmisCO2_'+c for c in pm.CATS+['Total']]
TOL = 1e-6


def units(path):
    with NC(str(path)) as n:
        return n.attr('units', 'time')


def compare(f_new, f_ref):
    out = {'new': str(f_new), 'ref': str(f_ref)}
    with NC(str(f_new)) as a, NC(str(f_ref)) as b:
        area = b.read('AREA').astype(float)
        assert np.array_equal(area, a.read('AREA').astype(float))
        for v in FIELDS:
            x, y = a.read(v).astype(float), b.read(v).astype(float)
            assert x.shape == y.shape, (v, x.shape, y.shape)
            d = abs(x-y)
            nz = y != 0
            xs = x[0].sum(axis=0) if x.ndim == 4 else x[0]
            ys = y[0].sum(axis=0) if y.ndim == 4 else y[0]
            gx, gy = float((xs*area).sum()), float((ys*area).sum())
            out[v] = {'bitwise_identical_fraction': float((x == y).mean()),
                      'max_cell_rel': float((d[nz]/abs(y[nz])).max()) if nz.any() else 0.,
                      'ref_zero_new_nonzero': int(((~nz) & (d > 0)).sum()),
                      'global_rel': abs(gx-gy)/abs(gy) if gy != 0 else (0. if gx == 0 else float('inf'))}
    return out


def restart_compare():
    a, b = D/'Restarts/GEOSChem.Restart.20231101_0000z.nc4', R/(PROD % 8)/'Restarts/GEOSChem.Restart.20231101_0000z.nc4'
    names = ['SpeciesRst_CO2']+['SpeciesRst_CO2R%02d' % k for k in range(1, 12)]
    res = {}
    with NC(str(a)) as x, NC(str(b)) as y:
        for v in names:
            if not (x.has(v) and y.has(v)):
                res[v] = 'missing'
                continue
            p, q = x.read(v), y.read(v)
            res[v] = {'bitwise_identical': bool(np.array_equal(p, q)),
                      'max_abs_diff': float(abs(p.astype(float)-q.astype(float)).max())}
    return res


def main():
    assert (D/'status').read_text().strip() == 'OK', 'rerun not OK'
    files = sorted((D/'OutputDir').glob('HEMCO_diagnostics.*.nc'))   # names are time stamps: sorted = written order
    want = (9, 10)
    out = {'addendum': 'PLANB_ADDENDUM_1_CHECK3_20261107.md', 'files_found': [f.name for f in files],
           'time_units_found': [units(f) for f in files], 'months': {}}
    ok = len(files) == 2
    out['two_monthly_files'] = ok
    if ok:
        for m, f in zip(want, files):
            ref = R/(PROD % m)/'OutputDir'/('HEMCO_diagnostics.2023%02d010000.nc' % m)
            assert units(ref) == 'hours since 2023-%02d-01 00:00:00 GMT' % m
            out['months'][m] = compare(f, ref)
        worst_cell = max(out['months'][m][v]['max_cell_rel'] for m in want for v in FIELDS)
        worst_glob = max(out['months'][m][v]['global_rel'] for m in want for v in FIELDS)
        zero_mm = sum(out['months'][m][v]['ref_zero_new_nonzero'] for m in want for v in FIELDS)
        out['P2'] = {'max_cell_rel': worst_cell, 'max_global_rel': worst_glob, 'ref_zero_new_nonzero': zero_mm,
                     'all_bitwise_identical': all(out['months'][m][v]['bitwise_identical_fraction'] == 1. for m in want for v in FIELDS),
                     'verdict': 'hypothesis holds' if (worst_cell <= TOL and worst_glob <= TOL and zero_mm == 0) else 'hypothesis rejected'}
    else:
        out['P2'] = {'verdict': 'not evaluable: monthly files missing'}
    out['P1_restart'] = restart_compare()
    p = Path(str(RELEASE_ROOT / 'planb/diag/check3_result.json'))
    p.write_text(json.dumps(out, indent=1))
    print(json.dumps({'P2': out['P2'], 'P1_restart_all_identical': all(isinstance(r, dict) and r['bitwise_identical']
                                                                         for r in out['P1_restart'].values())}, indent=1))


if __name__ == '__main__':
    main()
