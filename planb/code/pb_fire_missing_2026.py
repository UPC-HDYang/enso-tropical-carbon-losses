#!/usr/bin/env python3
"""PLANB_ADDENDUM_2 (sha 1a3b420e) section 4: fire missing from the 2026 prior (the prior repeats 2025, GFED4.1s), described with
GFED5.1NRT: Jan-Aug 2026 (daily files) minus Jan-Aug 2025 (monthly files), per TransCom region (Remap13 of split_lib, the same
regridding as addendum 8) and the tropical-land sum, in PgC and as Jan-Aug mean rate (PgC/yr). GFED5 scale (GFED5 > GFED4.1s), so
this describes the missing anomaly, not the prior itself. Read-only. Output planb/tconf/fire_missing_2026.json.
Usage: python3 -B pb_fire_missing_2026.py
"""

from pathlib import Path
RELEASE_ROOT = Path(__file__).resolve().parents[2]

import datetime as dt
import hashlib
import json
import sys
from pathlib import Path

sys.path.insert(0, str(RELEASE_ROOT / 'code'))
import numpy as np  # noqa: E402

import enso_io as io  # noqa: E402
import split_lib as sl  # noqa: E402
from split_lib import NC  # noqa: E402

OUT = Path(str(RELEASE_ROOT / 'planb/tconf/fire_missing_2026.json'))
TROP = ['SA_tropical', 'N_Africa', 'S_Africa', 'Trop_Asia']


def main():
    assert not OUT.exists()
    reg0, le, oe, lat0, _ = sl.gfed_grid()
    r4 = sl.Remap13(le, oe)
    names = sl.NAMES13
    y25 = np.zeros(len(names))
    for m in range(1, 9):
        with NC(io.path('gfed5.1nrt_monthly_eco_cmb', 'GFED5NRTeco_CMB_2025-%02d.nc' % m)) as f:
            assert np.allclose(f.read('lat'), lat0)
            e = np.nan_to_num(f.read('EM'))[0].sum(axis=0)*1e-15
        y25 += r4.regions(e)[0]
    y26, missing, n = np.zeros(len(names)), [], 0
    d = dt.date(2026, 1, 1)
    while d <= dt.date(2026, 8, 31):
        try:
            p = io.path('gfed5.1nrt_2026_daily', 'GFED5NRTeco_CMB_%s.nc' % d.isoformat())
        except KeyError:
            missing.append(d.isoformat())
            d += dt.timedelta(days=1)
            continue
        with NC(p) as f:
            if d.day == 1:
                assert np.allclose(f.read('lat'), lat0)
            e = np.nan_to_num(f.read('EM'))[:, 0].sum(axis=0)*1e-15
        y26 += r4.regions(e)[0]
        n += 1
        d += dt.timedelta(days=1)
    fac = 365./243.
    diff = y26-y25
    out = {'addendum2_sha256': '1a3b420e44115f4f9c6d8cc3557f3afe973c08d92452c1059b7dfa7e95590af2',
           'script_sha256': hashlib.sha256(Path(__file__).resolve().read_bytes()).hexdigest(), 'regions': names,
           'days_2026_used': n, 'missing_days_2026': missing,
           'jan_aug_2025_PgC': dict(zip(names, y25.tolist())), 'jan_aug_2026_PgC': dict(zip(names, y26.tolist())),
           'diff_2026_minus_2025_PgC': dict(zip(names, diff.tolist())),
           'diff_rate_PgC_yr': dict(zip(names, (diff*fac).tolist())),
           'tropical_land_diff_PgC': float(sum(diff[names.index(r)] for r in TROP)),
           'tropical_land_diff_rate_PgC_yr': float(sum(diff[names.index(r)] for r in TROP)*fac)}
    OUT.write_text(json.dumps(out, indent=1))
    print(json.dumps({k: out[k] for k in ('days_2026_used', 'missing_days_2026', 'tropical_land_diff_PgC', 'tropical_land_diff_rate_PgC_yr')}))
    print({r: round(out['diff_rate_PgC_yr'][r], 3) for r in TROP+['TA_EQAS_part']})


if __name__ == '__main__':
    main()
