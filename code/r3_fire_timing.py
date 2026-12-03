#!/usr/bin/env python3
"""Extra descriptive figure input for the stage report (not pre-specified): monthly Equatorial-Asia (GFED basis region 13) fire carbon
in 1997 (GFED5.1 monthly 1 deg x EQAS share of the 16 quarter-degree cells), 2006/2015/2019 (GFED5.1 ecosystem 0.25 deg), 2023
(GFED5.1NRT monthly), 2026 (GFED5.1NRT daily, 1 Jan - 3 Nov; Nov = 1-3 Nov only), plus the 2026 daily series from 1 Aug, to show
the season timing and whether the 2026 lower bound is near complete. Output analysis/r3_fire_timing.json.
Usage: python3 -B r3_fire_timing.py
"""

from pathlib import Path
import os
RELEASE_ROOT = Path(__file__).resolve().parents[1]
RELEASE_MODEL_ROOT = Path(os.environ.get("GCB2D_ROOT", RELEASE_ROOT / "external" / "gcb2d"))

import datetime as dt
import json
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import enso_io as io  # noqa: E402

sys.path.insert(0, str(RELEASE_MODEL_ROOT / 'science_restart_20260929/main_line/holdout_201808'))
from ncreader import NC  # noqa: E402

OUT = io.ROOT/'analysis/r3_fire_timing.json'
EQAS = 13


def main():
    assert not OUT.exists(), OUT
    with NC(io.path('gfed5.1_ecosystem', 'GFED5.1_ecosystem_2015.nc')) as f:
        mask = f.read('basis_regions') == EQAS
        lat0 = f.read('lat')
    rr, cc = np.where(mask)
    r0, r1, c0, c1 = rr.min(), rr.max()+1, cc.min(), cc.max()+1
    m = mask[r0:r1, c0:c1]
    res = {'script_sha256': io.sha(Path(__file__).resolve()), 'label': 'extra descriptive, not pre-specified', 'monthly_TgC': {}}
    frac1 = mask.reshape(180, 4, 360, 4).mean(axis=(1, 3))
    with NC(io.path('gfed5.1_monthly', 'GFED5.1_monthly_1997.nc')) as f:
        assert np.allclose(f.read('lat'), lat0.reshape(180, 4).mean(axis=1))
        c = f.read('C')
    res['monthly_TgC'][1997] = [float(np.nansum(c[k]*frac1)/1e12) for k in range(12)]
    for y in (2006, 2015, 2019):
        with NC(io.path('gfed5.1_ecosystem', 'GFED5.1_ecosystem_%d.nc' % y)) as f:
            c = f.read('carbon_emissions', start=(0, r0, c0), count=(12, r1-r0, c1-c0))
        res['monthly_TgC'][y] = [float(np.nansum(c[k][m])/1e12) for k in range(12)]
    out = []
    for k in range(1, 13):
        with NC(io.path('gfed5.1nrt_monthly_eco_cmb', 'GFED5NRTeco_CMB_2023-%02d.nc' % k)) as f:
            e = f.read('EM', start=(0, 0, r0, c0), count=(1, 16, r1-r0, c1-c0))[0]
        out.append(float(np.nansum(e[:, m])/1e12))
    res['monthly_TgC'][2023] = out
    mon, daily, missing = [0.]*12, {}, []
    d = dt.date(2026, 1, 1)
    while d <= dt.date(2026, 11, 3):
        try:
            p = io.path('gfed5.1nrt_2026_daily', 'GFED5NRTeco_CMB_%s.nc' % d.isoformat())
        except KeyError:
            missing.append(d.isoformat())
            d += dt.timedelta(days=1)
            continue
        with NC(p) as f:
            if d.day == 1:
                assert np.allclose(f.read('lat'), lat0)
            e = f.read('EM', start=(0, 0, r0, c0), count=(16, 1, r1-r0, c1-c0))[:, 0]
        v = float(np.nansum(e[:, m])/1e12)
        mon[d.month-1] += v
        if d >= dt.date(2026, 8, 1):
            daily[d.isoformat()] = v
        d += dt.timedelta(days=1)
    res['monthly_TgC'][2026] = mon
    res['daily_2026_TgC'] = daily
    res['missing_days_2026'] = missing
    res['annual_TgC'] = {y: float(sum(v)) for y, v in res['monthly_TgC'].items()}
    res['share_jul_oct'] = {y: float(sum(v[6:10])/sum(v)) for y, v in res['monthly_TgC'].items()}
    res['inputs_sha256'] = io.USED
    OUT.write_text(json.dumps(res, indent=1, default=float))
    for y, v in res['monthly_TgC'].items():
        print(y, 'annual %.1f' % sum(v), ' '.join('%.1f' % x for x in v))
    days = sorted(daily)
    print('2026 last 14 days', [(k[5:], round(daily[k], 2)) for k in days[-14:]], 'missing', missing)


if __name__ == '__main__':
    main()
