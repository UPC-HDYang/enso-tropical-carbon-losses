#!/usr/bin/env python3
"""Extra descriptive check (not in ADDENDUM_7, decided after its results): do ERA5T 2026 EQAS precipitation anomalies track GPCP in
the months both have (2026-01..06)? Monthly anomalies vs the 1991-2020 calendar-month means, same EQAS weights as r3_fire_peat_era5.py.
Output analysis/r3_era5_gpcp_overlap.json. Usage: python3 -B r3_era5_gpcp_overlap.py
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import enso_io as io  # noqa: E402
import r3_fire_peat_era5 as r  # noqa: E402

OUT = io.ROOT/'analysis/r3_era5_gpcp_overlap.json'


def anomalies(s):
    clim = {m: np.mean([s[(y, m)] for y in range(1991, 2021)]) for m in range(1, 13)}
    return {k: v-clim[k[1]] for k, v in s.items()}


def main():
    assert not OUT.exists(), OUT
    with r.NC(io.path('gfed5.1_ecosystem', 'GFED5.1_ecosystem_2015.nc')) as f:
        mask = f.read('basis_regions') == r.EQAS
        lat0, lon0 = f.read('lat'), f.read('lon')
    e, _ = r.era5_series(mask, lat0, lon0)
    g, _ = r.gpcp_series(mask, lat0, lon0)
    ea, ga = anomalies(e), anomalies(g)
    hist = [k for k in ea if k in ga and 1991 <= k[0] <= 2025]
    both26 = sorted(k for k in ea if k in ga and k[0] == 2026)
    res = {'script_sha256': io.sha(Path(__file__).resolve()), 'label': 'extra descriptive check, not pre-specified',
           'r_monthly_anom_1991_2025': float(np.corrcoef([ea[k] for k in hist], [ga[k] for k in hist])[0, 1]), 'n_months': len(hist),
           'overlap_2026_mm_per_day': {'%d-%02d' % k: {'era5': ea[k], 'gpcp': ga[k]} for k in both26},
           'era5_2026_jul_sep_anom_mm_per_day': {'2026-%02d' % m: ea[(2026, m)] for m in (7, 8, 9)},
           'era5_2015_jul_oct_anom_mm_per_day': {'2015-%02d' % m: ea[(2015, m)] for m in (7, 8, 9, 10)},
           'era5_1997_jul_oct_anom_mm_per_day': {'1997-%02d' % m: ea[(1997, m)] for m in (7, 8, 9, 10)},
           'inputs_sha256': io.USED}
    OUT.write_text(json.dumps(res, indent=1, default=float))
    print(json.dumps({k: v for k, v in res.items() if k != 'inputs_sha256'}, indent=1, default=lambda x: round(float(x), 3)))


if __name__ == '__main__':
    main()
