#!/usr/bin/env python3
"""Extra descriptive check following r3_era5_gpcp_overlap.py (not pre-specified): is the 2026-01..06 ERA5T-minus-GPCP EQAS anomaly
difference unusual? Monthly difference statistics 1991-2025, yearly mean difference, and the ERA5-on-GPCP anomaly slope.
Output analysis/r3_era5_gpcp_diff.json. Usage: python3 -B r3_era5_gpcp_diff.py
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import enso_io as io  # noqa: E402
import r3_fire_peat_era5 as r  # noqa: E402
from r3_era5_gpcp_overlap import anomalies  # noqa: E402

OUT = io.ROOT/'analysis/r3_era5_gpcp_diff.json'


def main():
    assert not OUT.exists(), OUT
    with r.NC(io.path('gfed5.1_ecosystem', 'GFED5.1_ecosystem_2015.nc')) as f:
        mask = f.read('basis_regions') == r.EQAS
        lat0, lon0 = f.read('lat'), f.read('lon')
    e, _ = r.era5_series(mask, lat0, lon0)
    g, _ = r.gpcp_series(mask, lat0, lon0)
    ea, ga = anomalies(e), anomalies(g)
    keys = sorted(k for k in ea if k in ga)
    d = {k: ea[k]-ga[k] for k in keys}
    hist = [k for k in keys if k[0] <= 2025]
    sd = float(np.std([d[k] for k in hist], ddof=1))
    x, y = np.array([ga[k] for k in hist]), np.array([ea[k] for k in hist])
    slope = float(np.polyfit(x, y, 1)[0])
    yearly = {yy: float(np.mean([d[k] for k in keys if k[0] == yy and k[1] <= 6])) for yy in range(1991, 2027)}
    hist_yearly = [yearly[yy] for yy in range(1991, 2026)]
    res = {'script_sha256': io.sha(Path(__file__).resolve()), 'label': 'extra descriptive check, not pre-specified',
           'sd_monthly_diff_1991_2025': sd, 'slope_era5_on_gpcp_anom_1991_2025': slope,
           'diff_2026_z': {'%d-%02d' % k: d[k]/sd for k in keys if k[0] == 2026},
           'jan_jun_mean_diff_by_year': yearly,
           'jan_jun_mean_diff_2026_rank_driest_of_36': int(1+sum(v < yearly[2026] for v in hist_yearly)),
           'jan_jun_mean_diff_sd_1991_2025': float(np.std(hist_yearly, ddof=1)),
           'era5_jas_2026_scaled_by_jan_jun_ratio': None, 'inputs_sha256': io.USED}
    s_e = sum(ea[(2026, m)] for m in range(1, 7))
    s_g = sum(ga[(2026, m)] for m in range(1, 7))
    res['jan_jun_2026_sum_anom'] = {'era5': s_e, 'gpcp': s_g, 'ratio': s_e/s_g}
    OUT.write_text(json.dumps(res, indent=1, default=float))
    print(json.dumps({k: v for k, v in res.items() if k not in ('inputs_sha256', 'jan_jun_mean_diff_by_year')}, indent=1,
                     default=lambda v: round(float(v), 3)))
    print({k: round(v, 2) for k, v in yearly.items() if k >= 2014 or abs(v) > 0.4})


if __name__ == '__main__':
    main()
