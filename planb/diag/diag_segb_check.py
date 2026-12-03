#!/usr/bin/env python3
"""Post-hoc diagnostic, NOT pre-specified (written 2026-11-07 after the 2023 failure of PRIOR_MEAN_DESIGN check 3).
Read-only. For one year: per pulse month M (2..11) and category, the check-3 statistic (segB global value of rundir
m(M-1) vs the seconds-weighted segA values of mM and m(M+1)), the gridwise L1 share, and where the gridwise
difference sits (share of L1 in the 10 largest cells; location of the largest cell).
Same reader and files as my_prior_inputs.production_prior. Output diag/segb_check_<Y>.json.
Usage: GCB_YEAR=Y python3 -B diag_segb_check.py
"""

from pathlib import Path
RELEASE_ROOT = Path(__file__).resolve().parents[2]

import json
import sys
from pathlib import Path

sys.path.insert(0, str(RELEASE_ROOT / 'planb/code'))
import numpy as np  # noqa: E402

import my_prior_inputs as mp  # noqa: E402

pm, Y = mp.pm, mp.Y
TOPN = 10


def main():
    rates_by_month = {}
    for m in range(1, 13):
        area, rates, pulses, tu = pm.read_hemco(mp.HEMCO % (m, m))
        rates_by_month[m] = rates
    with pm.pc.NC(mp.HEMCO % (1, 1)) as n:
        lat, lon = n.read('lat'), n.read('lon')
    rows = []
    for M in range(2, 12):
        area, rates, pulses, tu = pm.read_hemco(mp.HEMCO % (M-1, M))
        s1, s2 = mp.SEC[M-1], mp.SEC[M]
        for c in pm.CATS:
            exp = (s1*rates_by_month[M][c]+s2*rates_by_month[M+1][c])/(s1+s2)
            gross = float((abs(exp)*area).sum())
            if gross == 0:
                continue
            g_b, g_e = float((rates[c]*area).sum()), float((exp*area).sum())
            d = (rates[c].astype(float)-exp)*area
            l1 = float(abs(d).sum())
            flat = np.sort(abs(d).ravel())[::-1]
            i, j = np.unravel_index(int(np.argmax(abs(d))), d.shape)
            with np.errstate(divide='ignore', invalid='ignore'):
                cell_rel = abs(d[i, j])/float(abs(exp[i, j])*area[i, j]) if exp[i, j] != 0 else None
            rows.append({'M': M, 'cat': c, 'global_rel': abs(g_b-g_e)/abs(g_e), 'global_signed_rel': (g_b-g_e)/abs(g_e),
                         'global_PgC_yr': g_e*mp.SEC_YEAR*pm.C_PER_CO2/1e12,
                         'net_over_gross': abs(g_e)/gross, 'L1_rel': l1/gross,
                         'top%d_share_of_L1' % TOPN: float(flat[:TOPN].sum()/l1) if l1 > 0 else None,
                         'max_cell': [float(lat[i]), float(lon[j])], 'max_cell_rel': cell_rel,
                         'n_cells_nonzero': int((exp != 0).sum())})
    rows.sort(key=lambda r: -r['global_rel'])
    by_cat = {}
    for r in rows:
        if r['cat'] not in by_cat:
            by_cat[r['cat']] = {k: r[k] for k in ('M', 'global_rel', 'L1_rel', 'net_over_gross', 'global_PgC_yr')}
    out = {'year': Y, 'note': 'post-hoc diagnostic, not pre-specified; design check 3 threshold 1e-5 on global_rel',
           'max_global_rel': rows[0]['global_rel'], 'n_over_1e-5': sum(r['global_rel'] >= 1e-5 for r in rows),
           'worst_per_category': by_cat, 'top10': rows[:10], 'rows': rows}
    p = Path(str(RELEASE_ROOT / 'planb/diag/segb_check_%d.json') % Y)
    p.write_text(json.dumps(out, indent=1))
    print(json.dumps({k: out[k] for k in ('year', 'max_global_rel', 'n_over_1e-5', 'worst_per_category')}, indent=1))
    for r in rows[:6]:
        print(json.dumps(r))


if __name__ == '__main__':
    main()
