#!/usr/bin/env python3
"""PLANB_ADDENDUM_2 (sha 1a3b420e) section 4, descriptive (no verdict): 2026 vs the El Nino onset years 2015 and 2023 under the
same data availability (T configuration, tconf_<Y>.json). Main quantity: Trop-Asia flux difference all - noOGind (Jan-Aug, Jul-Aug);
also anomalies vs the 2017/2018/2020 T mean for both configurations and |difference| / |anomaly(all)|, the four tropical regions and
the tropical-land sum, the 2026 holdout contrasts, the fire missing from the 2026 prior (fire_missing_2026.json) and, as context, the
post-hoc truncation diagnostic (trunc_<Y>.json: full-year minus T window values). Labels: 2023 NOT pre-specified (addendum 1);
2026 interpolation end point of 08-31 21-24 UTC from a local MERRA-2 file (addendum 3a). Output planb/tconf/compare_2026.json.
Usage: python3 -B pb_compare_2026.py
"""

from pathlib import Path
RELEASE_ROOT = Path(__file__).resolve().parents[2]

import hashlib
import json
from pathlib import Path

import numpy as np

D = Path(str(RELEASE_ROOT / 'planb/tconf'))
YEARS, BASE, EV = (2015, 2017, 2018, 2020, 2023, 2024, 2026), (2017, 2018, 2020), (2015, 2023, 2026)
IDX = {'SA_tropical': 2, 'N_Africa': 4, 'S_Africa': 5, 'Trop_Asia': 8, 'tropical_land': 11}
WIN = ('Jan_Aug', 'Jul_Aug')


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def main():
    out_path = D/'compare_2026.json'
    assert not out_path.exists()
    T = {y: json.loads((D/('tconf_%d.json' % y)).read_text()) for y in YEARS}
    rate = {(y, c, w): np.array(T[y]['runs'][c]['B0']['windows'][w]['rate_PgC_yr']) for y in YEARS for c in ('all', 'noOGind')
            for w in WIN}
    sd = {(y, w): np.array(T[y]['runs']['all']['B0']['windows'][w]['increment_sd_PgC_yr']) for y in YEARS for w in WIN}
    res = {'labels': {'2023': 'NOT pre-specified (PLANB_ADDENDUM_1)', '2026': 'last 3 h of 08-31 interpolated to a local MERRA-2 file (PLANB_ADDENDUM_3a)'},
           'windows': {}}
    for w in WIN:
        base = {c: np.mean([rate[(y, c, w)] for y in BASE], axis=0) for c in ('all', 'noOGind')}
        r = {'baseline_mean_PgC_yr': {c: {k: float(base[c][i]) for k, i in IDX.items()} for c in base}}
        for y in EV:
            a = {c: rate[(y, c, w)]-base[c] for c in base}
            d_level = float(rate[(y, 'all', w)][8]-rate[(y, 'noOGind', w)][8])
            d_anom = float(a['all'][8]-a['noOGind'][8])
            r[str(y)] = {'TA_level_all_minus_noOGind_PgC_yr': d_level,
                         'TA_anomaly_PgC_yr': {c: float(a[c][8]) for c in a},
                         'TA_anomaly_diff_all_minus_noOGind': d_anom,
                         'TA_ratio_absdiff_over_absanom_all': abs(d_anom)/abs(float(a['all'][8])) if a['all'][8] != 0 else None,
                         'anomaly_all_PgC_yr': {k: float(a['all'][i]) for k, i in IDX.items()},
                         'anomaly_noOGind_PgC_yr': {k: float(a['noOGind'][i]) for k, i in IDX.items()},
                         'increment_sd_all_PgC_yr': {k: float(sd[(y, w)][i]) for k, i in IDX.items()}}
        res['windows'][w] = r
    res['holdout_2026'] = {k: {g: {q: v[q] for q in ('n_sites', 'mean_site_rmse_difference', 'ci95', 'frac_sites_better')}
                               for g, v in c.items() if isinstance(v, dict) and 'mean_site_rmse_difference' in v}
                           for k, c in T[2026]['contrasts'].items()}
    fm = json.loads((D/'fire_missing_2026.json').read_text())
    res['fire_missing_from_2026_prior_GFED5_rate_PgC_yr'] = {k: fm['diff_rate_PgC_yr'][k] for k in ('SA_tropical', 'N_Africa', 'S_Africa', 'Trop_Asia', 'TA_EQAS_part')}
    res['fire_missing_from_2026_prior_GFED5_rate_PgC_yr']['tropical_land'] = fm['tropical_land_diff_rate_PgC_yr']
    tr = {}
    for y in (2015, 2017, 2018, 2020, 2023, 2024):
        f = json.loads((D/('trunc_%d.json' % y)).read_text())
        tr[str(y)] = {w: {k: float(np.array(T[y]['runs']['all']['B0']['windows'][w]['rate_PgC_yr'])[i]
                                   - np.array(f['runs']['all']['B0']['windows'][w]['rate_PgC_yr'])[i]) for k, i in IDX.items()} for w in WIN}
    res['context_post_hoc_truncation_T_minus_full_PgC_yr'] = tr
    res['inputs_sha256'] = {p.name: sha(p) for p in sorted(D.glob('tconf_20??.json'))+[D/'fire_missing_2026.json']}
    res['script_sha256'] = sha(Path(__file__).resolve())
    out_path.write_text(json.dumps(res, indent=1))
    for w in WIN:
        print(w, json.dumps({y: res['windows'][w][str(y)]['TA_level_all_minus_noOGind_PgC_yr'] for y in EV}),
              json.dumps({y: res['windows'][w][str(y)]['anomaly_all_PgC_yr'] for y in EV}))


if __name__ == '__main__':
    main()
