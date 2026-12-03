#!/usr/bin/env python3
"""PLANB_ADDENDUM_2 (sha 1a3b420e) section 4: 2026 analysis = T configuration of pb_tconf.py for 2026 (its helper functions are
imported unchanged) with the prior of pb_prior_2026.py (y2026/prior_inputs_planb.json), plus the holdout evaluation over the months
with data (ObsPack holdout sites 1-4, TCCON 1-5, OCO-2 evaluation groups 1-8) and the B0 - A0 contrasts.
obspack_rows_m / tccon_rows_m are generated from fy_joint_eval.obspack_rows / tccon_rows by one counted replacement (month list).
--gate (YEAR 2024): obspack_rows_m(split, 1-12) and tccon_rows_m(1-12) must equal the frozen functions bitwise ->
planb/gates/rows2026_gate_2024.json. Output planb/tconf/tconf_2026.json. Usage: GCB_YEAR=Y python3 -B pb_tconf_2026.py [--gate]
"""

from pathlib import Path
RELEASE_ROOT = Path(__file__).resolve().parents[2]

import os

for _v in ('OMP_NUM_THREADS', 'FLEXIBLAS_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ.setdefault(_v, '4')

import inspect  # noqa: E402
import json  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

import pb_tconf as tc  # noqa: E402  (GCB_YEAR selects the year; plan B code directory for 2024 and 2026)

ma, cfg, fj, pu, qi = tc.ma, tc.cfg, tc.fj, tc.pu, tc.qi
fe, ca = ma.fe, ma.ca
GATE = tc.PB/'gates/rows2026_gate_2024.json'


def generated(fn, old='    for m in range(1, 13):\n', new='    for m in MONTHS_:\n'):
    src = inspect.getsource(fn)
    assert src.count(old) == 1, fn.__name__
    src = src.replace(old, new).replace('def %s(' % fn.__name__, 'def %s_m(MONTHS_, ' % fn.__name__, 1)
    src = src.replace('def tccon_rows_m(MONTHS_, )', 'def tccon_rows_m(MONTHS_)')
    ns = {}
    exec(compile(src, fe.__file__+':%s[months]' % fn.__name__, 'exec'), fe.__dict__, ns)
    return ns[fn.__name__+'_m']


def gate():
    assert tc.Y == 2024
    split = json.loads((cfg.OUT/'holdout_split.json').read_text())['sites']
    o1, o2 = fe.obspack_rows(split), generated(fe.obspack_rows)(range(1, 13), split)
    t1, t2 = fe.tccon_rows(), generated(fe.tccon_rows)(range(1, 13))
    res = {'obspack_rows_identical': set(o1) == set(o2) and all(np.array_equal(o1[k], o2[k]) for k in o1),
           'tccon_rows_identical': set(t1) == set(t2) and all(np.array_equal(t1[k], t2[k]) for k in t1),
           'script_sha256': tc.sha(Path(__file__).resolve())}
    res['gate_pass'] = res['obspack_rows_identical'] and res['tccon_rows_identical']
    GATE.write_text(json.dumps(res, indent=1))
    print(json.dumps(res))
    return res['gate_pass']


def main():
    t0 = time.time()
    assert tc.Y == 2026 and not tc.FULL and json.loads(GATE.read_text())['gate_pass']
    assert tc.sha(Path(str(RELEASE_ROOT / 'docs/PLANB_ADDENDUM_2_2026_20261108.md'))) == tc.ADD2_SHA
    out_path = tc.OUT
    assert not out_path.exists(), out_path
    pin_path = cfg.OUT/'prior_inputs_planb.json'
    pin = json.loads(pin_path.read_text())
    pgc = np.array(pin['pulse_PgC'])
    land = np.array(pin['production_prior_monthly_land_by_region_PgC'])
    split = json.loads((cfg.OUT/'holdout_split.json').read_text())['sites']
    full_units = [ma.oco_month(m, 'fit') for m in tc.OCO_MONTHS]
    ind_full = tc.og_ind_masks(full_units)
    keeps = [~np.isin(u['day'], tc.DROP_DAYS.get(u['month'], ())) for u in full_units]
    units = [tc.subset(u, k) for u, k in zip(full_units, keeps)]
    ind = [i[k] for i, k in zip(ind_full, keeps)]
    parts = [tc.subset(u, ~i) for u, i in zip(units, ind)]
    obs_units = [fj.obspack_month(m, split, 'fit') for m in tc.OBS_MONTHS]
    n = {'oco_all': [len(u['r']) for u in units], 'oco_dropped_days': [int((~k).sum()) for k in keeps],
         'OGind': [int(i.sum()) for i in ind], 'obspack': [len(u['r']) for u in obs_units]}
    grams = {}
    for name, us, kind in (('oco_all', units, 'oco'), ('oco_noOGind', parts, 'oco'), ('obs', obs_units, 'obs')):
        g = fj.gram(ma.nonempty(us), kind, 'main')
        grams[name] = {'HH': g['HH'], 'Hd': g['Hd'], 'dd': np.array(g['dd'])}
    del full_units, units, parts, obs_units
    sets = {'obs': generated(fe.obspack_rows)(range(1, 5), split), 'tc': generated(fe.tccon_rows)(range(1, 6)),
            'oco': ma.nonempty([ma.oco_month(m, 'eval') for m in tc.OCO_MONTHS])}
    Bt = qi.nuisance_cov(qi.flux_cov(pgc, 'ind010'))
    runs, states, qres = {}, {}, {}
    for c, kinds in tc.CONFIGS.items():
        og = grams['oco_noOGind' if c == 'noOGind' else 'oco_all']
        arr = {'gram_oco_main_'+k: og[k] for k in ('HH', 'Hd', 'dd')}
        arr.update({'gram_obs_main_'+k: grams['obs'][k] for k in ('HH', 'Hd', 'dd')})
        runs[c], states[c], qres[c] = {}, {}, {}
        for name, est in (('A0', np.arange(tc.IB, tc.NS)), ('B0', np.arange(tc.NS))):
            m, P, rel_alt, jobs, G, y = pu.solve(arr, 'main', kinds, Bt, np.zeros(tc.NS), est)
            hold, q = pu.holdout(m, sets['obs'], sets['tc'], sets['oco'])
            runs[c][name] = {'alt_form_rel': rel_alt, 'holdout': hold, 'windows': tc.windows(m, P, pgc, land)}
            states[c][name], qres[c][name] = m, q
    contrasts = {'%s_B0_minus_A0' % c: ca.contrast(sets, qres[c]['B0'], states[c]['B0'], sets, qres[c]['A0'], states[c]['A0'])
                 for c in tc.CONFIGS}
    contrasts['B0_noOGind_minus_all'] = ca.contrast(sets, qres['noOGind']['B0'], states['noOGind']['B0'], sets, qres['all']['B0'],
                                                    states['all']['B0'])
    out = {'year': 2026, 'addendum2_sha256': tc.ADD2_SHA, 'script_sha256': tc.sha(Path(__file__).resolve()),
           'pb_tconf_sha256': tc.sha(tc.__file__), 'prior_inputs': str(pin_path), 'prior_inputs_sha256': tc.sha(pin_path),
           'oco_months': tc.OCO_MONTHS, 'obspack_months': tc.OBS_MONTHS, 'holdout_months': {'obspack': [1, 2, 3, 4], 'tccon': [1, 2, 3, 4, 5],
           'oco_eval': tc.OCO_MONTHS}, 'labels_sha256': tc.sha(tc.LABELS), 'regions': fj.REGIONS+['tropical_land'], 'n_units': n,
           'runs': runs, 'contrasts': contrasts, 'wall_s': time.time()-t0}
    out_path.write_text(json.dumps(out, indent=1, default=float))
    print(json.dumps({'year': 2026, 'TA_B0': {c: [round(runs[c]['B0']['windows'][w]['rate_PgC_yr'][tc.TA], 4) for w in tc.WINDOWS]
                                              for c in tc.CONFIGS}, 'wall_s': round(out['wall_s'], 1)}))


if __name__ == '__main__':
    if '--gate' in sys.argv:
        sys.exit(0 if gate() else 1)
    main()
