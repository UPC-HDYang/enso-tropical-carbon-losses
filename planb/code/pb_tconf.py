#!/usr/bin/env python3
"""PLANB_ADDENDUM_2 (sha 1a3b420e) section 4: "T configuration" (2026 data availability) for one year, read-only on the stored samples.

T: OCO-2 fit groups of months 1-8 without the days missing in 2026 (07-29..31, 08-01..12); ObsPack fit units of months 1-4;
everything else as the plan B analysis (pb_analysis.py): production prior, flux covariance ind010, R main, A0 (backgrounds + offset)
and B0 (132 fluxes + backgrounds + offset), configurations all / noOGind (OGind rule of oco_noind) / oco_only / obspack_only.
Window metrics per region (11 + tropical land = SA_tropical + N_Africa + S_Africa + Trop_Asia): Jan-Aug and Jul-Aug mean flux
(PgC/yr) = window prior (segA HEMCO diagnostics by month and region, production_prior) + window posterior increment, annualised
with the year's day count; posterior SD of the increment. Code directory: multiyear code for 2015-2020, plan B code for 2023/2024
(2023 prior through the addendum-1 function: NOT pre-specified).
--full: no truncation (months 1-12, no day mask): reproduction gate of addendum 2 section 3 - the annual B0 must reproduce the
stored results (relative difference <= 1e-12) and the 12-month prior sum must reproduce the stored L_prior.
Output planb/tconf/tconf_<Y>[_full].json. Usage: GCB_YEAR=Y python3 -B pb_tconf.py [--full]
"""

from pathlib import Path
import os
RELEASE_ROOT = Path(__file__).resolve().parents[2]
RELEASE_MODEL_ROOT = Path(os.environ.get("GCB2D_ROOT", RELEASE_ROOT / "external" / "gcb2d"))

import os

for _v in ('OMP_NUM_THREADS', 'FLEXIBLAS_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ.setdefault(_v, '4')

import hashlib  # noqa: E402
import json  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
from pathlib import Path  # noqa: E402

Y = int(os.environ['GCB_YEAR'])
ML = Path(str(RELEASE_MODEL_ROOT / 'science_restart_20260929/main_line'))
MY = ML/'multiyear_2015_2020'
PB = Path(str(RELEASE_ROOT / 'planb'))
CODE = MY/'code' if Y <= 2020 else PB/'code'
sys.path.insert(0, str(CODE))

import numpy as np  # noqa: E402

import my_analysis as ma  # noqa: E402
import my_config as cfg  # noqa: E402

assert Path(cfg.__file__).resolve().parent == CODE.resolve(), cfg.__file__
fj, pu, qi = ma.fj, ma.pu, ma.qi
NS, NT, IB, K = ma.NS, ma.NT, ma.IB, ma.K
FULL = '--full' in sys.argv
ADD2_SHA = '1a3b420e44115f4f9c6d8cc3557f3afe973c08d92452c1059b7dfa7e95590af2'
TA, GLINT, FIT_DAYS, TROP_LAT = 8, 1, 21, 24.
TROP = [2, 4, 5, 8]
OCO_MONTHS = list(range(1, 13)) if FULL else list(range(1, 9))
OBS_MONTHS = list(range(1, 13)) if FULL else list(range(1, 5))
DROP_DAYS = {} if FULL else {7: (29, 30, 31), 8: tuple(range(1, 13))}
WINDOWS = {'year': list(range(1, 13))} if FULL else {'Jan_Aug': list(range(1, 9)), 'Jul_Aug': [7, 8]}
LABELS = (MY/('oco_mode/labels/y%d.npz' % Y)) if Y <= 2020 else (PB/('oco_mode_labels/y%d.npz' % Y))
BASINS = MY/'oco_ogbasin/basins.json'
CONFIGS = {'all': ('oco', 'obs'), 'noOGind': ('oco', 'obs'), 'oco_only': ('oco',), 'obspack_only': ('obs',)}
OUT = PB/'tconf'/('tconf_%d%s.json' % (Y, '_full' if FULL else ''))


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def rel(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return float(abs(a-b).max()/max(abs(b).max(), 1e-300))


def prior_inputs():
    """pulse_PgC and L_prior of the year's stored prior inputs; monthly regional land prior from the segA HEMCO diagnostics."""
    if Y <= 2020:
        p = cfg.OUT/'prior_inputs.json'
        import my_prior_inputs as mp
        fn = mp.production_prior
    else:
        p = cfg.OUT/'prior_inputs_planb.json'
        import my_prior_inputs as mp
        fn = mp.production_prior
        if Y == 2023:
            import pb_prior_inputs_add1 as a1
            gen = a1.generated()

            def fn(W, pgc):
                out = gen(W, pgc)
                assert out[2]['segB_global_rel_err_max'] == a1.RECORDED
                return out
    d = json.loads(p.read_text())
    pgc, L = np.array(d['pulse_PgC']), np.array(d['L_prior_PgC_yr'])
    monthly, _, checks = fn(mp.pc.weights(), pgc)
    land = sum(monthly[c] for c in mp.pm.LAND)   # (12, K) PgC per month
    return pgc, L, land, {'prior_inputs': str(p), 'prior_inputs_sha256': sha(p), 'checks': checks,
                          'L_from_monthly_rel': rel(land.sum(axis=0), L)}


def og_ind_masks(units):
    lab = np.load(LABELS)
    sys.path.insert(0, str(ML/'holdout_201808'))
    from ncreader import NC
    with NC(ML/'fullyear_2018/transcom_land_weights_4x5.nc') as f:
        s = sum(np.asarray(f.read('R%02d' % k)[0], float) for k in range(1, 12)).ravel()
    land = s > .5
    code = {'atl': 1, 'pac': 2, 'ind': 3}
    basin = np.zeros(46*72, int)
    for k, v in json.loads(BASINS.read_text())['cell_to_basin'].items():
        basin[int(k)] = code[v]
    out = []
    for u in units:
        m = u['month']
        h, c, l_ = lab['m%02d_hour' % m], lab['m%02d_cell' % m], lab['m%02d_label' % m]
        fit = h//24+1 <= FIT_DAYS
        assert np.array_equal(h[fit], u['hour']) and np.array_equal(c[fit], u['cell']), 'labels not aligned (month %d)' % m
        out.append((l_[fit] == GLINT) & ~land[u['cell']] & (np.abs(u['lat']) < TROP_LAT) & (basin[u['cell']] == 3))
    return out


def subset(u, keep):
    rows = ('H', 'r', 'sigma2', 'count', 'cell', 'hour', 'day', 'lat', 'lon')
    assert set(u) == set(rows) | {'month'}, sorted(u)
    return {k: (u[k][keep] if k in rows else u[k]) for k in u}


def windows(m, P, pgc, land):
    days = np.asarray(ma.DAYS, float)
    out = {}
    for name, months in WINDOWS.items():
        w = np.zeros((K+1, NS))
        for e in months:
            for k in range(K):
                w[k, (e-1)*K+k] = pgc[e-1, k]
                if k in TROP:
                    w[K, (e-1)*K+k] = pgc[e-1, k]
        inc = w@m
        sd = np.sqrt(np.clip(np.diag(w@P@w.T), 0, None))
        pr = land[[e-1 for e in months]].sum(axis=0)
        pr = np.r_[pr, pr[TROP].sum()]
        fac = days.sum()/days[[e-1 for e in months]].sum()
        out[name] = {'rate_PgC_yr': ((pr+inc)*fac).tolist(), 'prior_rate_PgC_yr': (pr*fac).tolist(),
                     'increment_rate_PgC_yr': (inc*fac).tolist(), 'increment_sd_PgC_yr': (sd*fac).tolist(), 'annualise_factor': fac}
    return out


def references():
    if Y <= 2020:
        d = json.loads((MY/('oco_noind/y%d_orig.json' % Y)).read_text())
        ref = {c: d['configs'][c]['B0']['annual_absolute_PgC_yr'] for c in ('all', 'noOGind')}
        if Y == 2018:
            r = json.loads((PB/'g2_regression_2018/analysis_planb/results.json').read_text())
            ref.update({'pb_'+c: r['runs'][c]['B0_production_ind010']['annual_absolute_PgC_yr'] for c in CONFIGS})
        return ref
    r = json.loads((cfg.OUT/'analysis_planb/results.json').read_text())
    return {c: r['runs'][c]['B0_production_ind010']['annual_absolute_PgC_yr'] for c in CONFIGS}


def main():
    t0 = time.time()
    assert sha(Path(str(RELEASE_ROOT / 'docs/PLANB_ADDENDUM_2_2026_20261108.md'))) == ADD2_SHA
    assert not OUT.exists(), OUT
    OUT.parent.mkdir(parents=True, exist_ok=True)
    pgc, L, land, pin = prior_inputs()
    split_path = ma.B/'joint_2018/holdout_split.json' if Y == 2018 else cfg.OUT/'holdout_split.json'
    split = json.loads(split_path.read_text())['sites']
    full_units = [ma.oco_month(m, 'fit') for m in OCO_MONTHS]
    ind_full = og_ind_masks(full_units)
    keeps = [~np.isin(u['day'], DROP_DAYS.get(u['month'], ())) for u in full_units]
    units = [subset(u, k) for u, k in zip(full_units, keeps)]
    ind = [i[k] for i, k in zip(ind_full, keeps)]
    parts = [subset(u, ~i) for u, i in zip(units, ind)]
    obs_units = [fj.obspack_month(m, split, 'fit') for m in OBS_MONTHS]
    n = {'oco_all': [len(u['r']) for u in units], 'oco_dropped_days': [int((~k).sum()) for k in keeps],
         'OGind': [int(i.sum()) for i in ind], 'obspack': [len(u['r']) for u in obs_units]}
    grams = {}
    for name, us, kind in (('oco_all', units, 'oco'), ('oco_noOGind', parts, 'oco'), ('obs', obs_units, 'obs')):
        g = fj.gram(ma.nonempty(us), kind, 'main')
        grams[name] = {'HH': g['HH'], 'Hd': g['Hd'], 'dd': np.array(g['dd'])}
    del full_units, units, parts, obs_units
    Bt = qi.nuisance_cov(qi.flux_cov(pgc, 'ind010'))
    runs = {}
    for c, kinds in CONFIGS.items():
        og = grams['oco_noOGind' if c == 'noOGind' else 'oco_all']
        arr = {'gram_oco_main_'+k: og[k] for k in ('HH', 'Hd', 'dd')}
        arr.update({'gram_obs_main_'+k: grams['obs'][k] for k in ('HH', 'Hd', 'dd')})
        res = {}
        for name, est in (('A0', np.arange(IB, NS)), ('B0', np.arange(NS))):
            m, P, rel_alt, jobs, G, y = pu.solve(arr, 'main', kinds, Bt, np.zeros(NS), est)
            res[name] = {'alt_form_rel': rel_alt, 'windows': windows(m, P, pgc, land)}
            if FULL and name == 'B0':
                res[name]['annual_absolute_PgC_yr'] = (L+pu.annual_increment(m, pgc)).tolist()
        runs[c] = res
    out = {'year': Y, 'addendum2_sha256': ADD2_SHA, 'script_sha256': sha(Path(__file__).resolve()), 'code_dir': str(CODE),
           'full': FULL, 'oco_months': OCO_MONTHS, 'obspack_months': OBS_MONTHS, 'dropped_days': DROP_DAYS,
           'labels_sha256': sha(LABELS), 'split': str(split_path), 'regions': fj.REGIONS+['tropical_land'],
           'n_units': n, 'prior': pin, 'runs': runs, 'post_hoc_year': Y == 2023}
    if FULL:
        ref = references()
        g = {'L_from_monthly_rel': pin['L_from_monthly_rel']}
        for c, v in ref.items():
            cc = c[3:] if c.startswith('pb_') else c
            g['B0_annual_vs_%s' % c] = rel(runs[cc]['B0']['annual_absolute_PgC_yr'], v)
            g['B0_window_year_vs_%s' % c] = rel(runs[cc]['B0']['windows']['year']['rate_PgC_yr'][:K], v)
        out['gate'] = g
        out['gate_pass'] = all(v <= 1e-12 for v in g.values())
    out['wall_s'] = time.time()-t0
    OUT.write_text(json.dumps(out, indent=1, default=float))
    print(json.dumps({'year': Y, 'full': FULL, 'n_units': {k: sum(v) for k, v in n.items()}, 'gate': out.get('gate'),
                      'gate_pass': out.get('gate_pass'), 'wall_s': round(out['wall_s'], 1),
                      'TA_B0': {c: [round(runs[c]['B0']['windows'][w]['rate_PgC_yr'][TA], 4) for w in WINDOWS] for c in CONFIGS}}))
    if FULL and not out['gate_pass']:
        raise SystemExit('reproduction gate failed')


if __name__ == '__main__':
    main()
