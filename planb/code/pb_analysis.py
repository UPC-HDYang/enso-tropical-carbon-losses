#!/usr/bin/env python3
"""Plan B per-year analysis (PLANB_DESIGN_20261106.md section 4), read-only on the year's samples.

The year set-up of my_analysis.py is imported unchanged (frozen fy_joint_update / fy_joint_eval / pm_update / q3_injection /
crop_analysis; month lengths of the year; sample root <OUT>/view, 2018: fullyear_2018). Configurations (ObsPack fit set unchanged):
all (OCO-2 + ObsPack), noOGind (OCO-2 tropical-Indian ocean-glint fit groups left out: mode label glint, ocean cell, |cell lat| < 24,
Indian basin of oco_ogbasin/basins.json - the rule of oco_noind), oco_only, obspack_only. Per configuration A0 (backgrounds + offset)
and B0 (132 fluxes + backgrounds + offset), production prior, flux covariance ind010, R main: the A0/B0 branch of
crop_analysis.joint_runs (pu.solve, pu.holdout, L + pu.annual_increment). Contrasts: B0 - A0 per configuration, B0 noOGind - B0 all.
YEAR = 2018 (gate G3): all / oco_only / obspack_only posterior means vs the stored 2018 arrays and noOGind annual fluxes vs
oco_noind/y2018_orig.json (relative difference <= 1e-9). Output <OUT>/analysis_planb/results.json and arrays.npz.
Usage: GCB_YEAR=Y python3 -B pb_analysis.py
"""
import os

for _v in ('OMP_NUM_THREADS', 'FLEXIBLAS_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ.setdefault(_v, '4')

import hashlib  # noqa: E402
import json  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

import my_analysis as ma  # noqa: E402  year set-up (module constants of the frozen functions)
import my_config as cfg  # noqa: E402

fj, fe, pu, qi, ca = ma.fj, ma.fe, ma.pu, ma.qi, ma.ca
NS, NT, NB, IB, IO, K = ma.NS, ma.NT, ma.NB, ma.IB, ma.IO, ma.K
Y = cfg.YEAR
assert cfg.LAST_MONTH == 12, 'full years only (2026 needs its own addendum)'
TA, GLINT, FIT_DAYS, TROP_LAT = 8, 1, 21, 24.
LAT = np.concatenate([[-89.0], np.arange(-86.0, 87.0, 4.0), [89.0]])
LABELS = cfg.MY/'oco_mode/labels/y2018.npz' if Y == 2018 else cfg.PB/('oco_mode_labels/y%d.npz' % Y)
BASINS = cfg.MY/'oco_ogbasin/basins.json'
OUTDIR = cfg.OUT/'analysis_planb'
CONFIGS = {'all': ('oco', 'obs'), 'noOGind': ('oco', 'obs'), 'oco_only': ('oco',), 'obspack_only': ('obs',)}


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def rel(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return float(abs(a-b).max()/max(abs(b).max(), 1e-300))


def land_and_basin():
    """Land cells of the TransCom weights and the ocean basin of every 4x5 cell (land_mask / basin_of_cell of oco_noind)."""
    import sys
    sys.path.insert(0, str(cfg.ML/'holdout_201808'))
    from ncreader import NC
    with NC(cfg.ML/'fullyear_2018/transcom_land_weights_4x5.nc') as f:
        s = sum(np.asarray(f.read('R%02d' % k)[0], float) for k in range(1, 12)).ravel()
    assert s.size == 46*72 and np.all((s == 0) | (abs(s-1) < 1e-6))
    code = {'atl': 1, 'pac': 2, 'ind': 3}
    basin = np.zeros(46*72, int)
    for k, v in json.loads(BASINS.read_text())['cell_to_basin'].items():
        basin[int(k)] = code[v]
    return s > .5, basin


def og_ind_masks(units):
    lab = np.load(LABELS)
    land, basin = land_and_basin()
    out = []
    for u in units:
        m = u['month']
        h, c, l_ = lab['m%02d_hour' % m], lab['m%02d_cell' % m], lab['m%02d_label' % m]
        fit = h//24+1 <= FIT_DAYS
        assert np.array_equal(h[fit], u['hour']) and np.array_equal(c[fit], u['cell']), 'labels not aligned (month %d)' % m
        out.append((l_[fit] == GLINT) & ~land[u['cell']] & (np.abs(u['lat']) < TROP_LAT) & (basin[u['cell']] == 3))
    return out


def a0_b0(arr, kinds, pgc, L, sets, n_fit):
    """A0/B0 of crop_analysis.joint_runs (production prior, ind010, R main) for the given data kinds."""
    Bt = qi.nuisance_cov(qi.flux_cov(pgc, 'ind010'))
    out, states, qres = {}, {}, {}
    for name, est in (('A0_production', np.arange(IB, NS)), ('B0_production_ind010', np.arange(NS))):
        m, P, rel_alt, jobs, G, y = pu.solve(arr, 'main', kinds, Bt, np.zeros(NS), est)
        hold, q = pu.holdout(m, sets['obs'], sets['tc'], sets['oco'])
        res = {'data': list(kinds), 'alt_form_rel': rel_alt, 'J_obs_post_over_N': jobs/n_fit, 'holdout': hold,
               'annual_absolute_PgC_yr': (L+pu.annual_increment(m, pgc)).tolist(), 'background_ppm': m[IB:IO].tolist(),
               'obspack_offset_ppm': float(m[IO])}
        if len(est) == NS:
            sd = pu.annual_sd(P, pgc)
            res['annual_sd_PgC_yr'], res['land_total_sd_PgC_yr'] = sd[:K].tolist(), float(sd[K])
        out[name], states[name], qres[name] = res, (m, P), q
    return out, states, qres


def subset(u, keep):
    rows = ('H', 'r', 'sigma2', 'count', 'cell', 'hour', 'day', 'lat', 'lon')
    assert set(u) == set(rows) | {'month'}, sorted(u)
    return {k: (u[k][keep] if k in rows else u[k]) for k in u}


def g3_checks(states, runs, n_oco):
    pma = np.load(ma.B/'joint_2018_trendy/pm_update_arrays.npz')
    ju = np.load(ma.B/'joint_2018/joint_update_arrays.npz')
    ni = json.loads((cfg.MY/'oco_noind/y2018_orig.json').read_text())
    c = {'all_A0_mean': rel(states['all']['A0_production'][0], pma['post_mean_A0_production']),
         'all_B0_mean': rel(states['all']['B0_production_ind010'][0], pma['post_mean_B0_production_ind010']),
         'all_B0_cov': rel(states['all']['B0_production_ind010'][1], pma['post_cov_B0_production_ind010']),
         'oco_only_B0_mean': rel(states['oco_only']['B0_production_ind010'][0], ju['post_mean_diag_oco_only_main_f010']),
         'obspack_only_B0_mean': rel(states['obspack_only']['B0_production_ind010'][0], ju['post_mean_diag_obspack_only_main_f010']),
         'all_B0_annual_vs_oco_noind': rel(runs['all']['B0_production_ind010']['annual_absolute_PgC_yr'], ni['configs']['all']['B0']['annual_absolute_PgC_yr']),
         'noOGind_B0_annual_vs_oco_noind': rel(runs['noOGind']['B0_production_ind010']['annual_absolute_PgC_yr'],
                                               ni['configs']['noOGind']['B0']['annual_absolute_PgC_yr']),
         'noOGind_groups_vs_oco_noind': float(n_oco['noOGind'] != ni['n_fit_groups_per_month']['noOGind'])}
    return c, all(v <= 1e-9 for v in c.values())


def main():
    assert not (OUTDIR/'results.json').exists(), OUTDIR
    OUTDIR.mkdir(parents=True, exist_ok=True)
    pin = json.loads((cfg.OUT/'prior_inputs_planb.json').read_text())
    if Y == 2018:
        assert pin['g3_pass'], 'prior inputs did not pass G3'
    pgc, L = np.array(pin['pulse_PgC']), np.array(pin['L_prior_PgC_yr'])
    split_path = ma.B/'joint_2018/holdout_split.json' if Y == 2018 else cfg.OUT/'holdout_split.json'
    split = json.loads(split_path.read_text())['sites']
    units = [ma.oco_month(m, 'fit') for m in range(1, 13)]
    obs_units = [fj.obspack_month(m, split, 'fit') for m in range(1, 13)]
    ind = og_ind_masks(units)
    parts = [subset(u, ~k) for u, k in zip(units, ind)]
    n_oco = {'all': [len(u['r']) for u in units], 'noOGind': [len(u['r']) for u in parts], 'OGind': [int(k.sum()) for k in ind]}
    n_obs = [len(u['r']) for u in obs_units]
    grams = {}
    for name, us, kind in (('oco_all', units, 'oco'), ('oco_noOGind', parts, 'oco'), ('obs', obs_units, 'obs')):
        g = fj.gram(ma.nonempty(us), kind, 'main')
        grams[name] = {'HH': g['HH'], 'Hd': g['Hd'], 'dd': np.array(g['dd'])}
    del units, parts, obs_units
    sets = {'obs': fe.obspack_rows(split), 'tc': fe.tccon_rows(), 'oco': ma.nonempty([ma.oco_month(m, 'eval') for m in range(1, 13)])}
    runs, states, qres = {}, {}, {}
    for c, kinds in CONFIGS.items():
        og = grams['oco_noOGind' if c == 'noOGind' else 'oco_all']
        arr = {'gram_oco_main_'+k: og[k] for k in ('HH', 'Hd', 'dd')}
        arr.update({'gram_obs_main_'+k: grams['obs'][k] for k in ('HH', 'Hd', 'dd')})
        n_fit = (sum(n_oco['noOGind' if c == 'noOGind' else 'all']) if 'oco' in kinds else 0)+(sum(n_obs) if 'obs' in kinds else 0)
        runs[c], states[c], qres[c] = a0_b0(arr, kinds, pgc, L, sets, n_fit)
        fj.log(year=Y, config=c, trop_asia_B0=runs[c]['B0_production_ind010']['annual_absolute_PgC_yr'][TA])
    B0, A0 = 'B0_production_ind010', 'A0_production'
    contrasts = {'%s_B0_minus_A0' % c: ca.contrast(sets, qres[c][B0], states[c][B0][0], sets, qres[c][A0], states[c][A0][0]) for c in CONFIGS}
    contrasts['B0_noOGind_minus_all'] = ca.contrast(sets, qres['noOGind'][B0], states['noOGind'][B0][0], sets, qres['all'][B0], states['all'][B0][0])
    res = {'year': Y, 'design_sha256': cfg.PLANB_SHA, 'script_sha256': sha(Path(__file__).resolve()), 'regions': fj.REGIONS,
           'labels': str(LABELS), 'labels_sha256': sha(LABELS), 'basins_sha256': sha(BASINS), 'split': str(split_path),
           'prior_inputs_sha256': sha(cfg.OUT/'prior_inputs_planb.json'), 'n_fit_groups_per_month': dict(n_oco, obspack=n_obs),
           'L_prior_PgC_yr': L.tolist(), 'runs': runs, 'contrasts': contrasts,
           'trop_asia_B0_PgC_yr': {c: runs[c][B0]['annual_absolute_PgC_yr'][TA] for c in CONFIGS}}
    if Y == 2018:
        res['g3_checks'], res['g3_pass'] = g3_checks(states, runs, n_oco)
    np.savez_compressed(OUTDIR/'arrays.partial.npz', pulse_PgC=pgc, **{'post_mean_%s_%s' % (c, n): states[c][n][0] for c in CONFIGS for n in (A0, B0)},
                        **{'post_cov_%s_B0' % c: states[c][B0][1] for c in CONFIGS})
    os.replace(OUTDIR/'arrays.partial.npz', OUTDIR/'arrays.npz')
    res['arrays_sha256'] = sha(OUTDIR/'arrays.npz')
    (OUTDIR/'results.json').write_text(json.dumps(res, indent=1, default=float))
    print(json.dumps({'year': Y, 'trop_asia_B0': {c: round(v, 4) for c, v in res['trop_asia_B0_PgC_yr'].items()},
                      'OGind_groups': sum(n_oco['OGind']), 'g3_pass': res.get('g3_pass'),
                      'g3_max': max(res['g3_checks'].values()) if 'g3_checks' in res else None}))
    if Y == 2018 and not res['g3_pass']:
        raise SystemExit('G3 analysis failed: %s' % res['g3_checks'])


if __name__ == '__main__':
    main()
