#!/usr/bin/env python3
"""Addendum 15 (docs/ADDENDUM_15_R1R2_REGRESSION_SE_20261122.md; post hoc, descriptive): standard errors and intervals of the regression
coefficients. 15.1: growth-rate model M1 of analysis/r1r2_global.json (NOAA global growth = b0 + b1 E + b2 N, 42 non-volcanic years),
refitted from the stored E and N and the same NOAA file; classical OLS standard errors with 95% t intervals, 90% intervals from 10,000
moving-block bootstrap samples (4-year blocks, seed 20261122), lag-1 autocorrelation of the residuals. 15.2: the standardized driver
regressions of addendum 10 (r1_drivers.relation) rebuilt with the original functions; classical standard errors and 90% intervals from
10,000 moving-block bootstrap samples of the standardized monthly series (24-month blocks, same seed, no re-standardization). Both stop
unless the refit reproduces the stored coefficients and R2 within 1e-9. Output analysis/r1r2_posthoc_15.json.
Usage (analysis server): python3 -B r1r2_posthoc_15.py
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import enso_io as io  # noqa: E402
import r1_drivers as rd  # noqa: E402
import split_lib as sl  # noqa: E402

OUT = io.ROOT/'analysis/r1r2_posthoc_15.json'
ADD15 = ('ADDENDUM_15_R1R2_REGRESSION_SE_20261122.md', '084b1882dfcd364acc259277cad5deb59fe3716d73cd045e7a8dc496ee31271f')
SEED, NBOOT = 20261122, 10000


def load(p):
    io.USED[str(p)] = io.sha(p)
    return json.loads(Path(p).read_text())


def t_quantile(p, nu):
    """Quantile of Student's t by bisection on the CDF (Simpson integration of the density); numpy only."""
    c = math.exp(math.lgamma((nu+1)/2)-math.lgamma(nu/2))/math.sqrt(nu*math.pi)

    def cdf(x):
        t = np.linspace(0., x, 4001)
        f = c*(1+t**2/nu)**(-(nu+1)/2)
        h = t[1]-t[0]
        return 0.5+h/3*(f[0]+f[-1]+4*f[1:-1:2].sum()+2*f[2:-1:2].sum())
    lo, hi = 0., 20.
    for _ in range(80):
        mid = (lo+hi)/2
        lo, hi = (mid, hi) if cdf(mid) < p else (lo, mid)
    return (lo+hi)/2


def draws(n, block, rng):
    k = int(np.ceil(n/block))
    return [np.concatenate([np.arange(s, s+block) for s in rng.integers(0, n-block+1, k)])[:n] for _ in range(NBOOT)]


def ols(A, y):
    b = np.linalg.lstsq(A, y, rcond=None)[0]
    r = y-A @ b
    s2 = float(r @ r)/(len(y)-A.shape[1])
    se = np.sqrt(np.diag(s2*np.linalg.inv(A.T @ A)))
    return b, r, se


def boot(A, y, block, rng):
    bs = np.array([np.linalg.lstsq(A[i], y[i], rcond=None)[0] for i in draws(len(y), block, rng)])
    return [[float(np.percentile(bs[:, k], 5)), float(np.percentile(bs[:, k], 95))] for k in range(A.shape[1])]


def part1(rng):
    G = load(io.ROOT/'analysis/r1r2_global.json')
    m = G['regression']['M1_nino34_ersst']
    cgr = io.noaa_growth()
    yrs = m['years']
    y = np.array([cgr[k] for k in yrs])
    A = np.column_stack([np.ones(len(yrs)), [m['E_ppm_by_year'][str(k)] for k in yrs], [m['N_by_year'][str(k)] for k in yrs]])
    b, r, se = ols(A, y)
    r2 = 1-float(r @ r)/float(((y-y.mean())**2).sum())
    assert max(abs(b-np.array(m['coef_intercept_E_N']))) < 1e-9 and abs(r2-m['r2']) < 1e-9, (b, r2)
    tq = t_quantile(0.975, len(y)-3)
    names = ['intercept', 'E_ppm_per_yr', 'N_degC']
    return {'n_years': len(yrs), 'coef': dict(zip(names, b.tolist())), 'se_ols': dict(zip(names, se.tolist())),
            'ci95_t': {k: [float(v-tq*s), float(v+tq*s)] for k, v, s in zip(names, b, se)}, 't_0975': tq,
            'ci90_block_bootstrap': dict(zip(names, boot(A, y, 4, rng))), 'block_years': 4, 'r2': r2,
            'residual_lag1_autocorrelation': float(np.corrcoef(r[:-1], r[1:])[0, 1]), 'reproduces_stored_fit': True}


def part2(rng):
    D = load(io.ROOT/'analysis/r1_drivers.json')
    months, raw, _ = rd.era5_drivers()
    anom = {d: {reg: rd.anomalies(months, s)[0] for reg, s in regs.items()} for d, regs in raw.items()}
    prods = rd.products_nonfire()
    cols = ['t2m_K', 'vpd_kPa', 'soilwater_root_m3m3', 'sw_down_Wm2']
    out = {}
    for name, (fm, nonfire) in prods.items():
        pos = {ym: i for i, ym in enumerate(months)}
        sel = [pos[ym] for ym in fm]
        out[name] = {}
        for reg, freg in rd.FLUX_REG.items():
            y = nonfire[:, sl.NAMES13.index(freg)]
            X = np.column_stack([anom[d][reg][sel] for d in cols])
            Z = (X-X.mean(axis=0))/X.std(axis=0)
            yz = (y-y.mean())/y.std()
            A = np.column_stack([np.ones(len(yz)), Z])
            b, r, se = ols(A, yz)
            r2 = 1-float(r @ r)/float((yz**2).sum())
            st = D['flux_relation_nonfire'][name][reg]
            assert max(abs(b[1:]-np.array([st['std_regression'][c] for c in cols]))) < 1e-9 and abs(r2-st['R2']) < 1e-9, (name, reg)
            ci = boot(A, yz, 24, rng)
            out[name][reg] = {'n_months': len(yz), 'R2': r2, 'coef': dict(zip(cols, b[1:].tolist())), 'se_ols': dict(zip(cols, se[1:].tolist())),
                              'ci90_block_bootstrap': dict(zip(cols, ci[1:])),
                              'ci90_excludes_zero': {c: bool(lo > 0 or hi < 0) for c, (lo, hi) in zip(cols, ci[1:])}}
    return {'block_months': 24, 'predictors': cols, 'products': out, 'reproduces_stored_fit': True}


def main():
    io.check_docs()
    assert io.sha(io.DOCS/ADD15[0]) == ADD15[1]
    assert not OUT.exists(), OUT
    rng = np.random.default_rng(SEED)
    res = {'label': 'post hoc, not pre-specified (addendum 15); descriptive', 'addendum15_sha256': ADD15[1], 'design_sha256': io.DESIGN_SHA,
           'script_sha256': io.sha(Path(__file__).resolve()), 'seed': SEED, 'n_bootstrap': NBOOT}
    res['M1_growth_rate'] = part1(rng)
    res['driver_regressions'] = part2(rng)
    res['inputs_sha256'] = io.USED
    OUT.write_text(json.dumps(res, indent=1))
    OUT.chmod(0o444)
    m = res['M1_growth_rate']
    print('M1', {k: (round(m['coef'][k], 3), round(m['se_ols'][k], 3), [round(x, 3) for x in m['ci90_block_bootstrap'][k]]) for k in m['coef']},
          'rho1 %.2f' % m['residual_lag1_autocorrelation'])
    for name, d in res['driver_regressions']['products'].items():
        print(name, {reg: {c[:4]: (round(v['coef'][c], 2), [round(x, 2) for x in v['ci90_block_bootstrap'][c]]) for c in v['coef']}
                     for reg, v in d.items()})
    print('OUTPUT sha256', io.sha(OUT))


if __name__ == '__main__':
    main()
