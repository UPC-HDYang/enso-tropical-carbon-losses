"""Probability that El Niño land-sink losses over a 30-year crediting period exceed a buffer share (ADDENDUM_11_R3_BUFFER_RISK_20261109.md,
written and frozen before this computation; NOT pre-specified: designed after the addendum-5 results were seen). Read-only inputs:
report_20261106/source_data/{r3_buffer,r1r2_global}.json and source_data/raw/oni.ascii.txt (via report common.oni).
Monte Carlo 10^6 draws, seed 20261109; loss sets L0/L1/L2 and frequency models F0/F1/F2 as in addendum 11 sections A-B.
Output reproduced/r3_buffer_risk.json. Usage: python3 -B r3_buffer_risk.py
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT/'report_20261106'/'source_data'
sys.path.insert(0, str(ROOT/'report_20261106'/'scripts'))
from common import oni  # noqa: E402

ADD = ROOT/'docs'/'ADDENDUM_11_R3_BUFFER_RISK_20261109.md'
ADD_SHA = '7db55d692c2411a7511bce62e91b4e01ebd1d60a1196e82e78776b9f4a237953'
N, SEED, YEARS = 1_000_000, 20261109, 30
BUFFERS = (0.02, 0.05, 0.10, 0.20)


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def warm_episodes():
    o = oni()
    eps, cur = [], []
    for ym in sorted(o):
        if o[ym] >= 0.5:
            cur.append((ym, o[ym]))
        elif cur:
            eps.append(max(cur, key=lambda x: x[1]))
            cur = []
    if cur:
        eps.append(max(cur, key=lambda x: x[1]))
    return eps, min(o)[0], max(o)[0]


def residual_land(g, ev):
    s = {k: v['events'][ev]['two_year_sum'] for k, v in g.items()}
    return (s['fossil emissions excluding carbonation']-s['cement carbonation sink']+s['land-use change emissions']
            - s['atmospheric growth']-s['ocean sink'])


def simulate(rng, K, losses):
    kmax = int(K.max())
    draws = rng.choice(np.asarray(losses, float), size=(len(K), max(kmax, 1)))
    mask = np.arange(max(kmax, 1))[None, :] < K[:, None]
    return (draws*mask).sum(1)/YEARS


def summary(S, K):
    grid = np.round(np.arange(0, 0.3001, 0.001), 3)
    Ss = np.sort(S)
    exc = 1.0-np.searchsorted(Ss, grid, side='right')/len(S)
    return {'mean': float(S.mean()), 'percentiles': {str(p): float(np.percentile(S, p)) for p in (10, 50, 90, 95, 99)},
            'p_K0': float((K == 0).mean()), 'mean_K': float(K.mean()),
            'p_exceed': {'%g' % b: float((S > b).mean()) for b in BUFFERS},
            'buffer_needed': {'p90': float(np.percentile(S, 90)), 'p95': float(np.percentile(S, 95))},
            'exceedance_curve': {'buffer_share': grid.tolist(), 'p_exceed': [round(float(x), 6) for x in exc]}}


def main():
    sys.path.insert(0, str(ROOT/'manuscript/scripts'))
    from ms_common import protocol_digest
    assert protocol_digest(ADD.name) == ADD_SHA
    b = json.loads((SRC/'r3_buffer.json').read_text())
    g = json.loads((SRC/'r1r2_global.json').read_text())['gcb_anomalies']
    sink = b['B']['mean_residual_land_sink_2015_2024_PgC_yr']
    L0 = {y: b['B']['events'][y]['sink_years'] for y in ('1997', '2015', '2023')}
    L1 = dict(L0, **{'2009': -residual_land(g, '2009')/sink})
    L2 = dict(L1, **{y: -residual_land(g, y)/sink for y in ('1982', '1991')})
    for y in L0:   # the stored sink-years must equal the recomputed ones
        assert abs(L0[y]+residual_land(g, y)/sink) < 1e-12, y
    eps, y_first, y_last = warm_episodes()
    strong = [(pk[0], pk[1]) for pk in eps if pk[1] >= 1.5]
    n = sum(1 for ym, _ in strong if ym[0] >= 1980)
    T = 2026-1980+1
    assert n == b['C']['n_strong_events_1980_2026'], (n, b['C']['n_strong_events_1980_2026'])
    windows = {y: sum(1 for ym, _ in strong if y <= ym[0] <= y+YEARS-1) for y in range(y_first, y_last-YEARS+2)}
    rng = np.random.default_rng(SEED)
    K = {'F0': rng.poisson(YEARS*n/T, N),
         'F1': rng.poisson(YEARS*rng.gamma(n+0.5, 1.0/T, N)),
         'F2': rng.choice(np.array(list(windows.values())), size=N)}
    out = {'addendum11_sha256': ADD_SHA, 'script_sha256': sha(__file__), 'label': 'NOT pre-specified (addendum 11, designed after addendum-5 results)',
           'n_draws': N, 'seed': SEED, 'crediting_years': YEARS, 'mean_sink_PgC_yr': sink,
           'loss_sets_sink_years': {'L0': L0, 'L1': L1, 'L2': L2},
           'frequency': {'F0': {'n_strong_1980_2026': n, 'years': T, 'rate_per_30yr': YEARS*n/T},
                         'F1': {'gamma_shape': n+0.5, 'gamma_rate': T},
                         'F2': {'window_counts_by_start_year': windows, 'oni_years': [y_first, y_last]}},
           'strong_episode_peaks_since_1950': [['%d-%02d' % ym, v] for ym, v in strong], 'combinations': {}}
    for lab, (ls, fr) in {'L0xF0': ('L0', 'F0'), 'L0xF1': ('L0', 'F1'), 'L0xF2': ('L0', 'F2'), 'L1xF0': ('L1', 'F0'),
                          'L2xF0': ('L2', 'F0')}.items():
        S = simulate(rng, K[fr], list(out['loss_sets_sink_years'][ls].values()))
        out['combinations'][lab] = dict(summary(S, K[fr]), loss_set=ls, frequency=fr)
    out['inputs_sha256'] = {str(p.relative_to(ROOT)): sha(p) for p in (SRC/'r3_buffer.json', SRC/'r1r2_global.json', SRC/'raw'/'oni.ascii.txt')}
    dst = ROOT/'reproduced'/'r3_buffer_risk.json'
    dst.parent.mkdir(exist_ok=True)
    if dst.exists():
        raise FileExistsError(dst)
    dst.write_text(json.dumps(out, indent=1))
    for lab, c in out['combinations'].items():
        print(lab, 'mean %.3f' % c['mean'], 'P(K=0) %.3f' % c['p_K0'], 'P(>2%%) %.3f' % c['p_exceed']['0.02'],
              'P(>5%%) %.3f' % c['p_exceed']['0.05'], 'P(>10%%) %.3f' % c['p_exceed']['0.1'], 'b90 %.3f b95 %.3f' %
              (c['buffer_needed']['p90'], c['buffer_needed']['p95']))
    print('L', {k: {y: round(v, 2) for y, v in d.items()} for k, d in out['loss_sets_sink_years'].items()})
    print('F2 windows', sorted(set(windows.values())), 'strong', out['strong_episode_peaks_since_1950'])


if __name__ == '__main__':
    main()
