#!/usr/bin/env python3
"""Addendum 13 (ADDENDUM_13_R3_REVISION_POSTHOC_20261121.md): post hoc numbers for the CEE manuscript (descriptive, not pre-specified):
13.1 buffer comparison net of the repayment measured in direction B; 13.2 minimum detectable effect of the peat-policy comparison;
13.3 leave-one-event-out residuals of the growth-rate model; 13.4 GFED5.1 tropical fire in the 18-month (B) and July-June (R1) windows.
Runs locally on the checksummed source data. Output reproduced/r3_posthoc_13.json.
Usage (from enso_carbon): python3 -I code/r3_posthoc_13.py"""
import sys
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy import stats

EC = Path(__file__).resolve().parents[1]
REP, RPY, MGD = EC/'report_20261106'/'source_data', EC/'manuscript_repay'/'source_data', EC/'manuscript_repay'/'source_data'
OUT = EC/'reproduced'/'r3_posthoc_13.json'
ADD = ('ADDENDUM_13_R3_REVISION_POSTHOC_20261121.md', 'ef0c970a7c18003fb1077eb47385fec53090ac9420f577216ba60fc603c2f314')
B5 = 'repay_posthoc_b5.json'
USED = {}


def sha(p):
    h = hashlib.sha256(Path(p).read_bytes()).hexdigest()
    USED[str(Path(p).relative_to(EC))] = h
    return h


def sums(d, names):
    for line in (d/'SHA256SUMS').read_text().splitlines():
        if line.strip():
            h, n = line.split()
            if n in names:
                assert sha(d/n) == h, n


def J(d, n):
    return json.loads((d/n).read_text())


def mde(pre, post, alpha=.05, power=.8):
    """Smallest relative reduction a one-sided two-sample t test on log values (pooled variance) detects with the given power."""
    a, b = np.log(pre), np.log(post)
    df = len(a)+len(b)-2
    sp = np.sqrt(((len(a)-1)*a.var(ddof=1)+(len(b)-1)*b.var(ddof=1))/df)
    d = (stats.t.ppf(1-alpha, df)+stats.t.ppf(power, df))*sp*np.sqrt(1/len(a)+1/len(b))
    return {'n_pre': len(a), 'n_post': len(b), 'df': df, 'sd_log_pooled': float(sp), 'mde_log': float(d), 'mde_relative_reduction': float(1-np.exp(-d)),
            'observed_relative_change_post_vs_pre_geometric': float(np.exp(b.mean()-a.mean())-1)}


def main():
    assert not OUT.exists(), OUT
    sys.path.insert(0, str(EC/'manuscript/scripts'))
    from ms_common import protocol_digest
    assert protocol_digest(ADD[0]) == ADD[1]
    sums(REP, ('r3_buffer.json', 'r3_fire_peat.json', 'r3_imerg_check.json', 'r1r2_global.json', 'r2_forecast_2027.json', 'r1_process_split.json'))
    sums(RPY, ('repay_global.json', 'repay_fire.json'))
    sums(MGD, (B5,))
    buf, G, b5 = J(REP, 'r3_buffer.json'), J(RPY, 'repay_global.json'), J(MGD, B5)
    # 13.1 net of repayment
    C, k = buf['C'], buf['C']['k_per_30yr_empirical']
    jd, b4 = G['B1_global']['judgement'], G['B4_global']['baselines']
    Rs = {'1997': {b: v for b, v in jd['1997']['R'].items() if v is not None}, '2015': {b: v for b, v in jd['2015']['R'].items() if v is not None},
          '2023': {b: b4[b]['R_18mo'] for b in ('Bm', 'B2')}}
    ev = {}
    for y0, r in Rs.items():
        gross = buf['B']['events'][y0]['sink_years']
        net = {b: gross*(1-v) for b, v in r.items()}
        ev[y0] = {'gross_sink_years': gross, 'R': r, 'net_sink_years': net, 'net_share_of_30yr_sink': {b: v/30 for b, v in net.items()},
                  'net_share_over_2pct_buffer': {b: v/30/C['buffer_reference'] for b, v in net.items()},
                  'R_horizon': 'R(3) annual' if y0 != '2023' else 'R over Jan 2025-Jun 2026 (monthly budget, cut short)'}
    net_mean = float(np.mean([ev[y0]['net_sink_years']['Bm'] for y0 in Rs]))
    pooled = G['B1_global']['pooled_R2']['mean']
    p5, _, p95 = b5['B5_1_annual']['pooled_R2']['p5_p50_p95']
    gen = {f: C['loss_sink_years_mean']*(1-v) for f, v in (('pooled_mean', pooled), ('B5_p95_R', p95), ('B5_p5_R', p5))}
    out131 = {'events': ev, 'mean_net_sink_years_three_events_Bm': net_mean, 'share_one_event_mean_net': net_mean/30,
              'share_k_emp_mean_net': k*net_mean/30, 'gross_share_k_emp': C['loss_fraction_of_30yr_sink']['k_emp'], 'gross_share_one_event': C['loss_fraction_of_30yr_sink']['1'],
              'generic_event_pooled_R2': {'R': pooled, 'B5_R_p5_p95': [p5, p95], 'net_sink_years': gen, 'share_one_event': {f: v/30 for f, v in gen.items()},
                                          'share_k_emp': {f: k*v/30 for f, v in gen.items()}},
              'buffer_reference': C['buffer_reference'], 'k_per_30yr': k,
              'note': 'net of the repayment seen within 2-3 years (direction B baseline, which differs from the R3 baseline); later repayment unknown'}
    # 13.2 minimum detectable effect
    fp, im = J(REP, 'r3_fire_peat.json'), J(REP, 'r3_imerg_check.json')['supplement_normalisation']
    g = fp['normalised_TgC_per_mm']
    out132 = {'gpcp_jaso_main': mde([g[y] for y in ('1997', '2006', '2015')], [g[y] for y in ('2019', '2023')]),
              'imerg_jas': mde([im['jas']['normalised_TgC_per_mm'][y] for y in ('2006', '2015')], [im['jas']['normalised_TgC_per_mm'][y] for y in ('2019', '2023', '2026')]),
              'imerg_jaso': mde([im['jaso']['normalised_TgC_per_mm'][y] for y in ('2006', '2015')], [im['jaso']['normalised_TgC_per_mm'][y] for y in ('2019', '2023', '2026')]),
              'stored_upper_bound_effect': {'gpcp': fp['policy_comparison']['upper_bound_effect'], 'imerg_jas': im['jas']['upper_bound_effect'],
                                            'imerg_jaso': im['jaso']['upper_bound_effect']},
              'test': 'one-sided two-sample t on log values, pooled variance, alpha 0.05, power 0.8'}
    # 13.3 LOEO residuals
    m1 = J(REP, 'r1r2_global.json')['regression']['M1_nino34_ersst']
    res = {y: r['observed']-r['predicted'] for d in m1['loeo_heldout'].values() for y, r in d.items()}
    fc = J(REP, 'r2_forecast_2027.json')['forecasts']['global_growth']['2027']['ppm_per_yr']
    out133 = {'loeo_residual_obs_minus_pred': res, 'mean': float(np.mean(list(res.values()))), 'max': max(res.values()), 'max_year': max(res, key=res.get),
              'n_positive': int(sum(v > 0 for v in res.values())), 'n': len(res), 'forecast_2027_median': fc['median'],
              'forecast_2027_plus_max_residual': fc['median']+max(res.values()), 'forecast_2027_p10_p90': fc['p10_p90']}
    # 13.4 fire windows
    Fi, PS = J(RPY, 'repay_fire.json'), J(REP, 'r1_process_split.json')['products']
    out134 = {}
    for y0 in ('2015', '2023'):
        jj = [PS[p]['fire_gfed51'][y0]['tropical_land'] for p in ('CT2026_grid', 'CAMS_surface', 'CAMS_satellite', 'Jena_r57_v2025', 'MIP_LNLGOGIS_EnsMean')
              if y0 in PS[p]['fire_gfed51']]
        b = Fi['events'][y0]['total_PgC']
        out134[y0] = {'B_jul_y0_to_dec_y1_PgC': b, 'B_slow_fast': Fi['events'][y0]['fire_anomaly_PgC'], 'R1_jul_jun_median_PgC': float(np.median(jj)),
                      'R1_jul_jun_by_product': jj, 'difference_approx_jul_dec_y1_PgC': b-float(np.median(jj))}
    resd = {'label': 'post hoc, not pre-specified (addendum 13); does not change H1-H3, R3 or the frozen 2027 forecast',
            'addendum_sha256': ADD[1], 'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            '13_1_net_buffer': out131, '13_2_peat_policy_mde': out132, '13_3_loeo_residuals': out133, '13_4_fire_windows': out134, 'inputs_sha256': USED}
    OUT.parent.mkdir(exist_ok=True)
    OUT.write_text(json.dumps(resd, indent=1))
    OUT.chmod(0o444)
    print('OUTPUT', OUT, hashlib.sha256(OUT.read_bytes()).hexdigest())


if __name__ == '__main__':
    main()
