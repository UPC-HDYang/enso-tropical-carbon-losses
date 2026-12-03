"""Numbers quoted in the CEE manuscript: the stage-report values (report_values.values, same source_data) plus a few manuscript-only
values (English names, external comparison values from manuscript/external/external_values.json). No hand-typed results."""
import json

import ms_common as mc
from report_values import gcb, n, pct, sci, values

TROP_SHORT = {'SA_tropical': 'tropical South America', 'N_Africa': 'northern Africa', 'S_Africa': 'southern Africa', 'Trop_Asia': 'tropical Asia'}
PNAME = {'CT2026': 'CT2026', 'CAMS_surface': 'CAMS in situ', 'CAMS_satellite': 'CAMS satellite', 'Jena_r57_v2025': 'Jena CarboScope',
         'MIP_LNLGOGIS_EnsMean': 'the OCO-2 MIP mean'}


def ms_values():
    V = values()
    J = mc.J
    ext = json.loads((mc.MS/'external/external_values.json').read_text())
    lead = []
    for k, name in PNAME.items():
        d = J['r1_regional_products']['products'][k].get('2015')
        if d is None or 'event_Jul_y0_Jun_y1' not in d:
            continue
        r = d['event_Jul_y0_Jun_y1']['regions']
        top = max(mc.TROP, key=lambda t: r[t])
        lead.append('%s in %s' % (TROP_SHORT[top], name))
    V['lead15_en'] = '; '.join(lead)
    g = J['r1r2_global']['gcb_anomalies']['ocean sink']['events']
    V['oc_absmax'] = n(max(abs(g[e]['two_year_sum']) for e in ('1997', '2015', '2023')))
    f = J['r2_forecast_2027']['forecasts']['global_growth']['2027']['enso_attributable_PgC']
    V['enso27_ppm'] = n(f['median']/2.124)
    sy = [J['r3_buffer']['B']['events'][y]['sink_years'] for y in ('1997', '2015', '2023')]
    V['sy_lo'], V['sy_hi'] = n(min(sy)), n(max(sy))
    mo = ext['met_office_2027_mlo']
    V.update(mo_rise=n(mo['rise_ppm']), mo_unc=n(mo['uncertainty_ppm']), mo_level=n(mo['level_ppm'], 1),
             mo_elnino=n(mo['rise_ppm']-mo['rise_without_el_nino_ppm']), mo_noel=n(mo['rise_without_el_nino_ppm']),
             mo_time=mo['published_utc'][11:16]+' UTC',
             frozen_time=ext['this_study_frozen_forecast_file']['mtime_utc'][11:16]+' UTC')
    more_values(V, J)
    posthoc13(V, J)
    posthoc14(V, J)
    posthoc15(V, J)
    lab = mc.MS/'text'/'si_labels.json'          # written by ms_si_build.py (Supplementary Table/Figure numbers)
    if lab.exists():
        for kind, d in json.loads(lab.read_text()).items():
            for k, v in d.items():
                V['si_%s_%s' % (kind, k)] = v
    return V


def oni_events(J):
    """Warm episodes (consecutive months with ONI >= 0.5) since 1980 and their peak, as counted in r3_buffer.py section C."""
    oni = mc.oni()
    runs, cur = [], []
    for ym in sorted(oni):
        if ym[0] < 1980:
            continue
        if oni[ym] >= 0.5:
            cur.append((ym, oni[ym]))
        elif cur:
            runs.append(cur)
            cur = []
    if cur:
        runs.append(cur)
    return [(r[0][0], max(r, key=lambda x: x[1])) for r in runs]


def more_values(V, J):
    """Manuscript-only values added 2026-11-09 (Methods, Table 1, corrected statements); all read from the same result files."""
    ev = oni_events(J)
    y0_of = lambda pk: pk[0][0] if pk[0][1] >= 7 else pk[0][0]-1  # noqa: E731  (onset year of the peak winter)
    strong = [pk for _, pk in ev if pk[1] >= 1.5]
    assert len(strong) == J['r3_buffer']['C']['n_strong_events_1980_2026'], strong
    V['strong_list'] = ', '.join('%d–%02d' % (y0_of(pk), (y0_of(pk)+1) % 100) for pk in strong)
    peaks = {str(y0_of(pk)): pk for _, pk in ev}
    for y0 in ('1982', '1987', '1991', '1997', '2009', '2015', '2023', '2026'):
        V['oni_pk'+y0] = n(peaks[y0][1])
    V['oni_last'] = '%d-%02d' % max(mc.oni())
    # current event (timeliness sentence): latest ONI season and the years with higher values since the start of the record
    oni = mc.oni()
    last = max(oni)
    month = ('January', 'February', 'March', 'April', 'May', 'June', 'July', 'August', 'September', 'October', 'November', 'December')
    V['oni_now'] = n(oni[last])
    V['oni_now_season'] = '%s–%s %d' % (month[(last[1]-2) % 12], month[last[1] % 12], last[0])
    above = sorted({ym[0] for ym, v in oni.items() if v > oni[last] and ym[0] < last[0]})
    assert above == [2015, 2016], above   # the sentence says "exceeded only in 2015–16"
    V['oni_above'] = '%d–%02d' % (above[0], above[1] % 100)
    V['oni_first_y'] = str(min(oni)[0])
    g = J['r1r2_global']['gcb_anomalies']
    for y0 in ('1982', '1991'):
        V['g%su' % y0] = n(g['atmospheric growth']['events'][y0]['two_year_sum'])
    o = J['oco2_anomaly']
    V['oco_nneu'], V['oco_nmon'] = str(o['n_neutral_months']), str(o['n_months_with_file'])
    sd = J['r1_drivers']['event_window_anomaly_in_sd']
    regs = ('SA_tropical', 'N_Africa', 'S_Africa', 'Trop_Asia', 'EQAS')
    combos = [(r, e) for r in regs for e in ('2009', '2015', '2023')]
    V['dr_tpos'] = str(sum(sd['t2m_K'][r][e] > 0 for r, e in combos))
    V['dr_sneg'] = str(sum(sd['soilwater_root_m3m3'][r][e] < 0 for r, e in combos))
    V['dr_vpos'] = str(sum(sd['vpd_kPa'][r][e] > 0 for r, e in combos))
    V['dr_ncomb'] = str(len(combos))
    d = J['r1_process_split']['ct2026_grid_vs_tc23_tropical_land']
    V['ct_grid_diff'] = n(max(abs(a-b) for a, b in d.values()))
    V['a8fire_r2009'] = V['a8fire_lo2009'] if V['a8fire_lo2009'] == V['a8fire_hi2009'] else V['a8fire_lo2009']+'–'+V['a8fire_hi2009']
    A = J['r3_buffer']['A_gfed_tropical_regions_above_1.5x']
    for y in ('1997', '2015', '2023', '2026'):
        V['gf15_'+y] = str(A['years'][y]['n_regions_above_1.5x'])
        V['gfeq_'+y] = n(A['years'][y]['ratio_to_neutral_mean']['EQAS'], 1)
    V['gf15_n'] = str(len(A['neutral_mean_TgC']))
    for y in ('1997', '2015', '2026'):
        assert [r for r, x in A['years'][y]['ratio_to_neutral_mean'].items() if x > 1.5] == ['EQAS'], y
    assert J['oco2_anomaly']['windows']['Trop_Asia|LG']['2026_Jul_Sep']['detected']
    sel = J['r2_model_selection']['models']
    V['sel_m1'], V['sel_m2'], V['sel_m3'] = (n(sel[k]['loeo_rmse'], 3) for k in ('M1_nino34_ersst', 'M2_roni', 'M3_nino34_plus_tropical_land_t2m'))
    assert J['r2_model_selection']['selected'] == 'M1_nino34_ersst'
    f = J['r2_forecast_2027']
    dg = f['observed_nino34_jul_oct_2026']['diagnostics']
    V['fc_delta'] = n(dg['delta'], 3)
    V['fc_map_a'], V['fc_map_b'] = n(dg['oisst_map_intercept_slope'][0], 3), n(dg['oisst_map_intercept_slope'][1], 3)
    V['fc_map_sd'] = n(dg['oisst_map_resid_sd'])
    em = f['emissions_PgC']
    V['fc_fosgr'] = pctf(em['fossil_growth_2015_2024_per_yr'], 1)
    V['fc_luc'] = n(em['luc_2025_2026_2027'])
    V['fc_cm'] = pctf(em['carbon_monitor_jan_aug_2026_over_2025']-1, 1)
    V['mlo_loeo'] = n(f['fits']['mlo_annual_mean_increase']['loeo_rmse'])
    src = J['r1_ocean_sources']['sources']
    fr = []
    for ev in ('1997', '2015', '2023'):
        vals = [v['two_year_anomaly_PgC'][ev] for v in src.values() if v.get('two_year_anomaly_PgC') and ev in v['two_year_anomaly_PgC']]
        fr.append(max(abs(x) for x in vals)/abs(gcb(ev)['residual_land']))
    V['oc_frac_max'] = pct(max(fr))
    # 2026-11-09 (more assertive wording): counts and ratios behind the strengthened statements
    rat = [-gcb(ev)['residual_land']/gcb(ev)['atmospheric growth'] for ev in ('1997', '2015', '2023')]
    V['rl_ratio_lo'], V['rl_ratio_hi'] = n(min(rat)), n(max(rat))
    h1 = J['r1_regional_products']['H1']
    V['h1_pos'], V['h1_tot'] = str(sum(h1[e]['n_positive'] for e in h1)), str(sum(h1[e]['n_products'] for e in h1))
    sync = [d['n_source_of_4'] == 4 for ev in ('2015', '2023')
            for d in J['r3_buffer']['A_inversions_tropical_regions_with_source'][ev].values()]
    V['sync_pos'], V['sync_tot'] = str(sum(sync)), str(len(sync))
    alt = [V['a8alt_pos'+ev].split('/') for ev in ('2009', '2015', '2023')]
    V['alt_pos'], V['alt_tot'] = str(sum(int(a) for a, _ in alt)), str(sum(int(b) for _, b in alt))
    ext = json.loads((mc.MS/'external/external_values.json').read_text())['met_office_2027_mlo']
    mlo = J['r2_forecast_2027']['forecasts']['mlo_annual_mean_increase']['2027']['ppm_per_yr']['median']
    V['mo_diff'] = n(abs(mlo-ext['rise_ppm']))
    C = J['r3_buffer']['C']
    V['buf_ratio'] = n(C['loss_fraction_of_30yr_sink']['k_emp']/C['buffer_reference'], 1)
    V['k1_ratio'] = n(C['loss_fraction_of_30yr_sink']['1']/C['buffer_reference'], 1)
    g = mc.noaa_growth()
    rec = J['r2_forecast_2027']['forecasts']['global_growth']['2027']['record_observed']
    second = max((v, y) for y, v in g.items() if y != rec['year'])
    V['gl_2nd'], V['gl_2nd_y'] = n(second[0]), str(second[1])
    med = J['r2_forecast_2027']['forecasts']['global_growth']['2027']['ppm_per_yr']['median']
    assert second[0] < med < rec['value']   # the median would rank second, after the record
    V['gl_first_y'] = str(min(g))
    rk = J['r3_buffer_risk']['combinations']           # addendum 11 (not pre-specified)
    sens = [c for k, c in rk.items() if k != 'L0xF0']
    V['rk_p2'] = pct(rk['L0xF0']['p_exceed']['0.02'])
    V['rk_p2_lo'], V['rk_p2_hi'] = pct(min(c['p_exceed']['0.02'] for c in sens)), pct(max(c['p_exceed']['0.02'] for c in sens))
    V['rk_p10'] = pct(rk['L0xF0']['p_exceed']['0.1'])
    V['rk_b90'] = pct(rk['L0xF0']['buffer_needed']['p90'])
    V['rk_b90_lo'] = pct(min(c['buffer_needed']['p90'] for c in sens))
    V['rk_b90_hi'] = pct(max(c['buffer_needed']['p90'] for c in sens))
    V['rk_pk0'] = pct(rk['L0xF0']['p_K0'], 1)
    cb = json.loads((mc.MS/'external/external_values.json').read_text())['california_forest_protocol_natural_risk_buffer']
    lo, hi = cb['wildfire'][0]+cb['disease_and_insects']+cb['other_catastrophic_events'], cb['wildfire'][1]+cb['disease_and_insects']+cb['other_catastrophic_events']
    V['carb_lo'], V['carb_hi'] = pct(lo), pct(hi)                       # natural-risk contributions of the California protocol
    cur = rk['L0xF0']['exceedance_curve']
    import numpy as np
    pe = [float(np.interp(v, cur['buffer_share'], cur['p_exceed'])) for v in (hi, lo)]   # read off the stored curve
    V['rk_pcarb'] = '%s–%s' % (pct(pe[0]), pct(pe[1]))
    V['rk_ndraw'] = '{:,}'.format(J['r3_buffer_risk']['n_draws'])
    ps_ = J['r1_process_split']['products']
    shares = [ps_[k]['fire_gfed51'][ev]['tropical_land']/ps_[k]['net'][ev]['tropical_land']
              for k in ('CT2026_grid', 'CAMS_surface', 'CAMS_satellite', 'Jena_r57_v2025', 'MIP_LNLGOGIS_EnsMean')
              for ev in ('2009', '2015', '2023') if ev in ps_[k]['net']]
    V['nf_min_share'] = pct(1-max(shares))             # smallest non-fire share of the tropical release, any product and event
    X = J['r3_credit_exposure']                        # addendum 12 (not pre-specified)
    W0 = X['credits']['weights']['W0_issued_snapshot']
    V['cx_mt'], V['cx_n'] = n(sum(W0.values())/1e6, 0), str(len(W0))
    for ev in ('2015', '2023'):
        sh = X['exposure'][ev]['credit_shares']
        s0 = sh['W0_issued_snapshot']
        V['cx_all'+ev] = pct(s0['net_all_source'])
        V['cx_maj'+ev] = '>99%' if s0['net_majority_source'] > 0.995 else pct(s0['net_majority_source'])
        V['cx_nf'+ev], V['cx_soil'+ev] = pct(s0['nonfire_all_source']), pct(s0['soil_below_minus1sd'])
        oth = [v['net_all_source'] for k, v in sh.items() if k != 'W0_issued_snapshot']
        V['cx_all_lo'+ev], V['cx_all_hi'+ev] = pct(min(oth)), pct(max(oth))
        V['cx_np'+ev] = str(len(X['exposure'][ev]['products']))
    hb = J['planb_h2b_2023_2024_add1']
    at = hb['annual_trop_asia_PgC_yr']
    off = [at['noOGind'][y]-at['all'][y] for y in at['all']]
    V['off_lo'], V['off_hi'], V['off_n'] = n(min(off)), n(max(off)), str(len(off))
    d15 = J['h2_trop_asia']['difference_all_minus_noOGind']
    V['h2_dmax'] = n(max(abs(d15), abs(hb['difference_all_minus_noOGind'])))
    m = J['planb_met_validate_20260831_v2']['vars']['PS']
    V['met_ps_rel'] = sci(m['mean_cell_rel'])
    V['met_ps_max'] = n(m['max_abs_diff'], 0)
    c3 = J['planb_check3_result']['months']
    V['c3_bitwise'] = 'yes' if all(v['bitwise_identical_fraction'] == 1.0 for mo in c3.values() for k, v in mo.items()
                                   if isinstance(v, dict) and 'bitwise_identical_fraction' in v) else 'no'
    assert V['c3_bitwise'] == 'yes'


A14 = (('ADDENDUM_14_R1_FIRE4_SPLIT_20261121.md', '2eb94cf6', ''), ('ADDENDUM_B6a_14a_FIRE4_ON_SERVER_20261121.md', '59c4ac5d', 'a'),
       ('ADDENDUM_B6b_14b_GFED41S_BETA_CLASSES_20261121.md', '4ef198ab', 'b'))
F4NAMES = ('CT2026_grid', 'CAMS_surface', 'CAMS_satellite', 'Jena_r57_v2025', 'MIP_LNLGOGIS_EnsMean')


def fire4():
    """Addendum 14 result (manuscript/source_data_posthoc/r1_fire4_split.json), checked against SHA256SUMS and the frozen documents."""
    import hashlib
    sd = mc.MS/'source_data_posthoc'
    sums = dict(line.split()[::-1] for line in (sd/'SHA256SUMS').read_text().splitlines() if line.strip())
    raw = (sd/'r1_fire4_split.json').read_bytes()
    assert hashlib.sha256(raw).hexdigest() == sums['r1_fire4_split.json']
    R = json.loads(raw)
    for fn, pre, _ in A14:
        h = mc.protocol_digest(fn)
        assert h.startswith(pre) and R['docs_sha256'][fn] == h, fn
    return R


def posthoc14(V, J):
    """Addendum 14 (post hoc, 2026-11-21; corrections 14a and 14b written before any GFED4.1s result): the fire / non-fire split of
    addendum 8 with GFED4.1s fire instead of GFED5.1."""
    import hashlib
    R = fire4()
    for fn, _, tag in A14:
        V['sha_a14'+tag] = mc.protocol_digest(fn)
    p, ps = R['products'], J['r1_process_split']['products']
    for k, d in p.items():                                     # net and GFED5.1 values are those of addendum 8
        for ev, e in d['events'].items():
            assert abs(e['net_tropical']-ps[k]['net'][ev]['tropical_land']) < 1e-12, (k, ev)
            assert abs(e['fire_gfed51_tropical']-ps[k]['fire_gfed51'][ev]['tropical_land']) < 1e-12, (k, ev)
    allsh = []
    for ev in ('2009', '2015', '2023'):
        es = [p[k]['events'][ev] for k in F4NAMES if ev in p[k]['events']]
        assert len(es) == R['summary'][ev]['n_products'] == int(V['a8n'+ev]), ev
        fire, nf, sh = [e['fire_gfed41s_tropical'] for e in es], [e['nonfire_gfed41s_tropical'] for e in es], [e['share_gfed41s'] for e in es]
        allsh += sh
        V['f4fire_lo'+ev], V['f4fire_hi'+ev] = n(min(fire)), n(max(fire))
        V['f4nf_lo'+ev], V['f4nf_hi'+ev] = n(min(nf)), n(max(nf))
        V['f4sh_lo'+ev], V['f4sh_hi'+ev] = pct(min(sh)), pct(max(sh))
    eq = [p[k]['events']['2015']['eqas_fire_gfed41s'] for k in F4NAMES]
    V['f4eq_lo'], V['f4eq_hi'] = n(min(eq)), n(max(eq))
    sh5 = [e['share_gfed51'] for d in p.values() for e in d['events'].values()]
    assert max(allsh) < max(sh5) and pct(max(sh5)) == V['a8sh_hi2015']          # "at most" of the abstract holds for both products
    assert V['nf_min_share'] == pct(1-max(sh5))                                  # and so does the smallest non-fire share


A15 = ('ADDENDUM_15_R1R2_REGRESSION_SE_20261122.md', '084b1882dfcd364acc259277cad5deb59fe3716d73cd045e7a8dc496ee31271f')
DRV4 = ('t2m_K', 'vpd_kPa', 'soilwater_root_m3m3', 'sw_down_Wm2')


def reg15():
    """Addendum 15 result (manuscript/source_data_posthoc/r1r2_posthoc_15.json), checked against SHA256SUMS and the frozen addendum."""
    import hashlib
    sd = mc.MS/'source_data_posthoc'
    sums = dict(line.split()[::-1] for line in (sd/'SHA256SUMS').read_text().splitlines() if line.strip())
    raw = (sd/'r1r2_posthoc_15.json').read_bytes()
    assert hashlib.sha256(raw).hexdigest() == sums['r1r2_posthoc_15.json']
    assert mc.protocol_digest(A15[0]) == A15[1]
    R = json.loads(raw)
    assert R['addendum15_sha256'] == A15[1]
    return R


def ci_txt(lo, hi, d=2):
    return ('%s–%s' % (n(lo, d), n(hi, d))) if lo >= 0 else ('%s to %s' % (n(lo, d), n(hi, d)))


def posthoc15(V, J):
    """Addendum 15 (post hoc, 2026-11-22): standard errors and 90% block-bootstrap intervals of the growth-rate regression M1 and of
    the standardized driver regressions."""
    R = reg15()
    V['sha_a15'] = R['addendum15_sha256']
    m = R['M1_growth_rate']
    stored = J['r1r2_global']['regression']['M1_nino34_ersst']['coef_intercept_E_N']
    assert m['reproduces_stored_fit'] and max(abs(a-b) for a, b in zip(m['coef'].values(), stored)) < 1e-9
    for i, k in enumerate(('intercept', 'E_ppm_per_yr', 'N_degC')):
        V['m15_se%d' % i] = n(m['se_ols'][k], 3)
        V['m15_ci%d' % i] = ci_txt(*m['ci90_block_bootstrap'][k])
    V['m15_rho1'] = n(m['residual_lag1_autocorrelation'])
    D = R['driver_regressions']['products']
    st = J['r1_drivers']['flux_relation_nonfire']
    nz = {p: 0 for p in D}
    for p, regs in D.items():
        for reg, v in regs.items():
            assert all(abs(v['coef'][c]-st[p][reg]['std_regression'][c]) < 1e-9 for c in DRV4)          # tolerance of addendum 15
            nz[p] += sum(v['ci90_excludes_zero'].values())
    V['d15_n'] = str(sum(len(regs)*len(DRV4) for regs in D.values()))
    V['d15_nz'] = str(sum(nz.values()))
    tpos = {p: sum(1 for v in regs.values() if v['ci90_block_bootstrap']['t2m_K'][0] > 0) for p, regs in D.items()}
    V['d15_tpos_j'], V['d15_tpos_ct'], V['d15_tpos_cams'] = (str(tpos[p]) for p in ('Jena_r57_v2025', 'CT2026_grid', 'CAMS_surface'))
    j = D['Jena_r57_v2025']['SA_tropical']['ci90_block_bootstrap']
    V['d15_jsa_t'], V['d15_jsa_v'] = ci_txt(*j['t2m_K']), ci_txt(*j['vpd_kPa'])
    assert V['dr_j_sa_t'] == n(D['Jena_r57_v2025']['SA_tropical']['coef']['t2m_K'], 2, True)


def pctf(x, d=0):
    s = ('%+.' + str(d) + 'f%%') % (100*x)
    return s.replace('-', '−')




def posthoc13(V, J):
    """Addendum 13 (post hoc, 2026-11-21): buffer comparison net of the repayment of the companion analysis, minimum detectable effect
    of the peat-policy comparison, leave-one-event-out residuals, fire windows; and the 1987-88 episode and products (re-presentation)."""
    import hashlib
    sd = mc.MS/'source_data_posthoc'
    sums = dict(line.split()[::-1] for line in (sd/'SHA256SUMS').read_text().splitlines() if line.strip())
    raw = (sd/'r3_posthoc_13.json').read_bytes()
    assert hashlib.sha256(raw).hexdigest() == sums['r3_posthoc_13.json']
    R = json.loads(raw)
    add = mc.doc('ADDENDUM_13_R3_REVISION_POSTHOC_20261121.md')
    V['sha_a13'] = mc.protocol_digest(add.name)
    assert V['sha_a13'] == R['addendum_sha256']
    nz = lambda x, d=2: n(x, d).replace('−0.00', '0.00').replace('-0.00', '0.00')  # noqa: E731  (no negative zero)
    rng = lambda a, b, d=2: (nz(a, d)+'–'+nz(b, d)) if a >= 0 else (nz(a, d)+' to '+nz(b, d))  # noqa: E731
    b = R['13_1_net_buffer']
    for y in ('1997', '2015', '2023'):
        e = b['events'][y]
        r, nt = list(e['R'].values()), list(e['net_sink_years'].values())
        V['nb_R'+y] = rng(min(r), max(r))
        V['nb_net'+y] = rng(min(nt), max(nt))
        V['nb_netsh'+y] = rng(100*min(nt)/30, 100*max(nt)/30, 1)+'%'
    V['nb_mean'] = n(b['mean_net_sink_years_three_events_Bm'])
    V['nb_sh1'] = pct(b['share_one_event_mean_net'], 1)
    V['nb_shk'] = pct(b['share_k_emp_mean_net'], 1)
    V['nb_r1'] = n(b['share_one_event_mean_net']/b['buffer_reference'], 1)
    V['nb_rk'] = n(b['share_k_emp_mean_net']/b['buffer_reference'], 1)
    gpool = b['generic_event_pooled_R2']
    V['nb_poolR'] = n(gpool['R'])
    V['nb_gen_k'] = pct(gpool['share_k_emp']['pooled_mean'], 1)
    V['nb_gen_k_rng'] = '%s–%s' % (pct(gpool['share_k_emp']['B5_p95_R'], 1), pct(gpool['share_k_emp']['B5_p5_R'], 1))
    m = R['13_2_peat_policy_mde']
    V['mde_gpcp'] = pct(m['gpcp_jaso_main']['mde_relative_reduction'])
    lo, hi = sorted((m['imerg_jaso']['mde_relative_reduction'], m['imerg_jas']['mde_relative_reduction']))
    V['mde_imerg'] = '%s–%s' % (pct(lo), pct(hi))
    l = R['13_3_loeo_residuals']
    V['loeo_mean'] = ('+' if l['mean'] > 0 else '')+n(l['mean'])
    V['loeo_npos'], V['loeo_n'] = str(l['n_positive']), str(l['n'])
    V['loeo_max'], V['loeo_max_y'] = n(l['max']), l['max_year']
    V['fc27_hi_bias'] = n(l['forecast_2027_plus_max_residual'])
    f = R['13_4_fire_windows']
    V['fw23_18'], V['fw23_12'] = n(f['2023']['B_jul_y0_to_dec_y1_PgC']), n(f['2023']['R1_jul_jun_median_PgC'])
    V['fw23_diff'] = n(f['2023']['difference_approx_jul_dec_y1_PgC'])
    V['fw15_diff'] = n(abs(f['2015']['difference_approx_jul_dec_y1_PgC']))
    # re-presentation: the 1986-88 warm episode and the 1987-88 losses of the two inversions that cover it (companion analysis)
    oni = mc.oni()
    run = [k for k in sorted(oni) if (1986, 1) <= k <= (1988, 12) and oni[k] >= 0.5]
    month = ('January', 'February', 'March', 'April', 'May', 'June', 'July', 'August', 'September', 'October', 'November', 'December')
    V['ep87_start'], V['ep87_end'] = '%s %d' % (month[run[0][1]-1], run[0][0]), '%s %d' % (month[run[-1][1]-1], run[-1][0])
    assert all(oni[(1987, mm)] >= 0.5 for mm in range(1, 13))
    rp = mc.MS.parent/'manuscript_repay'/'source_data'
    rsums = dict(line.split()[::-1] for line in (rp/'SHA256SUMS').read_text().splitlines() if line.strip())
    raw = (rp/'repay_products.json').read_bytes()
    assert hashlib.sha256(raw).hexdigest() == rsums['repay_products.json']
    P = json.loads(raw)['products']
    L87 = [P[k]['events']['1987']['global_land']['L'] for k in ('CAMS_surface', 'Jena_r57_v2025')]
    assert not any(P[k]['events']['1987']['global_land']['clear_loss'] for k in ('CAMS_surface', 'Jena_r57_v2025'))
    V['inv87'] = '%s–%s' % (n(min(L87), 1), n(max(L87), 1))


if __name__ == '__main__':
    V = ms_values()
    for k in ('lead15_en', 'oc_absmax', 'enso27_ppm', 'mo_rise', 'mo_unc', 'mo_elnino', 'mo_time', 'frozen_time', 'extra_more'):
        print(k, '=', V.get(k))
