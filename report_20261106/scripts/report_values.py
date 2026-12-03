"""Every number quoted in the report text, read from source_data/ (no hand-typed results)."""
import statistics

from common import TROP, TROP_CN, J, noaa_growth

PGC_GTCO2 = 3.664


def n(x, d=2, sign=False):
    s = ('%+.*f' if sign else '%.*f') % (d, x)
    return s.replace('-', '−')


def pct(x, d=0):
    return n(100*x, d)+'%'


def gcb(ev):
    g = J['r1r2_global']['gcb_anomalies']
    s = {k: v['events'][ev]['two_year_sum'] for k, v in g.items()}
    s['residual_land'] = (s['fossil emissions excluding carbonation']+s['land-use change emissions']-s['atmospheric growth']
                          - s['ocean sink']-s['cement carbonation sink'])
    return s


def r1_values(V):
    d = J['r1r2_global']
    V['lag'] = str(d['lag']['lag_months'])
    V['lag_r'] = n(d['lag']['corr_by_lag'][V['lag']])
    V['lag_r_novolc'] = n(d['lag']['corr_by_lag_without_volcanic_descriptive'][str(d['lag']['lag_without_volcanic_descriptive'])])
    for ev in ('1987', '1997', '2009', '2015', '2023'):
        s = gcb(ev)
        V['g'+ev] = n(s['atmospheric growth'], 2, True)
        V['g'+ev+'u'] = n(s['atmospheric growth'], 2)
        V['rl'+ev] = n(s['residual_land'], 2, True)
        V['dg'+ev] = n(s['land sink'], 2, True)
        V['oc'+ev] = n(s['ocean sink'], 2, True)
        V['luc'+ev] = n(s['land-use change emissions'], 2, True)
        V['bim'+ev] = n(s['budget imbalance'], 2, True)
    m1, m2 = d['regression']['M1_nino34_ersst'], d['regression']['M2_roni']
    b = m1['coef_intercept_E_N']
    V.update(m1_b0=n(b[0], 3), m1_b1=n(b[1], 3), m1_b2=n(b[2], 3), m1_r2=n(m1['r2']), m1_loeo=n(m1['loeo_rmse']),
             m1_loyo=n(m1['loyo_rmse']), m1_n=str(m1['n_years']), m2_loeo=n(m2['loeo_rmse']))
    sel = J['r2_model_selection']
    V['m3_loeo'] = n(sel['M3']['loeo_rmse'], 3)
    V['m1_loeo3'] = n(m1['loeo_rmse'], 3)
    V['m_selected'] = sel['selected']
    h = m1['loeo_heldout']['2023']['2024']
    V['obs2024'], V['pred2024'] = n(h['observed']), n(h['predicted'])
    g = noaa_growth()
    V['obs2025'] = n(g[2025])
    errs = [abs(r['observed']-r['predicted']) for ev in m1['loeo_heldout'].values() for r in ev.values()]
    V['loeo_maxerr'] = n(max(errs))
    # regional
    rp = J['r1_regional_products']
    h1 = rp['H1']
    for ev in ('2009', '2015', '2023'):
        v = h1[ev]['tropical_land_by_product']
        V['h1n_'+ev] = '%d/%d' % (h1[ev]['n_positive'], h1[ev]['n_products'])
        V['tl_lo_'+ev], V['tl_hi_'+ev] = n(min(v.values())), n(max(v.values()))
    v15 = {k: x for k, x in h1['2015']['tropical_land_by_product'].items() if k != 'this_project_2015_2020'}
    V['tl5_lo_2015'], V['tl5_hi_2015'] = n(min(v15.values())), n(max(v15.values()))
    mip = [m['event_Jul_y0_Jun_y1']['tropical_land'] for m in rp['mip_members_descriptive'].values()]
    V.update(mip_n=str(len(mip)), mip_pos=str(sum(x > 0 for x in mip)), mip_med=n(statistics.median(mip)), mip_lo=n(min(mip)),
             mip_hi=n(max(mip)), own15=n(h1['2015']['tropical_land_by_product']['this_project_2015_2020']))
    lead = {}
    for ev in ('2015', '2023'):
        for k, w in rp['products'].items():
            if ev in w and 'event_Jul_y0_Jun_y1' in w[ev]:
                r = w[ev]['event_Jul_y0_Jun_y1']['regions']
                lead[(k, ev)] = TROP_CN[max(TROP, key=lambda t: r[t])]
    V['lead15'] = '、'.join('%s %s' % (lab, lead[(k, '2015')]) for k, lab in
                           (('CT2026', 'CT2026'), ('CAMS_surface', 'CAMS 地面'), ('CAMS_satellite', 'CAMS 卫星'),
                            ('Jena_r57_v2025', 'Jena'), ('MIP_LNLGOGIS_EnsMean', 'MIP')))
    more = 0
    both = [k for k in rp['products'] if '2015' in rp['products'][k] and '2023' in rp['products'][k]
            and 'event_Jul_y0_Jun_y1' in rp['products'][k]['2015']]
    for k in both:
        ex = [sum(v for t, v in rp['products'][k][ev]['event_Jul_y0_Jun_y1']['regions'].items() if t not in TROP) for ev in ('2015', '2023')]
        more += ex[1] > ex[0]
    V['extra_more'] = '%d/%d' % (more, len(both))
    ct = rp['products']['CT2026']
    V['ct_ext23'] = n(sum(v for t, v in ct['2023']['event_Jul_y0_Jun_y1']['regions'].items() if t not in TROP), 2, True)
    h2 = J['h2_trop_asia']
    V.update(h2_all=n(h2['event_anomaly_PgC_yr']['all'], 2, True), h2_no=n(h2['event_anomaly_PgC_yr']['noOGind'], 2, True),
             h2_diff=n(h2['difference_all_minus_noOGind']), h2_verdict=h2['H2'])


def oco_values(V):
    w = J['oco2_anomaly']['windows']
    for k, tag in (('SA_tropical|LN', 'sa_ln'), ('SA_tropical|LG', 'sa_lg'), ('N_Africa|LN', 'na_ln'), ('N_Africa|LG', 'na_lg'),
                   ('S_Africa|LN', 'saf_ln'), ('S_Africa|LG', 'saf_lg'), ('Trop_Asia|LN', 'ta_ln'), ('Trop_Asia|LG', 'ta_lg'),
                   ('trop_Atlantic|OG', 'atl'), ('trop_Pacific|OG', 'pac'), ('trop_Indian|OG', 'ind')):
        for win, wt in (('2015-16', '15'), ('2023-24', '23'), ('2026_Jul_Sep', '26')):
            V['%s_%s' % (tag, wt)] = n(w[k][win]['mean_ppm'], 2, True)
            V['%s_%s_se' % (tag, wt)] = n(w[k][win]['se_ppm'])
        for y in ('2015', '2023', '2026'):
            V['%s_jas%s' % (tag, y[2:])] = n(w[k]['Jul_Sep_same_months'][y], 2, True)
    det = {win: [k for k in w if w[k][win]['detected']] for win in ('2015-16', '2023-24', '2026_Jul_Sep')}
    V['det23_land'] = str(sum(1 for k in det['2023-24'] if not k.endswith('OG')))
    sa = J['oco2_anomaly']['sign_agreement']
    same = [v['oco2_LN_LG_same_sign'] for ev in sa.values() for v in ev.values()]
    V['lnlg_same'] = '%d/%d' % (sum(same), len(same))
    V['oco_months'] = str(J['oco2_anomaly']['n_months_with_file'])


def r2_values(V):
    f = J['r2_forecast_2027']
    fc = f['forecasts']
    for t, tag in (('global_growth', 'gl'), ('mlo_annual_mean_increase', 'mlo')):
        for y in ('2026', '2027'):
            q = fc[t][y]['ppm_per_yr']
            V['%s%s' % (tag, y[2:])] = n(q['median'])
            V['%s%s_lo' % (tag, y[2:])], V['%s%s_hi' % (tag, y[2:])] = n(q['p10_p90'][0]), n(q['p10_p90'][1])
            V['%s%s_lo95' % (tag, y[2:])], V['%s%s_hi95' % (tag, y[2:])] = n(q['p2.5_p97.5'][0]), n(q['p2.5_p97.5'][1])
            V['%s%s_p' % (tag, y[2:])] = pct(fc[t][y]['record_observed']['p_exceed'], 1 if y == '2026' else 0)
            V['%s_rec' % tag] = n(fc[t][y]['record_observed']['value'])
        mb = fc[t]['2027']['median_by_basis']
        V['%s27_a' % tag], V['%s27_b' % tag] = n(mb['a_oni_recursion']), n(mb['b_oisst_mapped'])
    cb = fc['global_growth']['2027']['central_by_basis_model']
    V['nmme_rng'] = n(max(max(v for k, v in cb.items() if k.startswith(b))-min(v for k, v in cb.items() if k.startswith(b))
                          for b in ('a_', 'b_')))
    nw = f['N_window_by_basis_and_model']
    V['n26_a'], V['n26_b'] = n(nw['a_oni_recursion|CFSv2']['2026']), n(nw['b_oisst_mapped|CFSv2']['2026'])
    e = fc['global_growth']['2027']['enso_attributable_PgC']
    V.update(enso27=n(e['median'], 1), enso27_lo=n(e['p10_p90'][0], 1), enso27_hi=n(e['p10_p90'][1], 1),
             enso26=n(fc['global_growth']['2026']['enso_attributable_PgC']['median']))
    m = f['mlo_annual_mean_ppm']
    V.update(mlo_2025=n(m['2025_observed']), mlo_2026=n(m['2026_median'], 1), mlo_2027=n(m['2027_median'], 1))
    em = f['emissions_PgC']
    V.update(cm_ratio=n(em['carbon_monitor_jan_aug_2026_over_2025'], 3), e26=n(em['E_2026']), e27=n(em['E_2027']),
             fossil25=n(em['fossil_2025']))
    ob = f['observed_nino34_jul_oct_2026']
    V.update(n34_oct_a=n(ob['a_oni_recursion']['2026-10']), n34_oct_b=n(ob['b_oisst_mapped']['2026-10']),
             oisst_oct=n(ob['diagnostics']['oisst_monthly_2026_jul_oct']['2026-10']), delta=n(ob['diagnostics']['delta'], 3))
    # design 3.4 conversions of the ENSO term (arithmetic on the frozen numbers)
    gt = e['median']*PGC_GTCO2
    idn = J['r3_fire_peat']['conversions']['indonesia_fossil_2024_MtC']
    V.update(enso27_gt=n(gt, 1), enso27_bud170=pct(gt/170., 1), enso27_bud130=pct(gt/130., 1),
             enso27_days=n(e['median']/em['fossil_2025']*365, 0), enso27_idn=n(e['median']*1000/idn, 0), idn_fossil=n(idn, 0))


def r3_values(V):
    r3 = J['r3_fire_peat']
    y = r3['years']
    for yr in ('2006', '2015', '2019', '2023', '2026'):
        d = y[yr]
        V['fire'+yr] = n(d['total_TgC_grid'] if yr == '2026' else d['total_TgC_table'], 0)
        for k, tag in (('peat', 'peat'), ('deforestation', 'defo'), ('tropical_forest', 'tf')):
            V[tag+yr] = n(d[k], 0)
    V['fire1997'] = n(y['1997']['total_TgC_table'], 0)
    V['peatshare15'] = pct(y['2015']['peat']/y['2015']['total_TgC_grid'])
    V['peatshare26'] = pct(y['2026']['peat']/y['2026']['total_TgC_grid'])
    V['missing26'] = '、'.join(d[5:] for d in y['2026']['missing_days'])
    V['unit_chk'] = pct(max(abs(v) for v in r3['nrt_unit_check_rel'].values()), 1)
    c = r3['conversions']
    V.update(peat26_gt=n(c['eqas_2026_peat_GtCO2']), peat15_gt=n(c['eqas_2015_peat_GtCO2']),
             peat26_b170=pct(c['eqas_2026_peat_share_of_budget']['GCB2025'], 2), peat26_b130=pct(c['eqas_2026_peat_share_of_budget']['IGCC2025'], 2),
             fire26_idn=n(c['eqas_2026_total_vs_indonesia_fossil_2024']), fire15_idn=n(c['eqas_2015_total_vs_indonesia_fossil_2015']))
    pc = r3['policy_comparison']
    V.update(gp_pre=n(pc['pre_mean']), gp_post=n(pc['post_mean']), gp_eff=pct(pc['upper_bound_effect'], 1),
             gp_last=r3['gpcp']['last_month'])
    for yr in ('1997', '2006', '2015', '2019', '2023'):
        V['gpdef'+yr] = n(r3['gpcp']['jaso_deficit_mm'][yr], 0)
        V['gpn'+yr] = n(r3['normalised_TgC_per_mm'][yr])
    e = J['r3_fire_peat_era5']
    for yr in ('1997', '2006', '2015', '2019', '2023', '2026'):
        V['edef'+yr] = n(e['era5']['jas_deficit_mm'][yr], 0)
        V['en'+yr] = n(e['normalised_TgC_per_mm'][yr])
    dfc = e['era5']['jas_deficit_mm']
    V['edef_rank26'] = str(1+sum(v > dfc['2026'] for k, v in dfc.items() if k != '2026'))
    V['edef_n'] = str(len(dfc))
    for tag, k in (('w', 'policy_with_2026'), ('wo', 'policy_without_2026')):
        V['e_pre_'+tag], V['e_post_'+tag] = n(e[k]['pre_mean']), n(e[k]['post_mean'])
        V['e_eff_'+tag] = pct(e[k]['upper_bound_effect'])
    gc = e['gpcp_check']
    V.update(e_ratio=n(gc['era5_over_gpcp_jas_clim']), e_r_jas=n(gc['r_era5_jas_vs_gpcp_jas_1991_2025']),
             e_r_jaso=n(gc['r_era5_jas_vs_gpcp_jaso_1991_2025']), e_nyr=str(gc['n_years']),
             e_clim=n(e['era5']['jas_clim_mm_per_day_1991_2020'], 1), g_clim=n(gc['jas_clim_mm_per_day_1991_2020'], 1))
    ov, df = J['r3_era5_gpcp_overlap'], J['r3_era5_gpcp_diff']
    V['r_mon'] = n(ov['r_monthly_anom_1991_2025'])
    o26 = ov['overlap_2026_mm_per_day']
    V['same_sign26'] = '%d/%d' % (sum((v['era5'] > 0) == (v['gpcp'] > 0) for v in o26.values()), len(o26))
    V.update(jj_e=n(df['jan_jun_2026_sum_anom']['era5'], 1), jj_g=n(df['jan_jun_2026_sum_anom']['gpcp'], 1),
             jj_ratio=n(df['jan_jun_2026_sum_anom']['ratio'], 1), jan_z=n(df['diff_2026_z']['2026-01'], 1),
             jj_diff26=n(df['jan_jun_mean_diff_by_year']['2026'], 2), jj_sd=n(df['jan_jun_mean_diff_sd_1991_2025'], 2),
             d_sd=n(df['sd_monthly_diff_1991_2025'], 2))
    adj = dfc['2026']+92.*df['jan_jun_mean_diff_by_year']['2026']
    V.update(edef26_adj=n(adj, 0), en26_adj=n(e['fire_TgC']['2026']/adj))
    for m in ('07', '08', '09'):
        V['ea26_'+m] = n(ov['era5_2026_jul_sep_anom_mm_per_day']['2026-'+m], 1, True)
    V['ea15_10'] = n(ov['era5_2015_jul_oct_anom_mm_per_day']['2015-10'], 1, True)
    t = J['r3_fire_timing']
    mo = t['monthly_TgC']
    V.update(t97_1deg=n(t['annual_TgC']['1997'], 0), t26_aug_oct=n(sum(mo['2026'][7:10]), 0),
             t26_share=pct(sum(mo['2026'][7:10])/sum(mo['2026'])), t15_novdec=pct(sum(mo['2015'][10:12])/sum(mo['2015'])),
             t26_oct=n(mo['2026'][9], 0), t15_oct=n(mo['2015'][9], 0), t15_sep=n(mo['2015'][8], 0), t26_sep=n(mo['2026'][8], 0))
    late = [v for k, v in t['daily_2026_TgC'].items() if k >= '2026-10-25']
    V['t26_late_max'] = n(max(late), 1)
    V['t26_peak'] = n(max(t['daily_2026_TgC'].values()), 1)


def buffer_values(V):
    b = J['r3_buffer']
    A = b['A_inversions_tropical_regions_with_source']
    for ev in ('2015', '2023'):
        V['src_'+ev] = '%d/%d' % (sum(v['n_source_of_4'] == 4 for v in A[ev].values()), len(A[ev]))
    G = b['A_gfed_tropical_regions_above_1.5x']['years']
    for yr in ('1997', '2015', '2023', '2026'):
        V['eqas_x'+yr] = n(G[yr]['ratio_to_neutral_mean']['EQAS'], 2 if yr == '2026' else 1)
        V['nabove'+yr] = str(G[yr]['n_regions_above_1.5x'])
    B, C = b['B'], b['C']
    V['sink_mean'] = n(B['mean_residual_land_sink_2015_2024_PgC_yr'])
    for yr in ('1997', '2015', '2023'):
        V['sy'+yr] = n(B['events'][yr]['sink_years'])
    f = B['forecast_2027_enso_sink_years']
    V.update(sy27=n(f['median']), sy27_lo=n(f['p10_p90'][0]), sy27_hi=n(f['p10_p90'][1]), n_strong=str(C['n_strong_events_1980_2026']),
             k_emp=n(C['k_per_30yr_empirical'], 1), loss_kemp=pct(C['loss_fraction_of_30yr_sink']['k_emp']),
             loss_k1=pct(C['loss_fraction_of_30yr_sink']['1'], 1), buffer=pct(C['buffer_reference']))


def values():
    V = {}
    for fn in (r1_values, oco_values, r2_values, r3_values, buffer_values, imerg_values, add8_values, drivers_values, planb_values,
               planb2026_values):
        fn(V)
    V['peat_vs_enso'] = pct(J['r3_fire_peat']['conversions']['eqas_2026_peat_GtCO2']
                            / (J['r2_forecast_2027']['forecasts']['global_growth']['2027']['enso_attributable_PgC']['median']*PGC_GTCO2))
    return V



def imerg_values(V):
    d = J['r3_imerg_check']
    c1, c2, sup = d['check1_jan_jun_2026'], d['check2_drought_2026'], d['supplement_normalisation']
    V.update(im_mad_e=n(c1['mean_abs_era5_minus_imerg']), im_mad_g=n(c1['mean_abs_gpcp_minus_imerg']),
             im_sum_i=n(c1['sum_anom']['imerg'], 1), im_sum_e=n(c1['sum_anom']['era5'], 1), im_sum_g=n(c1['sum_anom']['gpcp'], 1),
             im_r_e=n(c1['r_monthly_anom_2001_2025']['imerg_vs_era5']), im_r_g=n(c1['r_monthly_anom_2001_2025']['imerg_vs_gpcp']),
             im_ndays=str(d['n_days']), im_nmiss=str(len(d['missing_days'])))
    for yr in ('2006', '2015', '2019', '2023', '2026'):
        V['imj'+yr] = n(c2['imerg_jas_deficit_mm'][yr], 0)
        V['imo'+yr] = n(c2['imerg_jaso_deficit_mm'][yr], 0)
        V['imnj'+yr] = n(sup['jas']['normalised_TgC_per_mm'][yr])
        V['imno'+yr] = n(sup['jaso']['normalised_TgC_per_mm'][yr])
    V['e5b26'], V['e5b15'] = n(c2['era5_jas_deficit_mm_base2001_2020']['2026'], 0), n(c2['era5_jas_deficit_mm_base2001_2020']['2015'], 0)
    r = c2['rank_2026_of']
    V.update(im_rank_j='%d/%d' % tuple(r['imerg_jas']), im_rank_o='%d/%d' % tuple(r['imerg_jaso']), e5_rank='%d/%d' % tuple(r['era5_jas']))
    for tag in ('jas', 'jaso'):
        V['im_pre_'+tag], V['im_post_'+tag] = n(sup[tag]['pre_mean']), n(sup[tag]['post_mean'])
        V['im_eff_'+tag] = pct(sup[tag]['upper_bound_effect'])
    V['im_26_vs_15_jas'] = pct(1-sup['jas']['normalised_TgC_per_mm']['2026']/sup['jas']['normalised_TgC_per_mm']['2015'])
    V['e5_26_vs_15_jas'] = pct(1-J['r3_fire_peat_era5']['normalised_TgC_per_mm']['2026']/J['r3_fire_peat_era5']['normalised_TgC_per_mm']['2015'])


def add8_values(V):
    p = J['r1_process_split']['products']
    names = ['CT2026_grid', 'CAMS_surface', 'CAMS_satellite', 'Jena_r57_v2025', 'MIP_LNLGOGIS_EnsMean']
    for ev in ('2009', '2015', '2023'):
        net = [p[k]['net'][ev]['tropical_land'] for k in names if ev in p[k]['net']]
        fire = [p[k]['fire_gfed51'][ev]['tropical_land'] for k in names if ev in p[k]['net']]
        nf = [p[k]['nonfire_gfed51'][ev]['tropical_land'] for k in names if ev in p[k]['net']]
        share = [f/t for f, t in zip(fire, net)]
        V.update({'a8net_lo'+ev: n(min(net)), 'a8net_hi'+ev: n(max(net)), 'a8fire_lo'+ev: n(min(fire)), 'a8fire_hi'+ev: n(max(fire)),
                  'a8nf_lo'+ev: n(min(nf)), 'a8nf_hi'+ev: n(max(nf)), 'a8sh_lo'+ev: pct(min(share)), 'a8sh_hi'+ev: pct(max(share)),
                  'a8n'+ev: str(len(net))})
        alt = [p[k]['net_alt_baseline'][ev]['tropical_land'] for k in names if ev in p[k]['net_alt_baseline']]
        V['a8alt_pos'+ev] = '%d/%d' % (sum(a > 0 for a in alt), len(alt))
    V['a8eqfire_lo'] = n(min(p[k]['fire_gfed51']['2015']['regions']['TA_EQAS_part'] for k in names))
    V['a8eqfire_hi'] = n(max(p[k]['fire_gfed51']['2015']['regions']['TA_EQAS_part'] for k in names))
    V['a8eqnet_lo'] = n(min(p[k]['net']['2015']['regions']['TA_EQAS_part'] for k in names))
    V['a8eqnet_hi'] = n(max(p[k]['net']['2015']['regions']['TA_EQAS_part'] for k in names))
    V['a8ctnrt'] = n(p['CT_NRT_v2025_1']['net']['2023']['tropical_land'])
    V['a8ct21'] = n(p['CT2026_grid_base2021']['net']['2023']['tropical_land'])
    V['a8eq_capt'] = pct(J['r1_process_split']['eqas_share_in_transcom_trop_asia'])
    o = J['r1_ocean_sources']
    s = o['sources']
    for ev in ('1997', '2015', '2023'):
        vals = [v['two_year_anomaly_PgC'][ev] for k, v in s.items() if v.get('two_year_anomaly_PgC') and ev in v['two_year_anomaly_PgC']]
        V['oc_lo'+ev], V['oc_hi'+ev], V['oc_n'+ev] = n(min(vals), 2, True), n(max(vals), 2, True), str(len(vals))
    cnt = o['counts_positive_anomaly']
    V['oc_mod15'] = '%d/%d' % (cnt['gcb_models']['2015']['n_uptake_up'], cnt['gcb_models']['2015']['n'])
    V['oc_prd15'] = '%d/%d' % (cnt['gcb_fco2_products']['2015']['n_uptake_up'], cnt['gcb_fco2_products']['2015']['n'])
    V['oc_jena15'] = n(s['Jena_r57_v2025']['two_year_anomaly_PgC']['2015'], 2, True)
    sc = J['r1r3_descriptive']['spatial_correlation_11_regions']
    V.update(sc_jena=n(sc['Jena_r57_v2025']['2015-2023']), sc_cams=n(sc['CAMS_surface']['2015-2023']), sc_camss=n(sc['CAMS_satellite']['2015-2023']),
             sc_ct=n(sc['CT2026']['2015-2023'], 2, True))
    cv = J['r1r3_descriptive']['conversions']
    for ev in ('1997', '2015', '2023'):
        a = cv[ev]['atmospheric_growth']
        V.update({'cv_gt'+ev: n(a['GtCO2'], 1), 'cv_b170_'+ev: pct(a['budget_share']['GCB2025'], 1), 'cv_b130_'+ev: pct(a['budget_share']['IGCC2025'], 1),
                  'cv_days'+ev: n(a['days_of_y0_global_fossil'], 0), 'cv_idn'+ev: n(a['x_indonesia_y0_fossil'], 1)})


DRV_REG = ['SA_tropical', 'N_Africa', 'S_Africa', 'Trop_Asia', 'EQAS']


def sci(x, d=1):
    m, e = ('%.*e' % (d, x)).split('e')
    return '%s×10%s' % (m, str(int(e)).translate(str.maketrans('-0123456789', '⁻⁰¹²³⁴⁵⁶⁷⁸⁹')))


def drivers_values(V):
    """Addendum 10 (analysis/r1_drivers.json)."""
    d = J['r1_drivers']
    sd, raw, gh = d['event_window_anomaly_in_sd'], d['event_window_anomaly'], d['ghcn_cams_t2m_event_anomaly_K']
    evs = ('2009', '2015', '2023')
    for yr in evs:
        V['dr_sa_t'+yr[2:]] = n(sd['t2m_K']['SA_tropical'][yr], 1, True)
        V['dr_sa_s'+yr[2:]] = n(sd['soilwater_root_m3m3']['SA_tropical'][yr], 1, True)
    V['dr_na_s15'] = n(sd['soilwater_root_m3m3']['N_Africa']['2015'], 1, True)
    V['dr_eq_s15'] = n(sd['soilwater_root_m3m3']['EQAS']['2015'], 1, True)
    big = d['largest_standardised_driver']
    V['dr_ntl'] = str(sum(big[r][e] == 't2m_K' for r in DRV_REG for e in evs))
    V['dr_ntl_n'] = str(len(DRV_REG)*len(evs))
    diffs = {(r, e): gh[r][e]-raw['t2m_K'][r][e] for r in DRV_REG for e in evs}
    V['dr_gh_max'] = n(max(abs(v) for k, v in diffs.items() if k != ('N_Africa', '2023')))
    V['dr_gh_na23'], V['dr_e5_na23'] = n(gh['N_Africa']['2023']), n(raw['t2m_K']['N_Africa']['2023'])
    V['dr_eq_v26'] = n(sd['vpd_kPa']['EQAS']['2026_Jul_Sep'], 1, True)
    V['dr_eq_s26'] = n(sd['soilwater_root_m3m3']['EQAS']['2026_Jul_Sep'], 1, True)
    f = d['flux_relation_nonfire']
    r2 = [f[p][r]['R2'] for p in ('CT2026_grid', 'CAMS_surface') for r in DRV_REG]
    V['dr_r2_lo'], V['dr_r2_hi'] = n(min(r2)), n(max(r2))
    j = f['Jena_r57_v2025']
    for r, k in zip(DRV_REG, ('sa', 'na', 'saf', 'ta', 'eq')):
        V['dr_j_'+k] = n(j[r]['R2'])
    top = {r: max(j[r]['std_regression'], key=lambda q: abs(j[r]['std_regression'][q])) for r in DRV_REG}
    V['dr_j_tbig'] = str(sum(v == 't2m_K' for v in top.values()))
    V['dr_j_sa_t'] = n(j['SA_tropical']['std_regression']['t2m_K'], 2, True)
    V['dr_j_sa_v'] = n(j['SA_tropical']['std_regression']['vpd_kPa'], 2, True)
    V['dr_nmon'] = str(j['SA_tropical']['n_months'])


def planb_values(V):
    """Plan B (2023 NOT pre-specified: planb addendum 1); H2-B from planb_h2b_2023_2024_add1.json."""
    h = J['planb_h2b_2023_2024_add1']
    assert h['H2B_pre_specified'].startswith('not judged') and h['H2B_post_hoc_addendum1'] in ('robust', 'not_robust')
    V['pb_post'] = '稳健' if h['H2B_post_hoc_addendum1'] == 'robust' else '不稳健'
    a = h['trop_asia_event_anomaly_PgC_yr']
    V['pb_an_all'], V['pb_an_no'] = n(a['all'], 2, True), n(a['noOGind'], 2, True)
    V['pb_an_all3'], V['pb_an_no3'] = n(a['all'], 3, True), n(a['noOGind'], 3, True)
    V['pb_an_diff'] = n(h['difference_all_minus_noOGind'], 3, True)
    V['pb_crit'] = n(0.5*abs(a['all']), 2)
    V['pb_an15_all'] = n(h['descriptive_2015_16_same_baseline']['all'], 2, True)
    V['pb_an15_no'] = n(h['descriptive_2015_16_same_baseline']['noOGind'], 2, True)
    at = h['annual_trop_asia_PgC_yr']
    off = {y: at['noOGind'][y]-at['all'][y] for y in ('2017', '2018', '2020', '2023', '2024')}
    V['pb_off_lo'], V['pb_off_hi'] = n(min(off.values())), n(max(off.values()))
    V['pb_off_ev'] = n((off['2023']+off['2024'])/2, 3)
    V['pb_off_base'] = n((off['2017']+off['2018']+off['2020'])/3, 3)
    reg = h['anomaly_by_region_PgC_yr']['all']
    for r, k in (('SA_tropical', 'sa'), ('N_Africa', 'na'), ('S_Africa', 'saf'), ('Trop_Asia', 'ta')):
        V['pb_r_'+k] = n(reg[r], 2, True)
    V['pb_r_trop'] = n(sum(reg[r] for r in TROP), 2, True)
    P = h['products_2023_event_window_PgC']
    trop = [sum(P[p][r] for r in TROP) for p in P]
    V['pb_p_trop_lo'], V['pb_p_trop_hi'] = n(min(trop), 2, True), n(max(trop), 2, True)
    na = [P[p]['N_Africa'] for p in P]
    V['pb_p_na_lo'], V['pb_p_na_hi'] = n(min(na), 2, True), n(max(na), 2, True)
    V.update(pb_p_ta_ct=n(P['CT2026']['Trop_Asia'], 2, True), pb_p_ta_cams=n(P['CAMS_surface']['Trop_Asia'], 2, True),
             pb_p_ta_camss=n(P['CAMS_satellite']['Trop_Asia'], 2, True), pb_p_ta_jena=n(P['Jena_r57_v2025']['Trop_Asia'], 2, True),
             pb_np=str(len(P)))
    R = {'2018': J['planb_y2018_g3_results'], '2023': J['planb_y2023_results'], '2024': J['planb_y2024_results']}
    for y, r in R.items():
        for c in ('all', 'noOGind', 'oco_only', 'obspack_only'):
            V['pb_%s_%s' % (y, c)] = n(r['trop_asia_B0_PgC_yr'][c], 2, True)
        nf = r['n_fit_groups_per_month']
        V['pb_nf%s_oco' % y] = '{:,}'.format(sum(nf['all']))
        V['pb_nf%s_og' % y] = '{:,}'.format(sum(nf['OGind']))
        V['pb_nf%s_obs' % y] = '{:,}'.format(sum(nf['obspack']))
        c = r['contrasts']['all_B0_minus_A0']
        for g, k in (('obspack_all', 'oa'), ('obspack_remote_surface', 'rs'), ('obspack_free_trop_aircraft', 'ft'), ('tccon_x2019_no_offset', 'tc')):
            V['pb_h%s_%s' % (y, k)] = n(c[g]['mean_site_rmse_difference'], 2, True)
            V['pb_h%s_%s_f' % (y, k)] = '%d/%d' % (round(c[g]['frac_sites_better']*c[g]['n_sites']), c[g]['n_sites'])
    nog = [abs(v['mean_site_rmse_difference']) for y in R for v in R[y]['contrasts']['B0_noOGind_minus_all'].values()
           if isinstance(v, dict) and 'mean_site_rmse_difference' in v]
    V['pb_nog_max'] = n(max(nog), 3)
    s = J['planb_segb_check_2023']
    top = s['top10'][0]
    assert top['cat'] == 'BiomassBurn' and top['M'] == 9 and s['n_over_1e-5'] == 1
    V['pb_c3'] = sci(s['max_global_rel'], 3)
    V['pb_c3_n'] = str(len(s['rows']))
    V['pb_c3_top10'] = pct(top['top10_share_of_L1'])
    la, lo = top['max_cell']
    V['pb_c3_cell'] = '%d°%s、%d°%s' % (abs(la), 'N' if la >= 0 else 'S', abs(lo), 'E' if lo >= 0 else 'W')
    V['pb_c3_cellrel'] = sci(top['max_cell_rel'], 1)
    V['pb_c3_ggc'] = n(top['global_rel']*top['global_PgC_yr']*61/365*1e6, 0)
    V['pb_c3_2018'] = sci(J['planb_add1_gate_2018']['checks']['segB_global_rel_err_max'], 1)
    V['pb_c3_2024'] = sci(J['planb_add1_gate_2024']['checks']['segB_global_rel_err_max'], 1)
    c3 = J['planb_check3_result']
    assert c3['P2']['verdict'] == 'hypothesis holds' and c3['P2']['all_bitwise_identical']
    assert all(v['bitwise_identical'] for v in c3['P1_restart'].values())
    assert J['planb_add1_gate_2018']['gate_pass'] and J['planb_add1_gate_2024']['gate_pass']


def planb2026_values(V):
    """Plan B 2026 (addendum 2 T configuration; descriptive) from planb_compare_2026.json and planb_tconf_2026.json."""
    c = J['planb_compare_2026']
    assert c['labels']['2023'].startswith('NOT pre-specified') and 'ADDENDUM_3a' in c['labels']['2026']
    ja, jl = c['windows']['Jan_Aug'], c['windows']['Jul_Aug']
    for y in ('2015', '2023', '2026'):
        r = ja[y]
        V['p6_lvl'+y] = n(abs(r['TA_level_all_minus_noOGind_PgC_yr']))
        V['p6_ta'+y] = n(r['TA_anomaly_PgC_yr']['all'], 2, True)
        V['p6_tano'+y] = n(r['TA_anomaly_PgC_yr']['noOGind'], 2, True)
        V['p6_tad'+y] = n(abs(r['TA_anomaly_diff_all_minus_noOGind']))
        for k, s in (('SA_tropical', 'sa'), ('N_Africa', 'na'), ('S_Africa', 'saf'), ('Trop_Asia', 'tax'), ('tropical_land', 'tr')):
            V['p6_%s%s' % (s, y)] = n(r['anomaly_all_PgC_yr'][k], 2, True)
    V['p6_tasd'] = n(ja['2026']['increment_sd_all_PgC_yr']['Trop_Asia'])
    V['p6_trsd'] = n(ja['2026']['increment_sd_all_PgC_yr']['tropical_land'])
    V['p6_jl_tr'] = n(jl['2026']['anomaly_all_PgC_yr']['tropical_land'], 2, True)
    V['p6_jl_ta'] = n(jl['2026']['anomaly_all_PgC_yr']['Trop_Asia'], 2, True)
    tr = c['context_post_hoc_truncation_T_minus_full_PgC_yr']
    ta = [v['Jan_Aug']['Trop_Asia'] for v in tr.values()]
    tl = [v['Jan_Aug']['tropical_land'] for v in tr.values()]
    tj = [v['Jul_Aug']['tropical_land'] for v in tr.values()]
    V.update(p6_trta_lo=n(min(ta), 2, True), p6_trta_hi=n(max(ta), 2, True), p6_trtl_lo=n(min(tl), 2, True), p6_trtl_hi=n(max(tl), 2, True),
             p6_trjl_lo=n(min(tj), 1, True), p6_trjl_hi=n(max(tj), 1, True))
    h = c['holdout_2026']
    a = h['all_B0_minus_A0']
    V.update(p6_ho_n=str(a['obspack_all']['n_sites']), p6_ho_d=n(a['obspack_all']['mean_site_rmse_difference'], 2, True),
             p6_ho_lo=n(a['obspack_all']['ci95'][0], 2, True), p6_ho_hi=n(a['obspack_all']['ci95'][1], 2, True),
             p6_ho_f='%d/%d' % (round(a['obspack_all']['frac_sites_better']*a['obspack_all']['n_sites']), a['obspack_all']['n_sites']),
             p6_tc_n=str(a['tccon_x2019_no_offset']['n_sites']), p6_tc_d=n(a['tccon_x2019_no_offset']['mean_site_rmse_difference'], 2, True),
             p6_tc_f='%d/%d' % (round(a['tccon_x2019_no_offset']['frac_sites_better']*a['tccon_x2019_no_offset']['n_sites']),
                                a['tccon_x2019_no_offset']['n_sites']),
             p6_oco_d=n(h['oco_only_B0_minus_A0']['obspack_all']['mean_site_rmse_difference'], 2, True),
             p6_oco_rs=n(h['oco_only_B0_minus_A0']['obspack_remote_surface']['mean_site_rmse_difference'], 2, True))
    V['p6_nog'] = n(max(abs(v['mean_site_rmse_difference']) for v in h['B0_noOGind_minus_all'].values()), 2)
    f = c['fire_missing_from_2026_prior_GFED5_rate_PgC_yr']
    V.update(p6_fm_ta=n(f['Trop_Asia'], 2, True), p6_fm_eq=n(f['TA_EQAS_part'], 2, True), p6_fm_na=n(f['N_Africa'], 2, True),
             p6_fm_tr=n(f['tropical_land'], 2, True))
    t = J['planb_tconf_2026']
    nu = t['n_units']
    V.update(p6_noco='{:,}'.format(sum(nu['oco_all'])), p6_naug='{:,}'.format(nu['oco_all'][7]), p6_nog_n='{:,}'.format(sum(nu['OGind'])),
             p6_nobs='{:,}'.format(sum(nu['obspack'])))
    others = [sum(J['planb_tconf_%d' % y]['n_units']['obspack']) for y in (2015, 2017, 2018, 2020, 2023, 2024)]
    V['p6_nobs_lo'], V['p6_nobs_hi'] = '{:,}'.format(min(others)), '{:,}'.format(max(others))
    g = J['planb_priorflux_closure_gate_2021_2026']
    assert g['pass'] and g['n_over'] == 0
    V.update(p6_cl_n=str(g['n_months']), p6_cl_max=sci(g['max_abs_dev_PgC'], 1), p6_cl_worst=g['worst_month'],
             p6_cl_26=sci(max(abs(v) for k, v in g['dev_by_month_PgC'].items() if k.startswith('2026')), 1))
    m = J['planb_met_validate_20260831_v2']['vars']
    V.update(p6_met_ps=sci(m['PS']['mean_cell_rel'], 1), p6_met_psmax=n(m['PS']['max_abs_diff'], 0), p6_met_t=sci(m['T']['mean_cell_rel'], 0),
             p6_met_tmax=n(m['T']['max_abs_diff'], 2))


if __name__ == '__main__':
    for k, v in sorted(values().items()):
        print(k, '=', v)
