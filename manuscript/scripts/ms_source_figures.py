"""Values plotted in Figs. 1-7 and listed in Table 1, one sheet per panel, from the same result files as the figures (ms_figures.py)."""
import re

import numpy as np
import pandas as pd

import ms_common as mc
from ms_common import J, noaa_growth, oni
from ms_figures import EVLAB, FOCUS, PROD_EN, TROP, regions, residual_land

DRV = [('t2m_K', 'Temperature'), ('vpd_kPa', 'VPD'), ('precip_mm_day', 'Precipitation'), ('soilwater_root_m3m3', 'Root-zone soil water'),
       ('sw_down_Wm2', 'Surface shortwave')]
DREG = ['SA_tropical', 'N_Africa', 'S_Africa', 'Trop_Asia', 'EQAS']


def sheets():
    S = {}
    g = noaa_growth()
    S['Fig1a_growth'] = pd.DataFrame({'year': sorted(y for y in g if y >= 1980), 'NOAA_global_growth_ppm_yr': [g[y] for y in sorted(g) if y >= 1980]})
    o = oni()
    S['Fig1a_ONI'] = pd.DataFrame([{'year': y, 'month_centre': m, 'ONI_degC': v} for (y, m), v in sorted(o.items()) if y >= 1980])
    gg = J['r1r2_global']['gcb_anomalies']
    rows = []
    for e in EVLAB:
        rows.append({'event': EVLAB[e], 'atmospheric_growth_PgC': gg['atmospheric growth']['events'][e]['two_year_sum'],
                     'residual_land_sink_PgC': residual_land(gg, e), 'DGVM_land_sink_PgC': gg['land sink']['events'][e]['two_year_sum'],
                     'ocean_sink_PgC': gg['ocean sink']['events'][e]['two_year_sum'],
                     'land_use_emissions_PgC': gg['land-use change emissions']['events'][e]['two_year_sum']})
    S['Fig1b_budget'] = pd.DataFrame(rows)
    h1 = J['r1_regional_products']['H1']
    rows = [{'event': EVLAB[ev], 'product': k, 'tropical_land_PgC': v} for ev in ('2009', '2015', '2023')
            for k, v in h1[ev]['tropical_land_by_product'].items()]
    rows += [{'event': '2015–16', 'product': 'MIP member ' + k, 'tropical_land_PgC': m['event_Jul_y0_Jun_y1']['tropical_land']}
             for k, m in J['r1_regional_products']['mip_members_descriptive'].items()]
    S['Fig2a_tropical_land'] = pd.DataFrame(rows)
    rows = []
    for ev in ('2015', '2023'):
        prods = [k for k, _ in PROD_EN if k != 'this_project_2015_2020' and regions(k, ev) is not None]
        for r in TROP:
            rows.append({'event': EVLAB[ev], 'region': r, 'median_of_products_PgC': float(np.median([regions(k, ev)[r] for k in prods])),
                         'n_products': len(prods)})
    S['Fig2b_map'] = pd.DataFrame(rows)
    rows = []
    for ev in ('2015', '2023'):
        for k, _ in PROD_EN:
            r = regions(k, ev)
            if r is None:
                continue
            for t in TROP:
                rows.append({'event': EVLAB[ev], 'product': k, 'region': t, 'PgC': r[t]})
            rows.append({'event': EVLAB[ev], 'product': k, 'region': 'extratropics', 'PgC': sum(v for kk, v in r.items() if kk not in TROP)})
    S['Fig2cd_regions'] = pd.DataFrame(rows)
    p = J['r1_process_split']['products']
    names = ['CT2026_grid', 'CAMS_surface', 'CAMS_satellite', 'Jena_r57_v2025', 'MIP_LNLGOGIS_EnsMean']
    import ms_figures as _mf
    F4 = _mf.fire4_values()                                                # addendum 14 (GFED4.1s, post hoc)
    S['Fig3a_fire_split'] = pd.DataFrame([{'event': EVLAB[ev], 'product': k, 'net_PgC': p[k]['net'][ev]['tropical_land'],
                                           'fire_PgC': p[k]['fire_gfed51'][ev]['tropical_land'],
                                           'fire_GFED41s_PgC': F4[k][ev][0],
                                           'nonfire_PgC': p[k]['nonfire_gfed51'][ev]['tropical_land']}
                                          for ev in ('2009', '2015', '2023') for k in names if ev in p[k]['net']])
    S['Fig3b_EquatorialAsia'] = pd.DataFrame([{'product': k, 'net_PgC': p[k]['net']['2015']['regions']['TA_EQAS_part'],
                                               'fire_PgC': p[k]['fire_gfed51']['2015']['regions']['TA_EQAS_part'],
                                               'fire_GFED41s_PgC': F4[k]['2015'][1]} for k in names])
    d = J['r1_drivers']
    S['Fig4a_drivers'] = pd.DataFrame([{'region': r, 'driver': lab, 'window': w, 'anomaly_sd': d['event_window_anomaly_in_sd'][v][r][w]}
                                       for r in DREG for v, lab in DRV for w in ('2009', '2015', '2023', '2026_Jul_Sep')])
    f = d['flux_relation_nonfire']
    S['Fig4b_R2'] = pd.DataFrame([{'product': k, 'region': r, 'R2': f[k][r]['R2'], 'months': f[k][r]['n_months']}
                                  for k in ('CT2026_grid', 'CAMS_surface', 'Jena_r57_v2025') for r in DREG])
    S['Fig4c_coefficients'] = pd.DataFrame([{'region': r, 'driver': v, 'standardized_coefficient': f['Jena_r57_v2025'][r]['std_regression'][v]}
                                            for r in DREG for v in ('t2m_K', 'vpd_kPa', 'soilwater_root_m3m3', 'sw_down_Wm2')])
    m1 = J['r1r2_global']['regression']['M1_nino34_ersst']
    b0, b1, b2 = m1['coef_intercept_E_N']
    loeo = {int(y): r['predicted'] for d_ in m1['loeo_heldout'].values() for y, r in d_.items()}
    S['Fig5ab_regression'] = pd.DataFrame([{'year': y, 'observed_ppm_yr': g[y], 'M1_fit_ppm_yr': b0+b1*m1['E_ppm_by_year'][str(y)]+b2*m1['N_by_year'][str(y)],
                                            'leave_one_event_out_ppm_yr': loeo.get(y)} for y in m1['years']])
    F = J['r2_forecast_2027']['forecasts']
    rows = []
    for t in ('global_growth', 'mlo_annual_mean_increase'):
        for y in ('2026', '2027'):
            q = F[t][y]['ppm_per_yr']
            rows.append({'target': t, 'year': y, 'median': q['median'], 'p10': q['p10_p90'][0], 'p90': q['p10_p90'][1],
                         'p2.5': q['p2.5_p97.5'][0], 'p97.5': q['p2.5_p97.5'][1], 'record_observed': F[t][y]['record_observed']['value']})
    import json
    mo = json.loads((mc.MS/'external/external_values.json').read_text())['met_office_2027_mlo']
    rows.append({'target': 'Met Office Mauna Loa increase', 'year': '2027', 'median': mo['rise_ppm'], 'p10': None, 'p90': None,
                 'p2.5': mo['rise_ppm']-mo['uncertainty_ppm'], 'p97.5': mo['rise_ppm']+mo['uncertainty_ppm'], 'record_observed': None})
    S['Fig5ac_forecast'] = pd.DataFrame(rows)
    r3 = J['r3_fire_peat']['years']
    S['Fig6a_classes'] = pd.DataFrame([{'year': y, 'total_TgC': r3[y].get('total_TgC_grid', r3[y].get('total_TgC_table')),
                                        'peat_TgC': r3[y].get('peat'), 'deforestation_TgC': r3[y].get('deforestation'),
                                        'tropical_forest_TgC': r3[y].get('tropical_forest')} for y in ('1997', '2006', '2015', '2019', '2023', '2026')])
    fire = J['r3_fire_peat_era5']['fire_TgC']
    im = J['r3_imerg_check']['check2_drought_2026']['imerg_jas_deficit_mm']
    nrm = J['r3_imerg_check']['supplement_normalisation']['jas']['normalised_TgC_per_mm']
    S['Fig6b_fire_drought'] = pd.DataFrame([{'year': y, 'IMERG_JAS_deficit_mm': im[y], 'fire_TgC': fire[y], 'normalised_TgC_per_mm': nrm.get(y)}
                                            for y in sorted(im) if y in fire])
    B, C = J['r3_buffer']['B'], J['r3_buffer']['C']
    fc = B['forecast_2027_enso_sink_years']
    S['Fig7a_sink_years'] = pd.DataFrame([{'event': EVLAB[y], 'sink_years': B['events'][y]['sink_years']} for y in FOCUS] +
                                         [{'event': '2027 forecast (median; p10, p90)', 'sink_years': fc['median'], 'p10': fc['p10_p90'][0],
                                           'p90': fc['p10_p90'][1]}])
    lo, hi = C['loss_sink_years_range']
    S['Fig7b_k'] = pd.DataFrame([{'k': k, 'mean_share': C['loss_fraction_of_30yr_sink'][str(k)], 'low_share': k*lo/30, 'high_share': k*hi/30}
                                 for k in range(1, 6)] + [{'k': C['k_per_30yr_empirical'], 'mean_share': C['loss_fraction_of_30yr_sink']['k_emp']}] +
                                [{'k': 'buffer', 'mean_share': C['buffer_reference']}])
    import json as _json
    PH = _json.loads((mc.MS/'source_data_posthoc'/'r3_posthoc_13.json').read_text())['13_1_net_buffer']
    S['Fig7b_net'] = pd.DataFrame([{'k': k, 'net_share': k*PH['mean_net_sink_years_three_events_Bm']/30} for k in range(1, 6)] +
                                  [{'k': C['k_per_30yr_empirical'], 'net_share': PH['share_k_emp_mean_net']}] +
                                  [{'k': 'event %s' % EVLAB[y], 'net_sink_years': PH['events'][y]['net_sink_years']['Bm'],
                                    'R_linear_baseline': PH['events'][y]['R']['Bm']} for y in FOCUS])
    import ms_figures as mf
    E = mf.evidence_counts()
    S['Fig8_evidence'] = pd.DataFrame([{'feature': k, 'event': ev, 'supporting': a, 'cases': b} for k, d in E.items() for ev, (a, b) in d.items()])
    import ms_schematic as msch                                          # Fig. 9: the numbers drawn in the schematic
    n15, n23 = msch.med_net('2015')[0], msch.med_net('2023')[0]
    sdz = J['r1_drivers']['event_window_anomaly_in_sd']
    S['Fig9a_regions'] = pd.DataFrame([{'region': r, 'net_2015_16_PgC': n15[r], 'net_2023_24_PgC': n23[r], 'fire_GFED51_2015_16_PgC': msch.med_fire('2015', r),
                                        'fire_GFED51_2023_24_PgC': msch.med_fire('2023', r), 'T_2015_16_sd': sdz['t2m_K'][r]['2015'],
                                        'VPD_2015_16_sd': sdz['vpd_kPa'][r]['2015'], 'soil_water_2015_16_sd': sdz['soilwater_root_m3m3'][r]['2015']}
                                       for r in TROP])
    g9 = J['r1r2_global']['gcb_anomalies']
    S['Fig9b_budget'] = pd.DataFrame([{'event': EVLAB[ev], 'term': k, 'two_year_anomaly_PgC': g9[k]['events'][ev]['two_year_sum']}
                                      for ev in FOCUS for k in ('fossil emissions excluding carbonation', 'cement carbonation sink',
                                                                'land-use change emissions', 'ocean sink', 'atmospheric growth')])
    C9, NB9 = J['r3_buffer']['C'], msch.net_buffer()
    S['Fig9c_buffer'] = pd.DataFrame([{'quantity': 'expected loss, share of the 30-year sink', 'value': C9['loss_fraction_of_30yr_sink']['k_emp']},
                                      {'quantity': 'not regained within two to three years', 'value': NB9['share_k_emp_mean_net']},
                                      {'quantity': 'events per 30 years', 'value': C9['k_per_30yr_empirical']},
                                      {'quantity': 'average REDD+ buffer share', 'value': C9['buffer_reference']}])
    rk = J['r3_buffer_risk']['combinations']
    grid = rk['L0xF0']['exceedance_curve']['buffer_share']
    S['Fig7c_exceedance'] = pd.DataFrame({'buffer_share': grid, **{k: v['exceedance_curve']['p_exceed'] for k, v in rk.items()}})
    import table1 as mb
    from ms_values import ms_values
    head, rows, notes = mb.table1(ms_values())
    plain = lambda s: re.sub(r'<[^>]+>', '', re.sub(r'<sup>([^<]*)</sup>', r' [\1]', s))  # noqa: E731
    S['Table1'] = pd.DataFrame([[plain(c) for c in r] for r in rows], columns=[plain(h) for h in head])
    return S


def write(path):
    with pd.ExcelWriter(path, engine='openpyxl') as w:
        pd.DataFrame({'sheet': list(sheets_cache()), 'content': [DESC.get(k, '') for k in sheets_cache()]}).to_excel(w, sheet_name='README', index=False)
        for k, df in sheets_cache().items():
            df.to_excel(w, sheet_name=k[:31], index=False)


_CACHE = {}


def sheets_cache():
    if not _CACHE:
        _CACHE.update(sheets())
    return _CACHE


DESC = {'Fig1a_growth': 'NOAA global annual CO2 growth rate', 'Fig1a_ONI': 'Oceanic Nino Index (three-month mean, centre month)',
        'Fig1b_budget': 'GCB2025 two-year anomalies per event', 'Fig2a_tropical_land': 'tropical land anomaly per product and MIP member',
        'Fig2b_map': 'median of products per tropical region', 'Fig2cd_regions': 'anomalies by product and region',
        'Fig3a_fire_split': 'net, fire and non-fire tropical land anomalies', 'Fig3b_EquatorialAsia': 'Equatorial Asia part, 2015-16',
        'Fig4a_drivers': 'ERA5 anomalies in s.d.', 'Fig4b_R2': 'regression R2', 'Fig4c_coefficients': 'standardized coefficients, Jena',
        'Fig5ab_regression': 'observed, fitted and held-out growth rates', 'Fig5ac_forecast': 'frozen forecast percentiles and Met Office value',
        'Fig6a_classes': 'Equatorial Asia fire emissions by class', 'Fig6b_fire_drought': 'fire emission and IMERG deficit',
        'Fig7a_sink_years': 'land sink loss in years', 'Fig7b_k': 'loss share for k events', 'Fig7c_exceedance': 'P(loss > buffer share)',
        'Fig7b_net': 'loss share net of the repayment of the companion analysis (addendum 13, post hoc)',
        'Fig8_evidence': 'supporting cases per feature and event (addendum 13, re-presentation)',
        'Fig9a_regions': 'schematic: regional medians, GFED5.1 fire and ERA5 anomalies', 'Fig9b_budget': 'schematic: two-year budget terms',
        'Fig9c_buffer': 'schematic: buffer comparison, gross and net of the repayment', 'Table1': 'Table 1 as printed'}
