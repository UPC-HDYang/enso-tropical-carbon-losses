"""Source data for manuscript Table 1."""
import ms_common as mc
from report_values import gcb, n


def table1(V):
    """Table 1 from the result files: header, rows, footnotes (HTML-ready strings)."""
    J = mc.J
    h1 = J['r1_regional_products']['H1']
    fp = J['r3_fire_peat']['years']
    five = ('CT2026', 'CAMS_surface', 'CAMS_satellite', 'Jena_r57_v2025', 'MIP_LNLGOGIS_EnsMean')
    lab = {'1982': '1982–83<sup>a</sup>', '1987': '1987–88', '1991': '1991–92<sup>a</sup>', '1997': '1997–98', '2009': '2009–10',
           '2015': '2015–16', '2023': '2023–24'}
    rows = []
    for e, name in lab.items():
        s = gcb(e)
        tl = fs = fire = '–'
        if e in h1:
            v = [x for k, x in h1[e]['tropical_land_by_product'].items() if k in five]
            tl = '%s to %s (%d)' % (n(min(v), 2, True), n(max(v), 2, True), len(v))
            fs = '%s to %s' % (V['a8sh_lo'+e], V['a8sh_hi'+e])
        if e in fp:
            fire = n(fp[e]['total_TgC_table'], 0)
        rows.append([name, V['oni_pk'+e]] + [n(s[k], 2, True) for k in ('atmospheric growth', 'residual_land', 'land sink',
                                                                      'ocean sink', 'land-use change emissions')] + [tl, fs, fire])
    rows.append(['2026–27<sup>b</sup>', V['oni_pk2026']+'<sup>b</sup>'] + ['–']*7 + [n(fp['2026']['total_TgC_grid'], 0)+'<sup>c</sup>'])
    head = ['Event', 'ONI peak (°C)', 'Atmospheric growth', 'Residual land sink', 'DGVM land sink', 'Ocean sink', 'Land-use emissions',
            'Tropical land, inversions', 'Fire share of tropical land', 'Equatorial Asia fire in y0 (TgC)']
    notes = ('Columns 3–7: GCB2025 two-year anomalies (y0 and y0+1, PgC) relative to linear trends fitted to ENSO-neutral years; '
             'negative sink anomalies denote reduced uptake. Tropical land: range across inversion products of the July–June anomaly '
             '(PgC; positive, source; number of products in parentheses). Fire share: GFED5.1 fire anomaly as a share of the net tropical '
             'land anomaly, range across products. Equatorial Asia fire: GFED5.1 regional table; 2026 from near-real-time daily data. '
             '–, not available. <sup>a</sup>After the El Chichón (1982) and Pinatubo (1991) eruptions. <sup>b</sup>Event in progress; '
             'ONI to August–October 2026. The frozen forecast of the El Niño contribution to atmospheric growth in 2027 is '
             '%s PgC (80%% range %s–%s). <sup>c</sup>1 January to 3 November 2026, a lower bound for the year.'
             % (V['enso27'], V['enso27_lo'], V['enso27_hi']))
    return head, rows, notes
