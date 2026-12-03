"""English Supplementary Information figures (all numbers from report_20261106/source_data, as for the main figures).
S1 lag correlation; S2 OCO-2 column-enhancement anomalies; S3 tropical Asia flux of the inversion system; S4 Equatorial Asia fire timing."""
import numpy as np

from ms_common import BLUE, GRAY, GREEN, MS, ORANGE, SKY, VERM, J, plt, ss
from ms_figures import letter, style, zero

FIG = MS/'figures'/'si'
REG = [('SA_tropical', 'Tropical S. America'), ('N_Africa', 'Northern Africa'), ('S_Africa', 'Southern Africa'), ('Trop_Asia', 'Tropical Asia')]
OCEAN = [('trop_Atlantic', 'Tropical Atlantic'), ('trop_Pacific', 'Tropical Pacific'), ('trop_Indian', 'Tropical Indian')]
WINDOWS = [((2015, 7), (2016, 6)), ((2023, 7), (2024, 6)), ((2026, 7), (2026, 9))]


def save(fig, name):
    ss.save(fig, FIG/name)


def corner(ax, s):
    """panel descriptor inside the axes (no titles inside the figures)"""
    ax.text(.01, .96, s, transform=ax.transAxes, fontsize=6.2, va='top', ha='left', zorder=6, bbox=dict(fc='white', ec='none', pad=.8, alpha=.9))


def mfrac(ym):
    y, m = (int(x) for x in ym.split('-')) if isinstance(ym, str) else ym
    return y+(m-0.5)/12


def s1_lag():
    style()
    lag = J['r1r2_global']['lag']
    fig, ax = plt.subplots(figsize=(4.2, 2.8))
    L = list(range(13))
    ax.plot(L, [lag['corr_by_lag'][str(k)] for k in L], 'o-', color='k', ms=3.8, lw=1.4, label='All months, 1980–2025')
    ax.plot(L, [lag['corr_by_lag_without_volcanic_descriptive'][str(k)] for k in L], 's--', color=GRAY, ms=3.4, lw=1.2,
            label='Without 1982–1984 and 1991–1993')
    ax.axvline(lag['lag_months'], color=VERM, lw=0.9, ls=':')
    pk = lag['corr_by_lag'][str(lag['lag_months'])]
    ax.annotate('lag = %d months' % lag['lag_months'], (lag['lag_months'], pk), xytext=(10, 4), textcoords='offset points', fontsize=6.8,
                color=VERM, va='bottom', arrowprops=dict(arrowstyle='-', color=VERM, lw=0.6))
    ax.set_xlabel('Lag of the CO$_2$ growth rate behind Niño-3.4 (months)')
    ax.set_ylabel('Correlation coefficient')
    ax.set_xticks(L)
    ax.legend(loc='lower center', fontsize=6.8)
    ax.minorticks_on()
    ax.tick_params(axis='x', which='minor', bottom=False)
    save(fig, 'figS1_lag.png')


def s2_oco2():
    style()
    s = J['oco2_anomaly']['series']
    fig, axes = plt.subplots(3, 1, figsize=(7.2, 6.6), sharex=True, gridspec_kw={'hspace': 0.25})
    cols = ['#009E73', '#E69F00', '#D55E00', '#0072B2']                 # Okabe-Ito: bluish green, orange, vermilion, blue
    panels = [('LN', 'Land nadir', REG), ('LG', 'Land glint', REG), ('OG', 'Ocean glint', OCEAN)]
    for ax, (mode, title, regs) in zip(axes, panels):
        for (r, lab), c in zip(regs, cols):
            d = s['%s|%s' % (r, mode)]
            keys = sorted(d)
            x = [mfrac(k) for k in keys]
            y = [np.nan if d[k] is None else d[k] for k in keys]
            ax.plot(x, y, '-', color=c, lw=1.25, label=lab)
        for a, b in WINDOWS:
            ax.axvspan(a[0]+(a[1]-1)/12, b[0]+b[1]/12, color='#ddd', lw=0, zorder=0)
        zero(ax)
        corner(ax, title)
        letter(ax, 'abc'[panels.index((mode, title, regs))], -0.07)
        ax.set_ylabel('XCO$_2$ anomaly (ppm)')
        ax.minorticks_on()
        ax.legend(ncol=4, loc='lower right', bbox_to_anchor=(1.0, 1.0), fontsize=6.6, borderaxespad=0.1, handlelength=1.8)
    axes[-1].set_xlim(2014.6, 2026.9)
    axes[-1].set_xlabel('Year (grey: event windows)')
    save(fig, 'figS2_oco2.png')


def s3_trop_asia():
    style()
    h2 = J['h2_trop_asia']['trop_asia_B0_PgC_yr']
    pb = J['planb_h2b_2023_2024_add1']['annual_trop_asia_PgC_yr']
    yrs = sorted(set(map(int, h2['all'])) | set(map(int, pb['all'])))
    val = {c: {y: (h2[c].get(str(y)) if str(y) in h2[c] else pb[c].get(str(y))) for y in yrs} for c in ('all', 'noOGind')}
    fig, ax = plt.subplots(figsize=(5.6, 3.0))
    x = np.arange(len(yrs))
    for xi, y in zip(x, yrs):
        ax.plot([xi, xi], [val['all'][y], val['noOGind'][y]], color=GRAY, lw=1.2, zorder=1)
    ax.plot(x, [val['all'][y] for y in yrs], 'o', color=BLUE, mec='k', mew=.5, ms=5, label='All OCO-2 data', zorder=3)
    ax.plot(x, [val['noOGind'][y] for y in yrs], 'o', color=SKY, mec='k', mew=.5, ms=5, label='Without tropical Indian Ocean glint', zorder=3)
    zero(ax)
    ax.set_xticks(x)
    ax.set_xticklabels([str(y)+('*' if y == 2023 else '') for y in yrs])
    ax.minorticks_on()
    ax.tick_params(axis='x', which='minor', bottom=False)
    ax.set_ylabel('Tropical Asia B0 flux (PgC yr$^{-1}$)\nnegative = uptake')
    ax.legend(loc='lower left', fontsize=6.6)
    ax.text(0.99, 0.90, '* not pre-specified (Supplementary Note 7)', transform=ax.transAxes, ha='right', va='top', fontsize=6.3, color='#444')
    save(fig, 'figS3_trop_asia.png')


def s4_fire_timing():
    style()
    t = J['r3_fire_timing']
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.9), gridspec_kw={'width_ratios': [1.25, 1], 'wspace': 0.3})
    cols = {'1997': GRAY, '2006': SKY, '2015': BLUE, '2019': GREEN, '2023': ORANGE, '2026': VERM}
    for y, c in cols.items():
        m = t['monthly_TgC'][y]
        a.plot(range(1, 13), [np.nan if v is None else v for v in m], 'o-', color=c, ms=2.6, lw=0.9, label=y+(' (to 3 Nov)' if y == '2026' else ''))
    m15 = [v for v in t['monthly_TgC']['2015'] if v is not None]
    a.axhline(max(m15), color=BLUE, lw=0.7, ls='--', zorder=0)
    a.text(12.45, max(m15), '2015 peak', ha='right', va='bottom', fontsize=6.2, color=BLUE)
    a.set_xticks(range(1, 13))
    a.set_xticklabels(list('JFMAMJJASOND'))
    a.set_ylabel('Fire carbon emission (TgC per month)')
    corner(a, 'Equatorial Asia, monthly')
    letter(a, 'a', -0.14)
    a.minorticks_on()
    a.legend(fontsize=6.3, ncol=2, loc='upper left', bbox_to_anchor=(0.0, 0.9))       # below the corner label
    d = t['daily_2026_TgC']
    keys = sorted(d)
    b.plot(range(len(keys)), [d[k] for k in keys], '-', color=VERM, lw=0.9)
    ticks = [i for i, k in enumerate(keys) if k.endswith('-01')]
    b.set_xticks(ticks)
    mon = {'01': 'Jan', '02': 'Feb', '03': 'Mar', '04': 'Apr', '05': 'May', '06': 'Jun', '07': 'Jul', '08': 'Aug', '09': 'Sep', '10': 'Oct',
           '11': 'Nov', '12': 'Dec'}
    b.set_xticklabels([mon[keys[i][5:7]] for i in ticks])
    b.set_xlabel('Month (2026)')
    b.set_ylabel('TgC per day')
    corner(b, '2026, daily (August to 3 November)')
    letter(b, 'b', -0.16)
    b.minorticks_on()
    save(fig, 'figS4_fire_timing.png')


def s5_credits():
    """REDD+ credit countries: median net land anomaly of the products (gC m-2) on the 0.25-degree country raster, and issued credits."""
    import json as _json
    from matplotlib.colors import TwoSlopeNorm
    style()
    X = J['r3_credit_exposure']
    cred = X['credits']['weights']['W0_issued_snapshot']
    grid = np.load(MS/'external/credits/country_grid_0p25.npy')
    names = _json.loads((MS/'external/credits/country_names.json').read_text())
    lat_c = -90+0.125+0.25*np.arange(720)
    lon_c = -180+0.125+0.25*np.arange(1440)
    fig, axes = plt.subplots(2, 1, figsize=(7.2, 5.0), gridspec_kw={'hspace': 0.22})
    norm = TwoSlopeNorm(vmin=-120, vcenter=0, vmax=120)
    for ax, ev in zip(axes, ('2015', '2023')):
        e = X['exposure'][ev]['countries']
        val = np.full(grid.shape, np.nan)
        for c in X['countries']:
            val[grid == names.index(c)] = e[c]['net_median_gC_m2']
        ss.relief(ax, (-95, 160, -38, 30), frame=.9)
        im = ax.pcolormesh(np.arange(-180, 180.01, 0.25), np.arange(-90, 90.01, 0.25), np.ma.masked_invalid(val), cmap='RdBu_r',
                           norm=norm, shading='flat', rasterized=True)
        for c in X['countries']:
            m = grid == names.index(c)
            if not m.any() or c not in cred:
                continue
            w = np.cos(np.radians(lat_c))[:, None]*m
            y, x = (w.sum(1) @ lat_c)/w.sum(), (w.sum(0) @ lon_c)/w.sum()
            ax.scatter(x, y, s=4+cred[c]/1e6*1.2, facecolor='none', edgecolor='k', lw=0.9 if e[c]['net_all_source'] else 0.6,
                       linestyle='-' if e[c]['net_all_source'] else (0, (2, 1)), zorder=4)
        ss.lon_lat_ticks(ax, [-90, -60, -30, 0, 30, 60, 90, 120, 150], [-30, 0, 30])
        sh = X['exposure'][ev]['credit_shares']['W0_issued_snapshot']
        box = dict(fc='white', ec='none', pad=1.2, alpha=0.92)
        ax.text(0.012, 0.965, {'2015': '2015–16', '2023': '2023–24'}[ev], transform=ax.transAxes, fontsize=7.6, fontweight='bold',
                va='top', ha='left', zorder=7, bbox=box)
        ax.text(0.205, 0.965, '%.0f%% of issued credits in countries that were a net source in every product' % (100*sh['net_all_source']),
                transform=ax.transAxes, fontsize=6.6, va='top', ha='left', zorder=7, bbox=box)
        if ev == '2015':                                                 # scale bar in the equatorial Atlantic (Plate Carree)
            x0, dx = -28.0, 1000/111.32
            ax.plot([x0, x0+dx], [-3.0, -3.0], color='k', lw=1.6, solid_capstyle='butt', zorder=7)
            ax.text(x0+dx/2, -1.8, '1,000 km at the equator', ha='center', va='bottom', fontsize=5.8, zorder=7)
        letter(ax, 'ab'[('2015', '2023').index(ev)], -0.05)
    from matplotlib.lines import Line2D
    vmax = max(cred.values())/1e6
    sizes = [v for v in (10, 50, 100) if v <= vmax*1.05]                 # largest issuer: Brazil, 102 Mt
    hs = [Line2D([], [], marker='o', ls='none', mfc='none', mec='k', mew=0.9, ms=np.sqrt(4+v*1.2)) for v in sizes]
    axes[1].legend(hs, ['%d Mt' % v for v in sizes], title='Credits issued\n(CO$_2$e; both maps)', loc='lower left',
                   bbox_to_anchor=(0.258, 0.03), fontsize=6.0, title_fontsize=6.0, labelspacing=1.3, borderpad=0.8, handletextpad=1.0,
                   frameon=True, edgecolor='#999999')
    cax = fig.add_axes([0.92, 0.3, 0.012, 0.4])
    cb = fig.colorbar(im, cax=cax)
    cb.set_label('Median net land anomaly, July–June (gC m$^{-2}$)', fontsize=6)
    cb.ax.tick_params(labelsize=5.6)
    save(fig, 'figS5_credit_exposure.png')


CONTINENT = {'Americas': ('Argentina', 'Belize', 'Bolivia', 'Brazil', 'Chile', 'Colombia', 'Costa Rica', 'Guatemala', 'Guyana', 'Paraguay', 'Peru'),
             'Africa': ('Benin', 'Central African Rep.', 'Congo', "Côte d'Ivoire", 'Dem. Rep. Congo', 'Ethiopia', 'Guinea-Bissau', 'Kenya',
                        'Madagascar', 'Malawi', 'Sierra Leone', 'Tanzania', 'Zambia', 'Zimbabwe'),
             'Asia and Oceania': ('Cambodia', 'Indonesia', 'Papua New Guinea')}


ISO = {'Brazil': 'BRA', 'Peru': 'PER', 'Colombia': 'COL', 'Indonesia': 'IDN', 'Guyana': 'GUY', 'Cambodia': 'KHM', 'Dem. Rep. Congo': 'COD',
       'Zimbabwe': 'ZWE', 'Kenya': 'KEN', 'Zambia': 'ZMB'}


def s6_credit_scatter():
    """Country-scale exposure of REDD+ credits (addendum 12 results, shown as a scatter after the 2026-11-21 review): credits issued
    against the share of inversion products in which the country was a net carbon source."""
    style()
    X = J['r3_credit_exposure']
    cred = X['credits']['weights']['W0_issued_snapshot']
    area = X['country_land_area_m2']
    assert sorted(sum(CONTINENT.values(), ())) == sorted(X['countries'])
    col = {'Americas': ss.TEAL, 'Africa': ss.ORANGE, 'Asia and Oceania': ss.PURPLE}
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.0), sharey=True, gridspec_kw={'wspace': 0.08})
    top = sorted(cred, key=lambda c: -cred[c])[:8]
    for ax, ev in zip(axes, ('2015', '2023')):
        e = X['exposure'][ev]['countries']
        pts = {}
        for cont, cs in CONTINENT.items():
            for c in cs:
                if c not in cred or cred[c] <= 0:
                    continue
                v = e[c]['net_PgC']
                sh = sum(x > 0 for x in v.values())/len(v)
                pts[c] = (cred[c]/1e6, sh)
                ax.scatter(cred[c]/1e6, sh, s=8+np.sqrt(area[c]/1e9)*2.2, color=col[cont], alpha=.75, edgecolors='k', linewidths=.4, zorder=3)
        lab = sorted((c for c in top if c in pts), key=lambda c: pts[c][0])
        side, dx = {}, {}
        for c in lab:                                            # neighbours at the same level: above/below, then shifted sideways
            near = [d for d in side if abs(np.log10(pts[d][0]/pts[c][0])) < .45 and abs(pts[d][1]-pts[c][1]) < .01]
            up, down = sum(side[d] > 0 for d in near), sum(side[d] < 0 for d in near)
            side[c] = 1 if up <= down else -1
            dx[c] = 11*min(up, down) if up == down else 0
        for c in lab:
            ax.annotate(ISO[c], pts[c], xytext=(dx[c], 7 if side[c] > 0 else -9), textcoords='offset points',
                        fontsize=5.6, ha='center', va='center', path_effects=ss.halo(), zorder=5)
        for yv in (.5, 1.0):
            ax.axhline(yv, color='#888', lw=.6, ls='--', zorder=1)
        ax.set_xscale('log')
        ax.set_xlim(.2, 400)
        ax.set_ylim(-.08, 1.12)
        ax.set_xlabel('REDD+ credits issued (Mt CO$_2$)')
        sh = X['exposure'][ev]['credit_shares']['W0_issued_snapshot']
        ax.text(.02, .97, '%s' % {'2015': '2015–16', '2023': '2023–24'}[ev], transform=ax.transAxes, fontsize=6.6, fontweight='bold', va='top')
        ax.text(.02, .1, '%.0f%% of credits: source in every product\n%.0f%%: source in at least half of the products' % (100*sh['net_all_source'],
                100*sh['net_majority_source']), transform=ax.transAxes, fontsize=5.8, va='bottom', linespacing=1.0)
        letter(ax, 'ab'[('2015', '2023').index(ev)], -0.12 if ev == '2015' else -0.04)
    axes[0].set_ylabel('Share of products with a net source')
    hs = [plt.Line2D([], [], marker='o', ls='none', color=c, mec='k', mew=.4, ms=5, alpha=.75, label=k) for k, c in col.items()]
    axes[1].legend(handles=hs, loc='lower right', fontsize=5.8, title='marker area: land area', title_fontsize=5.6)
    save(fig, 'figS6_credit_scatter.png')


if __name__ == '__main__':
    raise SystemExit('Since 2026-11-26 the figures are drawn by ms_redraw_si.py (author\'s redraw, Masoud\'s rules); '
                     'this module only supplies what it restyles, and running it would overwrite the redrawn figures.')
    for fn in (s1_lag, s2_oco2, s3_trop_asia, s4_fire_timing, s5_credits, s6_credit_scatter):
        fn()
        print('ok', fn.__name__)
