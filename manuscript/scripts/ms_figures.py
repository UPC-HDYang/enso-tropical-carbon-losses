"""English figures of the CEE manuscript, scientific style v2 (2026-11-09; v1 kept as ms_figures_v1_20261109.py).
Nature-style typography, uncertainty and product spread shown as ranges, time series with event shading, maps of the TransCom
regions. All numbers come from report_20261106/source_data and manuscript/external; the map geometry (TransCom weights, land mask in
manuscript/external/geo, see README.json there) is used only to draw the regions."""
import json

import netCDF4
import numpy as np
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D

from ms_common import BLUE, GRAY, GREEN, MS, ORANGE, PROD_EN, PCOL, SKY, TROP, TROP_EN, VERM, J, noaa_growth, oni, plt, save, ss

EXT = json.loads((MS/'external/external_values.json').read_text())
GEO = MS/'external/geo'
EVLAB = {'1982': '1982–83', '1987': '1987–88', '1991': '1991–92', '1997': '1997–98', '2009': '2009–10', '2015': '2015–16', '2023': '2023–24'}
VOLC = {'1982': ('El Chichón', 1982.3), '1991': ('Pinatubo', 1991.45)}
FOCUS = ('1997', '2015', '2023')
MARK = {'CT2026': 'o', 'CT2026_grid': 'o', 'CAMS_surface': 's', 'CAMS_satellite': 'D', 'Jena_r57_v2025': '^',
        'MIP_LNLGOGIS_EnsMean': 'v', 'this_project_2015_2020': 'P'}
SHORT = {'CT2026': 'CT2026', 'CT2026_grid': 'CT2026', 'CAMS_surface': 'CAMS in situ', 'CAMS_satellite': 'CAMS satellite',
         'Jena_r57_v2025': 'Jena CarboScope', 'MIP_LNLGOGIS_EnsMean': 'OCO-2 MIP mean', 'this_project_2015_2020': 'This study'}
INK = '#222222'
LIGHT = '#e9e9e9'


def style():
    ss.apply()


def letter(ax, s, x=-0.1, y=1.02):
    ax.text(x, y, s, transform=ax.transAxes, fontsize=8, fontweight='bold', va='bottom', ha='left', color='k')


def zero(ax, horizontal=True):
    (ax.axhline if horizontal else ax.axvline)(0, color='#888888', lw=0.5, zorder=0)


def residual_land(g, ev):
    s = {k: g[k]['events'][ev]['two_year_sum'] for k in g}
    return (s['fossil emissions excluding carbonation']+s['land-use change emissions']-s['atmospheric growth']-s['ocean sink']
            - s['cement carbonation sink'])
def event_windows():
    return [(int(e)+0.5, int(e)+1.5) for e in EVLAB]


def f1_global():
    style()
    g = J['r1r2_global']['gcb_anomalies']
    gr, o = noaa_growth(), oni()
    fig = plt.figure(figsize=(7.2, 5.7))
    outer = fig.add_gridspec(2, 1, height_ratios=[1.5, 1.45], hspace=0.36)
    top = outer[0].subgridspec(2, 1, height_ratios=[1.0, 0.5], hspace=0.08)
    a = fig.add_subplot(top[0])
    a2 = fig.add_subplot(top[1], sharex=a)
    for ax in (a, a2):
        for (x0, x1), e in zip(event_windows(), EVLAB):
            ax.axvspan(x0, x1, color='#f6d5c9' if e not in VOLC else '#e3e3e3', lw=0, zorder=0)
    yrs = sorted(y for y in gr if y >= 1980)
    a.plot([y+0.5 for y in yrs], [gr[y] for y in yrs], '-o', color='k', ms=2.4, lw=0.9, mfc='white', mew=0.7)
    for e in EVLAB:
        a.text(int(e)+1.0, 4.08, EVLAB[e]+('\n'+VOLC[e][0] if e in VOLC else ''), ha='center', va='bottom', fontsize=5.8,
               color=VERM if e not in VOLC else '#777', rotation=0, fontweight='bold' if e not in VOLC else 'normal', linespacing=1.0)
    a.set_ylim(0, 4.75)
    a.set_ylabel('CO$_2$ growth rate\n(ppm yr$^{-1}$)')
    a.tick_params(labelbottom=False)
    a.minorticks_on()
    letter(a, 'a', -0.075)
    ym = sorted(k for k in o if k[0] >= 1980)
    x = np.array([k[0]+(k[1]-0.5)/12 for k in ym])
    v = np.array([o[k] for k in ym])
    a2.fill_between(x, 0, v, where=v > 0, color=VERM, lw=0, alpha=0.85)
    a2.fill_between(x, 0, v, where=v < 0, color=BLUE, lw=0, alpha=0.85)
    for t in (0.5, -0.5, 1.5):
        a2.axhline(t, color='#666', lw=0.4, ls=':' if t != 1.5 else '--')
    a2.text(2003.0, 1.58, '+1.5 °C (strong event)', fontsize=5.6, color='#444', va='bottom', ha='left')
    a2.set_ylabel('ONI (°C)')
    a2.set_ylim(-2.4, 3.0)
    a2.set_xlim(1980, 2027.2)
    a2.minorticks_on()
    a2.set_xlabel('Year')
    b = fig.add_subplot(outer[1])
    series = [('atmospheric growth', 'Atmospheric growth', VERM, 'o'), ('residual', 'Residual land sink', GREEN, 's'),
              ('land sink', 'DGVM land sink', SKY, 'D'), ('ocean sink', 'Ocean sink', BLUE, '^'),
              ('land-use change emissions', 'Land-use emissions', ORANGE, 'X')]
    evs = list(EVLAB)
    for i, e in enumerate(evs):
        yy = len(evs)-1-i
        if e in FOCUS:
            b.axhspan(yy-0.45, yy+0.45, color='#fbeee8', lw=0, zorder=0)
        vals = [residual_land(g, e) if k == 'residual' else g[k]['events'][e]['two_year_sum'] for k, _, _, _ in series]
        b.plot([min(vals), max(vals)], [yy, yy], color='#bbb', lw=0.6, zorder=1)
        for j, ((k, lab, c, m), val) in enumerate(zip(series, vals)):
            b.plot(val, yy+(j-2)*0.16, marker=m, color=c, ms=4.3, mec='k', mew=0.35, ls='none', zorder=3, label=lab if i == 0 else None)
    zero(b, horizontal=False)
    b.set_yticks(range(len(evs)))
    b.set_yticklabels([EVLAB[e]+(' (volcanic)' if e in VOLC else '') for e in reversed(evs)])
    for t, e in zip(b.get_yticklabels(), reversed(evs)):
        t.set_fontweight('bold' if e in FOCUS else 'normal')
        t.set_color('#777' if e in VOLC else INK)
    b.set_xlabel('Two-year anomaly relative to the ENSO-neutral trend (PgC)')
    b.set_ylim(-0.6, len(evs)-0.4)
    b.minorticks_on()
    b.tick_params(axis='y', which='minor', left=False)
    b.legend(ncol=5, loc='lower center', bbox_to_anchor=(0.5, 1.0), fontsize=6.2, handletextpad=0.3, columnspacing=1.2, markerscale=1.25)
    b.text(0.995, 0.02, 'growth > 0: more CO$_2$ in the air; sinks < 0: less uptake', transform=b.transAxes, ha='right', fontsize=6.2, color='#333')
    letter(b, 'b', -0.075, 1.08)
    save(fig, 'fig1_global_budget.png')
REGKEYS = ['NA_boreal', 'NA_temperate', 'SA_tropical', 'SA_temperate', 'N_Africa', 'S_Africa', 'Eurasia_boreal', 'Eurasia_temperate',
           'Trop_Asia', 'Australia', 'Europe']


def geo():
    """TransCom region index of each 4x5 box (-1 ocean), box edges, and the 0.5-degree land fraction for coastlines."""
    with netCDF4.Dataset(GEO/'transcom_land_weights_4x5.nc') as d:
        w = np.stack([np.asarray(d['R%02d' % k][0]) for k in range(1, 12)])
        lat, lon = np.asarray(d['lat'][:]), np.asarray(d['lon'][:])
    reg = np.where(w.sum(0) > 0, w.argmax(0), -1)
    late = np.concatenate([[-90], np.arange(-88, 89, 4), [90]])   # GEOS-Chem 4x5 edges (half-polar boxes)
    assert len(late) == len(lat)+1
    lone = np.concatenate([lon-2.5, [lon[-1]+2.5]])
    import os
    from pathlib import Path
    mask = Path(os.environ.get('ENSO_LAND_MASK', GEO/'land_sea_mask_0.5deg.nc'))
    if not mask.is_file():
        raise FileNotFoundError('Figure 2 requires the external land fraction mask. See README.md, Figure 2.')
    import hashlib
    if hashlib.sha256(mask.read_bytes()).hexdigest() != '24c24bd5a398ff668fad264897d2abeb129a07ebaeab69c201a365913956413d':
        raise ValueError('Figure 2 land fraction mask checksum mismatch')
    with netCDF4.Dataset(mask) as d:
        lf, mlat, mlon = np.asarray(d['land_fraction'][:]), np.asarray(d['lat'][:]), np.asarray(d['lon'][:])
    return reg, late, lone, np.nan_to_num(lf), mlat, mlon


def regions(prod, ev):
    d = J['r1_regional_products']['products'][prod].get(ev)
    if d is None:
        return None
    return d.get('event_Jul_y0_Jun_y1', d.get('annual_mean_2015_2016_minus_2017_2018_2020'))['regions']


def region_map(ax, ev, G, norm, cmap):
    reg, late, lone, lf, mlat, mlon = G
    prods = [k for k, _ in PROD_EN if k != 'this_project_2015_2020' and regions(k, ev) is not None]
    med = {r: float(np.median([regions(k, ev)[r] for k in prods])) for r in TROP}
    val = np.full(reg.shape, np.nan)
    for r in TROP:
        val[reg == REGKEYS.index(r)] = med[r]
    ss.relief(ax, (-95, 160, -38, 38), lo=.62, hi=.93, frame=.9)
    im = ax.pcolormesh(lone, late, np.ma.masked_invalid(val), cmap=cmap, norm=norm, shading='flat', zorder=2, rasterized=True)
    for r, (x, y) in {'SA_tropical': (-62, -5), 'N_Africa': (12, 14), 'S_Africa': (25, -16), 'Trop_Asia': (112, 3)}.items():
        ax.text(x, y, n2(med[r]), ha='center', va='center', fontsize=6.2, fontweight='bold', zorder=4,
                color='white' if abs(med[r]) > 0.75 else 'k', path_effects=ss.halo('k' if abs(med[r]) > 0.75 else 'white', 2.2, .9))
    ss.lon_lat_ticks(ax, [-90, -60, -30, 0, 30, 60, 90, 120, 150], [-30, 0, 30])
    ax.text(0.01, 0.05, EVLAB[ev], transform=ax.transAxes, fontsize=6.6, fontweight='bold', zorder=5,
            bbox=dict(fc='white', ec='none', pad=1.0, alpha=0.85))
    ax.text(0.155, 0.05, 'median of %d products' % len(prods), transform=ax.transAxes, fontsize=6, zorder=5,
            bbox=dict(fc='white', ec='none', pad=1.0, alpha=0.85))
    return im


def n2(x):
    return ('%+.2f' % x).replace('-', '−')


def heat(ax, ev, norm, cmap, show_y=True):
    short = {'CT2026': 'CT2026', 'CAMS_surface': 'CAMS in situ', 'CAMS_satellite': 'CAMS satellite', 'Jena_r57_v2025': 'Jena',
             'MIP_LNLGOGIS_EnsMean': 'MIP mean', 'this_project_2015_2020': 'This study'}
    rows, labels = [], []
    for k, _ in PROD_EN:
        r = regions(k, ev)
        if r is None:
            continue
        rows.append([r[t] for t in TROP]+[sum(v for kk, v in r.items() if kk not in TROP)])
        labels.append(short[k])
    a = np.array(rows)
    im = ax.imshow(a, cmap=cmap, norm=norm, aspect='auto')
    for i in range(a.shape[0]):
        for j in range(a.shape[1]):
            ax.text(j, i, n2(a[i, j]), ha='center', va='center', fontsize=6.0, color='k' if abs(a[i, j]) < 0.8 else 'w')
    ax.set_xticks(range(5))
    ax.set_xticklabels(['Trop. S.\nAmerica', 'N.\nAfrica', 'S.\nAfrica', 'Trop.\nAsia', 'Extra-\ntropics'], fontsize=6.3)
    ax.set_yticks(range(len(labels)))
    ax.set_yticklabels(labels if show_y else [], fontsize=6)
    ax.set_xticks(np.arange(-0.5, 5), minor=True)
    ax.set_yticks(np.arange(-0.5, len(labels)), minor=True)
    ax.grid(which='minor', color='white', lw=1.2)
    ax.tick_params(which='both', length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.axvline(3.5, color='k', lw=0.8)
    return im
def f2_regional():
    style()
    h1 = J['r1_regional_products']['H1']
    mip = J['r1_regional_products']['mip_members_descriptive']
    G = geo()
    cmap = plt.get_cmap('RdBu_r')
    norm = TwoSlopeNorm(vmin=-1.4, vcenter=0, vmax=1.4)
    fig = plt.figure(figsize=(7.2, 6.6))
    gs = fig.add_gridspec(2, 2, width_ratios=[0.8, 1.2], height_ratios=[1.0, 0.95], hspace=0.38, wspace=0.18)
    a = fig.add_subplot(gs[0, 0])
    evs = ['2009', '2015', '2023']
    for j, ev in enumerate(evs):
        a.axvspan(j-0.42, j+0.42, color='#f7f7f7', lw=0, zorder=0)
        if ev == '2015':
            mv = sorted(m['event_Jul_y0_Jun_y1']['tropical_land'] for m in mip.values())
            xs = j+0.22+np.linspace(-0.06, 0.06, len(mv))
            a.scatter(xs, mv, s=6, color='#9a9a9a', zorder=2, lw=0, label='OCO-2 MIP members')
            a.plot([j+0.13, j+0.31], [np.median(mv)]*2, color='k', lw=0.9, zorder=3)
        ks = [k for k, _ in PROD_EN if k in h1[ev]['tropical_land_by_product']]
        for i, k in enumerate(ks):
            x = j-0.25+0.38*i/max(1, len(ks)-1)
            hat = k == 'this_project_2015_2020'
            a.plot(x, h1[ev]['tropical_land_by_product'][k], marker=MARK[k], ms=5, ls='none', mec='k', mew=0.4,
                   color='white' if hat else PCOL[k], zorder=4)
        a.text(j, 3.0, '%d/%d sources' % (h1[ev]['n_positive'], h1[ev]['n_products']), ha='center', fontsize=6, color='#333')
    zero(a)
    a.set_xticks(range(3))
    a.set_xticklabels(['2009–10', '2015–16', '2023–24'])
    a.set_xlim(-0.5, 2.5)
    a.set_ylim(-0.3, 4.75)
    a.set_yticks([0, 1, 2, 3])
    a.set_ylabel('Tropical land flux anomaly, July–June\n(PgC; positive: source)')
    a.minorticks_on()
    a.tick_params(axis='x', which='minor', bottom=False)
    hand = [Line2D([], [], marker=MARK[k], color='white' if k == 'this_project_2015_2020' else PCOL[k], mec='k', mew=0.4, ls='none',
                   ms=4.5, label=SHORT[k]) for k, _ in PROD_EN]
    hand.append(Line2D([], [], marker='o', color='#9a9a9a', ls='none', ms=2.5, label='OCO-2 MIP members (bar: median)'))
    a.legend(handles=hand, loc='upper left', fontsize=5.6, ncol=2, handletextpad=0.2, borderaxespad=0.2, columnspacing=0.8)
    letter(a, 'a', -0.2)
    sub = gs[0, 1].subgridspec(2, 1, hspace=0.32)
    for i, ev in enumerate(('2015', '2023')):
        m = fig.add_subplot(sub[i])
        im = region_map(m, ev, G, norm, cmap)
        if i == 0:
            letter(m, 'b', -0.08)
    cax = fig.add_axes([0.93, 0.585, 0.012, 0.28])
    cb = fig.colorbar(im, cax=cax)
    cb.set_label('PgC (positive: source)', fontsize=6.6)
    cb.ax.tick_params(labelsize=5.8)
    bot = gs[1, :].subgridspec(1, 2, wspace=0.42)
    for i, ev in enumerate(('2015', '2023')):
        h = fig.add_subplot(bot[i])
        heat(h, ev, norm, cmap, show_y=True)
        letter(h, 'cd'[i], -0.3, 1.04)
        h.text(-.22, 1.045, '%s, by product' % EVLAB[ev], transform=h.transAxes, fontsize=6.2, color=GRAY, va='bottom')
    save(fig, 'fig2_regional.png')
def fire4_values():
    """GFED4.1s fire of addendum 14 per product and event: {product: {event: (tropical land, Equatorial Asia part)}}."""
    from ms_values import fire4
    return {k: {ev: (e['fire_gfed41s_tropical'], e['eqas_fire_gfed41s']) for ev, e in d['events'].items()} for k, d in fire4()['products'].items()}


def f3_fire():
    style()
    p = J['r1_process_split']['products']
    F4 = fire4_values()
    names = ['CT2026_grid', 'CAMS_surface', 'CAMS_satellite', 'Jena_r57_v2025', 'MIP_LNLGOGIS_EnsMean']
    get = {'net': lambda k, ev: p[k]['net'][ev]['tropical_land'], 'fire_gfed51': lambda k, ev: p[k]['fire_gfed51'][ev]['tropical_land'],
           'fire_gfed41s': lambda k, ev: F4[k][ev][0], 'nonfire_gfed51': lambda k, ev: p[k]['nonfire_gfed51'][ev]['tropical_land']}
    cats = [('net', 'Net', 'k', 'open'), ('fire_gfed51', 'Fire\n5.1', VERM, 'filled'), ('fire_gfed41s', 'Fire\n4.1s', VERM, 'open'),
            ('nonfire_gfed51', 'Non-\nfire', '#7f7f7f', 'filled')]
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.2), gridspec_kw={'width_ratios': [2.5, 1], 'wspace': 0.28})
    W = 4.6
    for j, ev in enumerate(('2009', '2015', '2023')):
        ks = [k for k in names if ev in p[k]['net']]
        base = j*W
        a.axvspan(base-0.55, base+3.55, color='#f7f7f7', lw=0, zorder=0)
        for c, (q, lab, col, fill) in enumerate(cats):
            v = [get[q](k, ev) for k in ks]
            x0 = base+c
            a.plot([x0, x0], [min(v), max(v)], color=col, lw=1.6, alpha=0.35, solid_capstyle='round', zorder=1)
            a.plot([x0-0.28, x0+0.28], [np.median(v)]*2, color=col, lw=1.4, zorder=2)
            for i, (k, val) in enumerate(zip(ks, v)):
                a.plot(x0-0.18+0.36*i/max(1, len(ks)-1), val, marker=MARK[k], ms=4, ls='none', mfc=col if fill == 'filled' else 'white',
                       mec=col if c else 'k', mew=0.6 if fill == 'filled' or not c else 0.8, zorder=3, alpha=0.95)
        sh5 = [p[k]['fire_gfed51'][ev]['tropical_land']/p[k]['net'][ev]['tropical_land'] for k in ks]
        sh4 = [F4[k][ev][0]/p[k]['net'][ev]['tropical_land'] for k in ks]
        a.text(base+1.5, 3.12, EVLAB[ev], ha='center', va='bottom', fontsize=6.5, fontweight='bold')
        a.text(base+1.5, 2.56, 'fire share\nGFED5.1: %s to %s\nGFED4.1s: %s to %s' % (pct0(min(sh5)), pct0(max(sh5)), pct0(min(sh4)), pct0(max(sh4))),
               ha='center', va='bottom', fontsize=5.6, linespacing=1.1)
    zero(a)
    a.set_xticks([j*W+c for j in range(3) for c in range(len(cats))])
    a.set_xticklabels([lab for _ in range(3) for _, lab, _, _ in cats], fontsize=5.4, linespacing=1.0)
    a.set_ylim(-0.45, 3.42)
    a.set_xlim(-0.7, 2*W+3.75)
    a.set_ylabel('Tropical land anomaly, July–June (PgC)')
    a.minorticks_on()
    a.tick_params(axis='x', which='minor', bottom=False)
    hand = [Line2D([], [], marker=MARK[k], color='#555', mfc='white', ls='none', ms=4, label=SHORT[k]) for k in names]
    a.legend(handles=hand, loc='upper left', bbox_to_anchor=(0.0, 0.7), fontsize=5.6, handletextpad=0.2, handlelength=1.0)
    letter(a, 'a', -0.09)
    ks = [k for k in names if '2015' in p[k]['net']]
    for i, k in enumerate(ks):
        net = p[k]['net']['2015']['regions']['TA_EQAS_part']
        fire = p[k]['fire_gfed51']['2015']['regions']['TA_EQAS_part']
        b.plot([i-.17, i, i+.17], [net, fire, F4[k]['2015'][1]], color='#bbb', lw=0.8, zorder=1)
        b.plot(i-.17, net, marker=MARK[k], ms=4.4, mfc='white', mec='k', mew=0.6, ls='none', zorder=3, label='Net' if i == 0 else None)
        b.plot(i, fire, marker=MARK[k], ms=4.4, color=VERM, mec=VERM, ls='none', zorder=3, label='Fire, GFED5.1' if i == 0 else None)
        b.plot(i+.17, F4[k]['2015'][1], marker=MARK[k], ms=4.4, mfc='white', mec=VERM, mew=0.8, ls='none', zorder=3,
               label='Fire, GFED4.1s' if i == 0 else None)
    zero(b)
    b.set_xticks(range(len(ks)))
    b.set_xticklabels([{'CT2026_grid': 'CT\n2026', 'CAMS_surface': 'CAMS\nin situ', 'CAMS_satellite': 'CAMS\nsatellite',
                        'Jena_r57_v2025': 'Jena', 'MIP_LNLGOGIS_EnsMean': 'MIP\nmean'}[k] for k in ks], fontsize=5.8)
    b.set_xlim(-0.6, len(ks)-0.4)
    b.set_ylabel('Equatorial Asia, 2015–16 (PgC)')
    b.legend(loc='upper left', fontsize=5.6)
    b.minorticks_on()
    b.tick_params(axis='x', which='minor', bottom=False)
    letter(b, 'b', -0.25)
    save(fig, 'fig3_fire_nonfire.png')


def pct0(x):
    return ('%.0f%%' % (100*x)).replace('-', '−')
DRV_REG = [('SA_tropical', 'Trop. S. America'), ('N_Africa', 'N. Africa'), ('S_Africa', 'S. Africa'), ('Trop_Asia', 'Trop. Asia'),
           ('EQAS', 'Equatorial Asia')]


def f4_drivers():
    style()
    d = J['r1_drivers']
    sd = d['event_window_anomaly_in_sd']
    win = [('2009', '09'), ('2015', '15'), ('2023', '23'), ('2026_Jul_Sep', '26*')]
    drv = [('t2m_K', 'Temperature', 1), ('vpd_kPa', 'VPD', 1), ('precip_mm_day', 'Precipitation', -1),
           ('soilwater_root_m3m3', 'Root-zone soil water', -1), ('sw_down_Wm2', 'Surface shortwave', 1)]
    fig = plt.figure(figsize=(7.2, 5.2))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.1, 1], hspace=0.38, wspace=0.28)
    a = fig.add_subplot(gs[0, :])
    vals = np.array([[sd[v][r][w] for r, _ in DRV_REG for w, _ in win] for v, _, _ in drv])
    col = vals*np.array([s for _, _, s in drv])[:, None]
    im = a.imshow(col, cmap='RdBu_r', norm=TwoSlopeNorm(vmin=-3, vcenter=0, vmax=3), aspect='auto')
    for i in range(vals.shape[0]):
        for j in range(vals.shape[1]):
            t = ('%.1f' % vals[i, j]).replace('-0.0', '0.0').replace('-', '−')
            a.text(j, i, t, ha='center', va='center', fontsize=5.8, color='w' if abs(col[i, j]) > 1.6 else 'k')
    a.set_xticks(np.arange(-0.5, vals.shape[1]), minor=True)
    a.set_yticks(np.arange(-0.5, vals.shape[0]), minor=True)
    a.grid(which='minor', color='white', lw=1.0)
    for k in range(1, len(DRV_REG)):
        a.axvline(k*len(win)-0.5, color='k', lw=0.9)
    a.tick_params(which='both', length=0)
    for s in a.spines.values():
        s.set_visible(False)
    a.set_xticks(range(vals.shape[1]))
    a.set_xticklabels([lab for _ in DRV_REG for _, lab in win], fontsize=6.3)
    a.text(1.0, -0.2, '*26: July–September 2026, preliminary ERA5T', transform=a.transAxes, ha='right', va='top', fontsize=5.8, color='#444')
    for k, (_, name) in enumerate(DRV_REG):
        a.text(k*len(win)+1.5, -0.75, name, ha='center', va='bottom', fontsize=6.6, fontweight='bold')
    a.set_yticks(range(len(drv)))
    a.set_yticklabels([lab for _, lab, _ in drv], fontsize=6.4)
    cb = fig.colorbar(im, ax=a, shrink=0.9, pad=0.012, aspect=18)
    cb.set_label('Anomaly (s.d.)', fontsize=6.4)
    cb.ax.tick_params(labelsize=5.6)
    letter(a, 'a', -0.075, 1.07)
    f = d['flux_relation_nonfire']
    b = fig.add_subplot(gs[1, 0])
    prods = [('CT2026_grid', 'CT2026', BLUE, 'o'), ('CAMS_surface', 'CAMS in situ', ORANGE, 's'), ('Jena_r57_v2025', 'Jena', GREEN, '^')]
    for i, (k, lab, c, m) in enumerate(prods):
        b.plot(np.arange(len(DRV_REG))+(i-1)*0.18, [f[k][r]['R2'] for r, _ in DRV_REG], marker=m, color=c, mec='k', mew=0.35, ms=4.6,
               ls='none', label=lab)
    b.set_xticks(range(len(DRV_REG)))
    b.set_xticklabels([nm.replace(' ', '\n', 1) for _, nm in DRV_REG], fontsize=5.8)
    b.set_ylabel('R$^2$ of non-fire land flux\non climate drivers')
    b.set_ylim(0, 0.6)
    b.minorticks_on()
    b.tick_params(axis='x', which='minor', bottom=False)
    b.legend(loc='upper right', fontsize=6.2, markerscale=1.2)
    letter(b, 'b', -0.17)
    c = fig.add_subplot(gs[1, 1])
    terms = [('t2m_K', 'T', VERM, 'o'), ('vpd_kPa', 'VPD', ORANGE, 's'), ('soilwater_root_m3m3', 'Soil water', BLUE, 'D'),
             ('sw_down_Wm2', 'Shortwave', '#7f7f7f', '^')]
    for i, (v, lab, col_, m) in enumerate(terms):
        c.plot(np.arange(len(DRV_REG))+(i-1.5)*0.16, [f['Jena_r57_v2025'][r]['std_regression'][v] for r, _ in DRV_REG], marker=m,
               color=col_, mec='k', mew=0.35, ms=4.4, ls='none', label=lab)
    zero(c)
    c.set_xticks(range(len(DRV_REG)))
    c.set_xticklabels([nm.replace(' ', '\n', 1) for _, nm in DRV_REG], fontsize=5.8)
    c.set_ylabel('Standardized coefficient (Jena)')
    c.minorticks_on()
    c.tick_params(axis='x', which='minor', bottom=False)
    c.set_ylim(-1.08, 1.08)
    c.legend(loc='lower left', fontsize=6.2, ncol=2, markerscale=1.2)
    letter(c, 'c', -0.17)
    save(fig, 'fig4_drivers.png')
def f5_forecast():
    style()
    g = noaa_growth()
    m1 = J['r1r2_global']['regression']['M1_nino34_ersst']
    b0, b1, b2 = m1['coef_intercept_E_N']
    F = J['r2_forecast_2027']['forecasts']
    fc = F['global_growth']
    fig = plt.figure(figsize=(7.2, 5.4))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 1], width_ratios=[1.15, 1], hspace=0.42, wspace=0.3)
    a = fig.add_subplot(gs[0, :])
    for (x0, x1), e in zip(event_windows(), EVLAB):
        a.axvspan(x0, x1, color='#f6d5c9' if e not in VOLC else '#e3e3e3', lw=0, zorder=0)
    yrs = sorted(y for y in g if y >= 1980)
    a.plot([y+0.5 for y in yrs], [g[y] for y in yrs], '-o', color='k', ms=2.6, lw=0.9, mfc='white', mew=0.7, label='Observed (NOAA, global)', zorder=4)
    fy = m1['years']
    a.plot([y+0.5 for y in fy], [b0+b1*m1['E_ppm_by_year'][str(y)]+b2*m1['N_by_year'][str(y)] for y in fy], 's', color=BLUE, ms=2.4,
           label='M1 fit', zorder=3)
    first = True
    for ev, d in m1['loeo_heldout'].items():
        for y, r in d.items():
            a.plot(int(y)+0.5, r['predicted'], 'D', color=ORANGE, ms=3.6, mec='k', mew=0.4, zorder=5,
                   label='Leave-one-event-out' if first else None)
            first = False
    q26, q27 = fc['2026']['ppm_per_yr'], fc['2027']['ppm_per_yr']
    last = max(yrs)
    xs = [last+0.5, 2026.5, 2027.5]
    a.fill_between(xs, [g[last], q26['p2.5_p97.5'][0], q27['p2.5_p97.5'][0]], [g[last], q26['p2.5_p97.5'][1], q27['p2.5_p97.5'][1]],
                   facecolor='white', edgecolor=VERM, hatch='//////', lw=0.4, alpha=0.6, label='Forecast, 95% range (hatched)')
    a.fill_between(xs, [g[last], q26['p10_p90'][0], q27['p10_p90'][0]], [g[last], q26['p10_p90'][1], q27['p10_p90'][1]],
                   color=VERM, alpha=0.45, lw=0, label='Forecast, 80% range')
    a.plot(xs, [g[last], q26['median'], q27['median']], '--', color=VERM, lw=1.0)
    a.plot([2026.5, 2027.5], [q26['median'], q27['median']], 'o', color='white', mec=VERM, mew=1.2, ms=4.2, zorder=6, label='Frozen forecast (median)')
    rec = fc['2027']['record_observed']
    a.axhline(rec['value'], color='#777', ls=':', lw=0.8)
    a.text(1980.5, rec['value']+0.05, '%d record' % rec['year'], fontsize=5.8, color='#555', va='bottom')
    a.set_xlim(1980, 2028.6)
    a.set_xticks([1980, 1990, 2000, 2010, 2020, 2027])
    a.set_ylim(0, 5.2)
    a.set_ylabel('Global CO$_2$ growth rate (ppm yr$^{-1}$)')
    a.set_xlabel('Year')
    a.minorticks_on()
    a.legend(loc='upper left', ncol=3, fontsize=5.9)
    letter(a, 'a', -0.065)
    b = fig.add_subplot(gs[1, 0])
    obs = [g[y] for y in fy]
    fit = [b0+b1*m1['E_ppm_by_year'][str(y)]+b2*m1['N_by_year'][str(y)] for y in fy]
    b.plot(fit, obs, 'o', color='#9a9a9a', ms=2.6, mew=0, label='Fit, all years')
    for ev, d in m1['loeo_heldout'].items():
        for y, r in d.items():
            b.plot(r['predicted'], r['observed'], 'D', color=ORANGE, ms=3.6, mec='k', mew=0.4)
            if abs(r['predicted']-r['observed']) > 0.6 or y in ('2015', '2016', '2023'):
                off = {'1987': (-17, 2), '2023': (4, -7)}.get(y, (4, -3))
                b.annotate(y, (r['predicted'], r['observed']), xytext=off, textcoords='offset points', fontsize=5.8,
                           path_effects=ss.halo())
    lim = [0.5, 4.2]
    b.plot(lim, lim, color='k', lw=0.6)
    b.set_xlim(lim)
    b.set_ylim(lim)
    b.set_aspect('equal')
    b.set_xlabel('Predicted (ppm yr$^{-1}$)')
    b.set_ylabel('Observed (ppm yr$^{-1}$)')
    sel = J['r2_model_selection']['models']['M1_nino34_ersst']
    b.text(0.04, 0.96, 'R$^2$ = %.2f\nLOYO RMSE = %.2f\nLOEO RMSE = %.2f' % (sel['r2'], sel['loyo_rmse'], sel['loeo_rmse']),
           transform=b.transAxes, va='top', fontsize=5.8)
    b.minorticks_on()
    letter(b, 'b', -0.25)
    c = fig.add_subplot(gs[1, 1])
    items = [('global_growth', 'Global growth\nrate'), ('mlo_annual_mean_increase', 'Mauna Loa\nincrease')]
    for i, (t, lab) in enumerate(items):
        q = F[t]['2027']['ppm_per_yr']
        c.plot([i, i], q['p2.5_p97.5'], color=VERM, lw=0.9)
        c.add_patch(plt.Rectangle((i-0.13, q['p10_p90'][0]), 0.26, q['p10_p90'][1]-q['p10_p90'][0], fc='#f2b8a0', ec=VERM, lw=0.8))
        c.plot([i-0.13, i+0.13], [q['median']]*2, color=VERM, lw=1.6)
        c.plot([i-0.3, i+0.3], [F[t]['2027']['record_observed']['value']]*2, color='#777', ls=':', lw=0.9)
    mo = EXT['met_office_2027_mlo']
    c.errorbar(1.42, mo['rise_ppm'], yerr=mo['uncertainty_ppm'], fmt='s', color=BLUE, ms=5.4, capsize=3.2, lw=1.2, mec='k', mew=0.5)
    c.text(1.42, mo['rise_ppm']+mo['uncertainty_ppm']+0.08, 'Met Office', fontsize=5.8, color=BLUE, ha='center')
    c.set_xticks([0, 1])
    c.set_xticklabels([lab for _, lab in items], fontsize=6)
    c.set_xlim(-0.5, 1.8)
    c.set_ylim(2.0, 5.2)
    c.set_ylabel('Forecast for 2027 (ppm yr$^{-1}$)')
    c.minorticks_on()
    c.tick_params(axis='x', which='minor', bottom=False)
    c.text(0.98, 0.03, 'box 80%, whisker 95%, dotted: 2024 record', transform=c.transAxes, ha='right', fontsize=5.6, color='#555')
    letter(c, 'c', -0.2)
    save(fig, 'fig5_forecast.png')
def f6_fire_drought():
    style()
    r3 = J['r3_fire_peat']['years']
    fig, (a, c) = plt.subplots(1, 2, figsize=(7.2, 3.1), gridspec_kw={'width_ratios': [1, 1.1], 'wspace': 0.3})
    ys = ['1997', '2006', '2015', '2019', '2023', '2026']
    classes = (('peat', 'Peat', VERM), ('deforestation', 'Deforestation', ORANGE), ('tropical_forest', 'Tropical forest', GREEN))
    parts = classes+(('other', 'Other', '#9A9A9A'),)
    for i, y in enumerate(ys):
        d = r3[y]
        part = y == '2026'                                    # 1 January to 3 November: open symbols
        if 'peat' not in d:
            a.plot([i-.3, i+.3], [d['total_TgC_table']]*2, color=INK, lw=2.0, solid_capstyle='butt', zorder=4)
            a.text(i, d['total_TgC_table']-28, 'total only\n(no class split)', ha='center', va='top', fontsize=5.8, color=INK, linespacing=1.0)
            continue
        vals = {k: d[k] for k, _, _ in classes}
        vals['other'] = d['total_TgC_grid']-sum(vals.values())
        for (k, lab, col), dx in zip(parts, (-.24, -.08, .08, .24)):
            a.plot([i+dx]*2, [0, vals[k]], color=col, lw=1.0, solid_capstyle='butt', zorder=2)
            a.plot(i+dx, vals[k], 'o', ms=4.2, color='white' if part else col, mec=col if part else INK, mew=.8 if part else .5,
                   zorder=3, label=lab if y == '2006' else None)
        a.plot([i-.32, i+.32], [d['total_TgC_grid']]*2, color=INK, lw=1.6, ls=(0, (2, 1)) if part else '-', solid_capstyle='butt',
               zorder=4, label='Total' if y == '2006' else None)
    a.set_xticks(range(len(ys)))
    a.set_xticklabels([y if y != '2026' else '2026\n(to 3 Nov)' for y in ys], fontsize=6.2)
    a.axvline(2.5, color='k', ls='--', lw=0.6)
    a.text(1.5, 450, 'before the 2016\npeatland policies', ha='center', fontsize=6, va='top')
    a.text(4.0, 450, 'after', ha='center', fontsize=6, va='top')
    a.text(5.0, 300, 'to 3 Nov:\nlower bound', ha='center', fontsize=5.8, va='bottom', color=INK, linespacing=1.0)
    a.set_ylabel('Fire carbon emission (TgC yr$^{-1}$)')
    a.set_ylim(0, 960)
    a.minorticks_on()
    a.tick_params(axis='x', which='minor', bottom=False)
    a.legend(fontsize=5.8, loc='upper right', ncol=1)
    letter(a, 'a', -0.16)
    fire = J['r3_fire_peat_era5']['fire_TgC']
    im = J['r3_imerg_check']['check2_drought_2026']['imerg_jas_deficit_mm']
    nrm = J['r3_imerg_check']['supplement_normalisation']['jas']['normalised_TgC_per_mm']
    pre, post = ('2006', '2015'), ('2019', '2023', '2026')
    xs = np.linspace(1, 340, 50)
    for k in (0.5, 1, 2, 4):
        c.plot(xs, k*xs, color='#bbbbbb', lw=0.6, ls='--', zorder=0)
        if 340*k > 400:
            c.text(400/k, 404, '%g' % k, fontsize=6.0, color='#666', ha='center', va='bottom', clip_on=False)
        else:
            c.text(344, 340*k, '%g' % k, fontsize=6.0, color='#666', ha='left', va='center', clip_on=False)
    c.text(0.02, 0.84, 'dashed: constant emission per mm\nof deficit (TgC mm$^{-1}$)', transform=c.transAxes, ha='left', va='top',
           fontsize=5.6, color='#666')
    for y in im:
        if y in fire and y not in pre+post:
            c.plot(im[y], fire[y], 'o', color='#c8c8c8', ms=3.2, mec='#999', mew=0.3, zorder=2)
    for grp, col, lab in ((pre, BLUE, 'Before 2016'), (post, VERM, 'After 2016')):
        for y in grp:
            c.plot(im[y], fire[y], 's', color=col, ms=5.2, mec='k', mew=0.4, zorder=3, label=lab if y == grp[0] else None)
            c.annotate('%s (%.2f)' % (y, nrm[y]), (im[y], fire[y]), fontsize=5.8, xytext=(4, 2), textcoords='offset points',
                       path_effects=ss.halo('white', 2.0, 1.0))
    c.axvline(0, color='#888', lw=0.5)
    c.set_xlim(-340, 340)
    c.set_ylim(0, 400)
    c.set_xlabel('IMERG July–September precipitation deficit (mm; negative: surplus)')
    c.set_ylabel('Fire carbon emission (TgC yr$^{-1}$)')
    c.minorticks_on()
    c.legend(fontsize=6, loc='upper left')
    letter(c, 'b', -0.16)
    save(fig, 'fig6_fire_drought.png')


def f7_buffer():
    style()
    b = J['r3_buffer']
    B, C = b['B'], b['C']
    fig, (a, c, d) = plt.subplots(1, 3, figsize=(7.2, 2.8), gridspec_kw={'width_ratios': [0.85, 1.1, 1.1], 'wspace': 0.42})
    vals = [B['events'][y]['sink_years'] for y in FOCUS]
    for i, v in enumerate(vals):
        a.plot([i, i], [0, v], color=BLUE, lw=1.4)
        a.plot(i, v, 'o', color=BLUE, ms=5.5, mec='k', mew=0.4)
        a.text(i+0.12, v+0.04, '%.2f' % v, fontsize=5.8, va='bottom')
    f = B['forecast_2027_enso_sink_years']
    a.plot([3, 3], f['p10_p90'], color=VERM, lw=1.0)
    a.plot(3, f['median'], 'o', color='white', mec=VERM, mew=1.3, ms=5.5)
    a.text(3.16, f['median']+0.05, '%.2f' % f['median'], fontsize=6, va='bottom', color=VERM)
    a.axhline(1, color='#777', ls=':', lw=0.8)
    a.set_xticks(range(4))
    a.set_xticklabels(['1997\n–98', '2015\n–16', '2023\n–24', '2027\nforecast'], fontsize=6.0)
    a.set_xlim(-0.5, 3.6)
    a.set_ylim(0, 1.6)
    a.set_ylabel('Land sink loss (years of mean sink)')
    a.minorticks_on()
    a.tick_params(axis='x', which='minor', bottom=False)
    letter(a, 'a', -0.2)
    k = np.arange(1, 6)
    lo, hi = C['loss_sink_years_range']
    c.fill_between(k, 100*k*lo/30, 100*k*hi/30, color=SKY, alpha=0.35, lw=0, label='Range of the three events')
    c.plot(k, [100*C['loss_fraction_of_30yr_sink'][str(i)] for i in k], 'o-', color=BLUE, ms=3.6, mec='k', mew=0.3, label='Mean loss')
    ke = C['k_per_30yr_empirical']
    ye = 100*C['loss_fraction_of_30yr_sink']['k_emp']
    c.plot(ke, ye, 's', color=VERM, ms=5.5, mec='k', mew=0.4, label='1980–2026 frequency (%.1f per 30 yr)' % ke)
    buf = 100*C['buffer_reference']
    c.axhline(buf, color='k', ls='--', lw=0.8)
    c.text(5.05, buf+0.4, 'mean REDD+ buffer\nfor natural risks', fontsize=5.8, ha='right', va='bottom')
    y1 = 100*C['loss_fraction_of_30yr_sink']['1']
    c.annotate('×%.1f' % (y1/buf), (1, y1), xytext=(1.25, y1+3.2), fontsize=6.6, arrowprops=dict(arrowstyle='-', lw=0.8, color='#444'))
    c.annotate('×%.1f' % (ye/buf), (ke, ye), xytext=(ke+0.14, ye-2.7), fontsize=6.6, arrowprops=dict(arrowstyle='-', lw=0.8, color='#444'))
    PH = json.loads((MS/'source_data_posthoc'/'r3_posthoc_13.json').read_text())['13_1_net_buffer']
    nm = PH['mean_net_sink_years_three_events_Bm']
    c.plot(k, 100*k*nm/30, 'o--', color=ss.BLUE_D, ms=3.2, mfc='white', mec=ss.BLUE_D, mew=0.8, lw=0.9,
           label='Net of the repayment within 2–3 years')
    yn = 100*PH['share_k_emp_mean_net']
    c.plot(ke, yn, 's', color='white', mec=ss.BLUE_D, mew=1.0, ms=5.0)
    c.annotate('×%.1f' % (yn/buf), (ke, yn), xytext=(ke+0.12, yn-4.2), fontsize=6.6, color=ss.BLUE_D,
               arrowprops=dict(arrowstyle='-', lw=0.8, color=ss.BLUE_D))
    c.set_xlabel('Strong El Niño events in 30 years, k')
    c.set_ylabel('Loss as share of 30-year land sink (%)')
    c.set_xlim(0.7, 5.3)
    c.set_ylim(0, 22)
    c.set_yticks([0, 5, 10, 15, 20])
    c.minorticks_on()
    c.legend(fontsize=5.3, loc='upper left')
    letter(c, 'b', -0.2)
    rk = J['r3_buffer_risk']['combinations']
    style_ = {'L0xF0': ('Main', 'k', '-', 1.6), 'L0xF1': ('Uncertain frequency', BLUE, (0, (5, 2)), 1.2),
              'L0xF2': ('30-yr windows since 1950', GREEN, (0, (1, 1.4)), 1.4), 'L1xF0': ('Including 2009–10', ORANGE, (0, (5, 1.5, 1, 1.5)), 1.2),
              'L2xF0': ('Including volcanic events', '#8c8c8c', (0, (9, 2.5)), 1.2)}
    for k, (lab, col, ls, lw) in style_.items():
        cur = rk[k]['exceedance_curve']
        d.plot(100*np.array(cur['buffer_share']), 100*np.array(cur['p_exceed']), color=col, ls=ls, lw=lw, label=lab)
    d.axvline(buf, color='k', ls='--', lw=0.7)
    cb = EXT['california_forest_protocol_natural_risk_buffer']           # Badgley et al. 2022 (external_values.json)
    b0 = 100*(cb['wildfire'][0]+cb['disease_and_insects']+cb['other_catastrophic_events'])
    b1 = 100*(cb['wildfire'][1]+cb['disease_and_insects']+cb['other_catastrophic_events'])
    d.axvspan(b0, b1, color='#E9DCC3', lw=0, zorder=0)
    d.text((b0+b1)/2, 1.01, 'California protocol,\nnatural risks', transform=d.get_xaxis_transform(), fontsize=5.6, ha='center', va='bottom',
           color='#6B4E16', linespacing=1.0)
    d.axhline(10, color='#999', lw=0.5, ls=':')
    d.text(buf+0.4, 3, '2% buffer', fontsize=6.0, va='bottom')
    d.set_xlim(0, 30)
    d.set_ylim(0, 102)
    d.set_xlabel('Buffer share of the 30-year sink (%)')
    d.set_ylabel('Probability that losses exceed the buffer (%)')
    d.minorticks_on()
    d.legend(fontsize=5.4, loc='upper right', handlelength=2.8, frameon=True, framealpha=0.92, edgecolor='none', borderpad=0.3)
    letter(d, 'c', -0.22)
    save(fig, 'fig7_buffer.png')


def evidence_counts():
    """Counts behind Fig. 8 (addendum 13.5): for each feature and event, the product-event combinations (or ocean sources, or regions)
    that support it, from the stored results only."""
    from report_values import gcb
    out = {}
    src = J['r1_ocean_sources']['sources']
    out['land'] = {}
    for ev in ('1997', '2015', '2023'):
        rl = abs(gcb(ev)['residual_land'])
        v = [abs(x['two_year_anomaly_PgC'][ev]) < rl for x in src.values() if x.get('two_year_anomaly_PgC') and ev in x['two_year_anomaly_PgC']]
        out['land'][ev] = (sum(v), len(v))
    h1 = J['r1_regional_products']['H1']
    out['source'] = {ev: (h1[ev]['n_positive'], h1[ev]['n_products']) for ev in ('2009', '2015', '2023')}
    prods = [k for k, _ in PROD_EN if k != 'this_project_2015_2020']
    out['sync'], out['lead'] = {}, {}
    for ev in ('2009', '2015', '2023'):
        rs = [regions(k, ev) for k in prods if regions(k, ev) is not None]
        out['sync'][ev] = (sum(all(r[t] > 0 for t in TROP) for r in rs), len(rs))
        tops = [max(TROP, key=lambda t: r[t]) for r in rs]
        out['lead'][ev] = (max(tops.count(t) for t in set(tops)), len(tops))
    p = J['r1_process_split']['products']
    names = ['CT2026_grid', 'CAMS_surface', 'CAMS_satellite', 'Jena_r57_v2025', 'MIP_LNLGOGIS_EnsMean']
    out['fire'] = {}
    for ev in ('2009', '2015', '2023'):
        ks = [k for k in names if ev in p[k]['net']]
        out['fire'][ev] = (sum(p[k]['fire_gfed51'][ev]['tropical_land'] < .5*p[k]['net'][ev]['tropical_land'] for k in ks), len(ks))
    sd = J['r1_drivers']['event_window_anomaly_in_sd']
    out['heat'] = {ev: (sum(sd['t2m_K'][r][ev] > 0 for r, _ in DRV_REG), len(DRV_REG)) for ev in ('2009', '2015', '2023')}
    f = J['r1_drivers']['flux_relation_nonfire']
    dom = [max(f[k][r]['std_regression'], key=lambda t: abs(f[k][r]['std_regression'][t])) == 't2m_K'
           for k in ('CT2026_grid', 'CAMS_surface', 'Jena_r57_v2025') for r, _ in DRV_REG]
    out['driver'] = {'all': (sum(dom), len(dom))}
    for key, d in out.items():
        if 'all' not in d:
            d['all'] = (sum(a for a, _ in d.values()), sum(b for _, b in d.values()))
    return out


def f8_evidence():
    style()
    E = evidence_counts()
    rows = [('land', 'The excess CO$_2$ came from land', 'ocean change smaller than land change (ocean sources)'),
            ('source', 'Tropical land was a net source', 'inversion products (hypothesis H1)'),
            ('sync', 'All four tropical regions released carbon', 'inversion products'),
            ('fire', 'Fire was less than half of the loss', 'inversion products, GFED5.1 fire'),
            ('heat', 'Tropical land was warmer than normal', 'regions, ERA5'),
            ('lead', 'Products agree on the region that lost most', 'largest group of products'),
            ('driver', 'Temperature dominates the non-fire flux', 'product–region regressions')]
    cols = [('1997', '1997–98'), ('2009', '2009–10'), ('2015', '2015–16'), ('2023', '2023–24'), ('all', 'All')]
    fig, ax = plt.subplots(figsize=(7.2, 3.3))
    for i, (key, name, basis) in enumerate(rows):
        y = len(rows)-1-i
        for j, (ev, _) in enumerate(cols):
            x = j*1.05+(0.25 if ev == 'all' else 0)
            if ev not in E[key]:
                ax.text(x, y, '–', ha='center', va='center', fontsize=6.5, color='#999')
                continue
            a, b = E[key][ev]
            sh = a/b
            col = ss.BLUE if sh >= .8 else (ss.ORANGE if sh >= .5 else '#9A9A9A')
            ax.scatter(x, y, s=10+150*sh, color=col, edgecolors='k' if ev == 'all' else 'none', linewidths=.6, zorder=3)
            ax.text(x+.22, y-.02, '%d/%d' % (a, b), ha='left', va='center', fontsize=6.0, color='#333')
        a, b = E[key]['all']
        sh = a/b
        verdict, col = (('robust', ss.BLUE_D) if sh >= .8 else (('mixed', '#A85A00') if sh >= .5 else ('not robust', '#555555')))
        ax.text(-.75, y+.12, name, ha='right', va='center', fontsize=6.6, fontweight='bold')
        ax.text(-.75, y-.24, basis, ha='right', va='center', fontsize=5.6, color='#555')
        ax.text(len(cols)*1.05+.45, y, verdict, ha='left', va='center', fontsize=6.6, color=col, fontweight='bold')
    for j, (ev, lab) in enumerate(cols):
        x = j*1.05+(0.25 if ev == 'all' else 0)
        ax.text(x+.1, len(rows)-.35, lab, ha='center', va='bottom', fontsize=6.6, fontweight='bold' if ev == 'all' else 'normal')
    ax.axvline(4*1.05-.37, color='#bbb', lw=.6)
    ax.set_xlim(-.6, len(cols)*1.05+1.35)
    ax.set_ylim(-.75, len(rows)-.1)
    ax.axis('off')
    hs = [Line2D([], [], marker='o', ls='none', color=c, ms=6, label=t) for c, t in ((ss.BLUE, '≥ 80% support'), (ss.ORANGE, '50–80%'),
                                                                                    ('#9A9A9A', 'below 50%'))]
    ax.legend(handles=hs, loc='upper center', bbox_to_anchor=(.62, .02), ncol=3, fontsize=6.0, frameon=False, handletextpad=.3,
              title='circle area: share of combinations that support the feature', title_fontsize=6.0)
    save(fig, 'fig8_evidence.png')


if __name__ == '__main__':
    raise SystemExit('Since 2026-11-26 the figures are drawn by ms_redraw_main.py (author\'s redraw, Masoud\'s rules); '
                     'this module only supplies what it restyles, and running it would overwrite the redrawn figures.')
    for fn in (f1_global, f2_regional, f3_fire, f4_drivers, f5_forecast, f6_fire_drought, f7_buffer, f8_evidence):
        fn()
        print('ok', fn.__name__)
    import ms_schematic                                                  # Fig. 9, the mechanism schematic
    ms_schematic.main()
