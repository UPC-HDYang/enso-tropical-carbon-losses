"""Mechanism schematic of the CEE manuscript, Fig. 9 (main text since 2026-11-22). Data-driven: circle areas, arrow lengths and
numbers come from the stored results (inversion products, GFED5.1 fire, ERA5 drivers, global carbon budget, buffer comparison and
its net-of-repayment version of addendum 13). Style: figstyle/sci_style.py. Output: manuscript/figures/fig9_mechanism.{png,pdf}
(+ hires/); called by ms_figures.py. Usage (from manuscript/scripts): python3 -B ms_schematic.py"""
import hashlib
import json

import numpy as np
from matplotlib.patches import Circle, FancyArrow, Rectangle

from ms_common import FIG, MS, J, PROD_EN, TROP, plt, ss
from ms_figures import regions

MM = ss.MM
REG = {'SA_tropical': ('Tropical South America', (-60, -6), (-97, -28), (-80, -21.5)),
       'N_Africa': ('Northern Africa', (14, 12), (-52, 18), (-12, 18.5)),
       'S_Africa': ('Southern Africa', (25, -15), (40, -33), (42, -26.6)),
       'Trop_Asia': ('Tropical Asia', (103, 12), (60, 20), (88, 17.5))}       # name, point, label, end of the leader line
EQAS = (112, -1)                                                                # Equatorial Asia marker (Borneo)
RAD = 5.2                                                                       # circle radius (degrees) for 1 PgC (area scaled)
FIRE_PRODS = ('CT2026_grid', 'CAMS_surface', 'CAMS_satellite', 'Jena_r57_v2025', 'MIP_LNLGOGIS_EnsMean')


def num(x, d=2, sign=False):
    s = ('%+.*f' if sign else '%.*f') % (d, x)
    return s.replace('-', '−')


def med_net(ev):
    ps = [k for k, _ in PROD_EN if k != 'this_project_2015_2020' and regions(k, ev) is not None]
    return {r: float(np.median([regions(k, ev)[r] for k in ps])) for r in TROP}, len(ps)


def med_fire(ev, r):
    ps = J['r1_process_split']['products']
    return float(np.median([ps[p]['fire_gfed51'][ev]['regions'][r] for p in FIRE_PRODS if ev in ps[p]['fire_gfed51']]))


def circle(ax, x, y, v, fc, ec=ss.INK, lw=.5, z=5, ls='-'):
    if v > 0:
        ax.add_patch(Circle((x, y), RAD*np.sqrt(v), fc=fc, ec=ec, lw=lw, zorder=z, ls=ls))


def panel_map(ax):
    ss.relief(ax, (-100, 160, -42, 46), frame=.9)
    ax.add_patch(Rectangle((-100, 31), 260, 15, fc='#EAF3FB', ec='none', zorder=1, alpha=.96))
    ax.axhline(31, color=ss.BLUE_L, lw=.8, zorder=2)
    n15, n23 = med_net('2015'), med_net('2023')
    ss.rich_text(ax, -97, 39.6, [('Atmosphere   ', {'color': ss.BLUE_D, 'fontweight': 'bold'}),
                                 ('All four tropical regions released carbon at the same time, in 2015–16 (median of %d inversions) and in 2023–24 (%d)'
                                  % (n15[1], n23[1]), {'color': ss.INK})], fontsize=6.2)
    ss.rich_text(ax, -97, 34.2, [('Most of the release occurred ', {'color': ss.INK}), ('without fire, during heat and drought', {'color': ss.RED_D, 'fontweight': 'bold'}),
                                 ('; fire mattered most in Equatorial Asia, where peat burns', {'color': ss.INK})], fontsize=6.0)
    sd = J['r1_drivers']['event_window_anomaly_in_sd']
    for r, (name, (x, y), (lx, ly), (ex, ey)) in REG.items():
        v15, v23 = n15[0][r], n23[0][r]
        f15, f23 = med_fire('2015', r), med_fire('2023', r)
        for dx, v, f, c in ((-RAD*.75, v15, f15, ss.RED), (RAD*.75, v23, f23, ss.RED_D)):
            circle(ax, x+dx, y, v, c, z=5)
            circle(ax, x+dx, y, max(f, 0), ss.GOLD, z=6)
        tx = [ax.text(lx, ly+5.4, name, fontsize=6.0, fontweight='bold', va='bottom', ha='left', zorder=7, path_effects=ss.halo('white', 1.8))]
        tx += ss.rich_text(ax, lx, ly+2.3, [('2015–16 %s' % num(v15, sign=True), {'color': ss.RED, 'path_effects': ss.halo()}),
                                      ('   2023–24 %s PgC' % num(v23, sign=True), {'color': ss.RED_D, 'path_effects': ss.halo()})], fontsize=5.8)
        tx += ss.rich_text(ax, lx, ly-1.0, [('2015–16: T %s σ, VPD %s σ, soil water %s σ' % (num(sd['t2m_K'][r]['2015'], 1, True),
                                       num(sd['vpd_kPa'][r]['2015'], 1, True), num(sd['soilwater_root_m3m3'][r]['2015'], 1, True)),
                                       {'color': '#7A4A12', 'path_effects': ss.halo()})], fontsize=5.4)
        fig = ax.figure
        r_ = fig.canvas.get_renderer()
        bb = [ax.transData.inverted().transform(tt.get_window_extent(renderer=r_)) for tt in tx]
        x0, x1 = min(b[0][0] for b in bb), max(b[1][0] for b in bb)
        y0b, y1b = min(b[0][1] for b in bb), max(b[1][1] for b in bb)
        ey = y1b+.4 if ly < y else y0b-.4                                   # top edge of a label below the point, bottom edge above
        ex = x1 if x1 < x else (x0 if x0 > x else x)
        ax.plot([x, ex], [y, ey], color=ss.INK, lw=.5, zorder=4)
    ps = J['r1_process_split']['products']
    eq_net = float(np.median([ps[p]['net']['2015']['regions']['TA_EQAS_part'] for p in FIRE_PRODS]))
    eq_fire = med_fire('2015', 'TA_EQAS_part')
    peat = J['r3_fire_peat']['years']['2015']['peat']
    ax.plot(*EQAS, marker='*', ms=11, color=ss.GOLD, mec=ss.INK, mew=.6, zorder=8)
    ex0 = 84                                                                    # label in the Indian Ocean, below the star
    tx = [ax.text(ex0, -13.0, 'Equatorial Asia, 2015–16', fontsize=5.8, fontweight='bold', zorder=8, path_effects=ss.halo('white', 1.8))]
    tx += ss.rich_text(ax, ex0, -16.2, [('net %s, fire %s PgC' % (num(eq_net, sign=True), num(eq_fire)), {'color': '#B8860B', 'path_effects': ss.halo()})], fontsize=5.6)
    tx += ss.rich_text(ax, ex0, -19.2, [('peat fires %.2f PgC' % (peat/1000), {'color': '#B8860B', 'path_effects': ss.halo()})], fontsize=5.6)
    r_ = ax.figure.canvas.get_renderer()
    bb = [ax.transData.inverted().transform(tt.get_window_extent(renderer=r_)) for tt in tx]
    x0, x1, ytop = min(b[0][0] for b in bb), max(b[1][0] for b in bb), max(b[1][1] for b in bb)
    ax.plot([EQAS[0], min(max(EQAS[0], x0), x1)], [EQAS[1], ytop+.4], color=ss.INK, lw=.5, zorder=4)
    ax.set_xticks([])
    ax.set_yticks([])
    for xx, v in ((-26, .25), (-17.5, .5), (-6, 1.0)):
        ax.add_patch(Circle((xx, -31.5), RAD*np.sqrt(v), fc='none', ec=ss.INK, lw=.5, zorder=8))
        ax.text(xx, -31.5-RAD*np.sqrt(v)-.8, '%g' % v, ha='center', va='top', fontsize=5.2, zorder=8)
    ax.text(2.5, -31.5, 'PgC', fontsize=5.4, va='center', zorder=8)
    hs = [Circle((0, 0), 1, fc=ss.RED, ec=ss.INK, lw=.45), Circle((0, 0), 1, fc=ss.RED_D, ec=ss.INK, lw=.45),
          Circle((0, 0), 1, fc=ss.GOLD, ec=ss.INK, lw=.45)]
    from matplotlib.legend_handler import HandlerPatch

    class HC(HandlerPatch):
        def create_artists(self, legend, orig, xd, yd, w, h, fs, trans):
            c = Circle((w/2-xd, h/2-yd), h*.55, fc=orig.get_facecolor(), ec=ss.INK, lw=.45, transform=trans)
            return [c]
    ss.legend(ax, hs, ['net source, July 2015–June 2016', 'net source, July 2023–June 2024', 'fire part (GFED5.1), same window'],
              handler_map={Circle: HC()}, loc='upper center', bbox_to_anchor=(.5, -.015), ncol=3, fontsize=5.8, handlelength=1.2, box='grey')


def panel_budget(ax):
    """two-year anomalies of the global budget terms, chained as arrows from zero to the atmospheric growth (GCB2025)"""
    g = J['r1r2_global']['gcb_anomalies']
    s = lambda k, ev: g[k]['events'][ev]['two_year_sum']  # noqa: E731
    for i, ev in enumerate(('1997', '2015', '2023')):
        fos = s('fossil emissions excluding carbonation', ev)-s('cement carbonation sink', ev)
        luc, oce = s('land-use change emissions', ev), s('ocean sink', ev)
        sink = fos+luc-s('atmospheric growth', ev)-oce                   # residual land sink anomaly (negative: less uptake)
        steps = (('fossil', fos, ss.GREY), ('land use', luc, '#9C6B3C'), ('ocean', -oce, ss.BLUE), ('land', -sink, ss.RED))
        y = 0.
        for k, (nm, v, c) in enumerate(steps):
            xx = i+(k-1.5)*.17
            if abs(v) > .02:
                ax.add_patch(FancyArrow(xx, y, 0, v, width=.11, head_width=.17, head_length=min(.18, abs(v)*.6), length_includes_head=True,
                                        fc=c, ec=ss.INK, lw=.45, zorder=3))
            y += v
        gr = s('atmospheric growth', ev)
        assert abs(y-gr) < 1e-9
        ax.plot([i-.4, i+.4], [gr, gr], color=ss.INK, lw=1.0, ls=(0, (2, 1.2)), zorder=4)
        ax.text(i, gr+.12, 'atmosphere %s' % num(gr, 1, True), ha='center', va='bottom', fontsize=5.6, fontweight='bold')
        ax.text(i+.32, gr+sink/2, 'land\n%s' % num(-sink, 1, True), ha='left', va='center', fontsize=5.4, color=ss.RED_D)
    ax.axhline(0, color=ss.INK, lw=.5)
    ax.set_xticks(range(3))
    ax.set_xticklabels(['1997–98', '2015–16', '2023–24'])
    ax.set_xlim(-.55, 2.75)
    ax.set_ylim(-1.15, 3.0)
    ax.set_ylabel('Two-year anomaly added to\nthe atmosphere (PgC)')
    hs = [Rectangle((0, 0), 1, 1, fc=c, ec=ss.INK, lw=.45) for c in (ss.GREY, '#9C6B3C', ss.BLUE, ss.RED)]
    ss.legend(ax, hs, ['fossil emissions', 'land-use change', 'ocean (down: more uptake)', 'land (up: less uptake)'], loc='upper center',
              bbox_to_anchor=(.5, -.13), fontsize=5.4, ncol=4, handlelength=1.0, columnspacing=.8, box='grey')


def net_buffer():
    """addendum 13.1 (source_data_posthoc/r3_posthoc_13.json, SHA256SUMS checked): expected loss net of the repayment"""
    sd = MS/'source_data_posthoc'
    sums = dict(line.split()[::-1] for line in (sd/'SHA256SUMS').read_text().splitlines() if line.strip())
    raw = (sd/'r3_posthoc_13.json').read_bytes()
    assert hashlib.sha256(raw).hexdigest() == sums['r3_posthoc_13.json']
    return json.loads(raw)['13_1_net_buffer']


def panel_buffer(ax):
    """30 squares = 30 years of the mean 2015-2024 land sink; red: expected El Nino loss at the 1980-2026 frequency that is not
    regained within two to three years, light red: the regained part; grey: buffer"""
    B, C = J['r3_buffer']['B'], J['r3_buffer']['C']
    loss = C['loss_fraction_of_30yr_sink']['k_emp']*30                 # in years of the mean sink
    NB = net_buffer()
    net = NB['share_k_emp_mean_net']*30
    assert 0 < net < loss
    buf = C['buffer_reference']*30
    k = 0
    for row in range(5):
        for col in range(6):
            x0, y0 = col*1.1, (4-row)*1.1
            ax.add_patch(Rectangle((x0, y0), 1, 1, fc='#DDEBD7', ec='white', lw=.8, zorder=1))
            fl, fn = min(max(loss-k, 0), 1), min(max(net-k, 0), 1)
            if fl > 0:
                ax.add_patch(Rectangle((x0, y0), fl, 1, fc=ss.RED_L, ec='none', zorder=2))
            if fn > 0:
                ax.add_patch(Rectangle((x0, y0), fn, 1, fc=ss.RED, ec='none', zorder=2))
            fb = min(max(buf-(29-k), 0), 1)                                 # the buffer fills from the last square backwards
            if fb > 0:
                ax.add_patch(Rectangle((x0+1-fb, y0), fb, 1, fc=ss.GREY, ec='none', zorder=3))
            k += 1
    ax.set_xlim(-.1, 6.7)
    ax.set_ylim(-4.1, 5.6)
    ax.set_aspect('equal')
    ax.set_anchor('W')
    ax.axis('off')
    yr = B['events']
    lo, hi = min(e['sink_years'] for e in yr.values()), max(e['sink_years'] for e in yr.values())
    lines = (([('■ ', '#B9D3AE')], ('30 squares: 30 years of the global land sink', '#3F6B34', 'normal')),
             ([('■', ss.RED), ('■ ', ss.RED_L)], ('expected loss to strong El Niño events: %.0f%%' % (100*C['loss_fraction_of_30yr_sink']['k_emp']),
                                                 ss.RED_D, 'bold')),
             ([('■■ ', 'none')], ('(%.1f events per 30 years, the 1980–2026 rate)' % C['k_per_30yr_empirical'], ss.RED_D, 'normal')),
             ([('■ ', ss.RED)], ('not regained within two to three years: %.0f%%' % (100*NB['share_k_emp_mean_net']), ss.RED_D, 'bold')),
             ([('■ ', ss.GREY)], ('average REDD+ buffer for all natural risks: %.0f%%' % (100*C['buffer_reference']), '#555555', 'bold')),
             ([('', ss.INK)], ('one strong El Niño: %s–%s years of the sink' % (num(lo), num(hi)), ss.INK, 'normal')))
    for k_, (marks, (s, cs, fw)) in enumerate(lines):
        ss.rich_text(ax, -.05, -.45-.62*k_, [(m, {'color': cm}) for m, cm in marks]+[(s, {'color': cs, 'fontweight': fw})], fontsize=5.5)


def main():
    ss.apply()
    fig = plt.figure(figsize=(180*MM, 122*MM))
    ax = fig.add_axes([.03, .515, .94, .475])
    panel_map(ax)
    ss.letter(ax, 'a', x=-.025, y=1.0)
    ax = fig.add_axes([.09, .12, .5, .29])
    panel_budget(ax)
    ss.letter(ax, 'b', x=-.16, y=1.03)
    ax = fig.add_axes([.66, .04, .33, .40])
    panel_buffer(ax)
    ss.letter(ax, 'c', x=-.05, y=1.0)
    ss.save(fig, FIG/'fig9_mechanism.png')
    print(FIG/'fig9_mechanism.png')


if __name__ == '__main__':
    raise SystemExit('Since 2026-11-26 the figures are drawn by ms_redraw_main.py (author\'s redraw, Masoud\'s rules); '
                     'running this module would overwrite them.')
