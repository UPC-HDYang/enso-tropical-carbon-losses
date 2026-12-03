"""Shared loading and style for the 2026-11-06 stage report (presentation only; every number comes from source_data/)."""
import json
from pathlib import Path

import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT/'source_data'
FIG = ROOT/'figures'
J = {p.stem: json.loads(p.read_text()) for p in sorted(SRC.glob('*.json'))}

# Okabe-Ito colours
BLUE, SKY, GREEN, ORANGE, VERM, PURPLE, YELLOW, GRAY = ('#0072B2', '#56B4E9', '#009E73', '#E69F00', '#D55E00', '#CC79A7',
                                                       '#F0E442', '#999999')
TROP = ['SA_tropical', 'N_Africa', 'S_Africa', 'Trop_Asia']
TROP_CN = {'SA_tropical': '南美热带', 'N_Africa': '北非', 'S_Africa': '南非', 'Trop_Asia': '热带亚洲'}
PRODUCTS = [('CT2026', 'CarbonTracker CT2026'), ('CAMS_surface', 'CAMS 地面站版'), ('CAMS_satellite', 'CAMS 卫星版'),
            ('Jena_r57_v2025', 'Jena CarboScope'), ('MIP_LNLGOGIS_EnsMean', 'OCO-2 MIP 集合平均'),
            ('this_project_2015_2020', '本项目 2015–2020 反演')]
PCOL = {'CT2026': BLUE, 'CAMS_surface': ORANGE, 'CAMS_satellite': YELLOW, 'Jena_r57_v2025': GREEN,
        'MIP_LNLGOGIS_EnsMean': PURPLE, 'this_project_2015_2020': GRAY}
SEAS = {'DJF': 1, 'JFM': 2, 'FMA': 3, 'MAM': 4, 'AMJ': 5, 'MJJ': 6, 'JJA': 7, 'JAS': 8, 'ASO': 9, 'SON': 10, 'OND': 11, 'NDJ': 12}


def noaa_growth():
    """NOAA GML global annual CO2 growth rate, ppm/yr."""
    out = {}
    for line in (SRC/'raw/co2_gr_gl.txt').read_text().splitlines():
        f = line.split()
        if f and not line.startswith('#'):
            out[int(f[0])] = float(f[1])
    return out


def oni():
    """ONI by centre month (DJF -> Jan, ..., NDJ -> Dec), as in code/enso_io.py."""
    out = {}
    for line in (SRC/'raw/oni.ascii.txt').read_text().splitlines():
        f = line.split()
        if f and f[0] in SEAS:
            out[(int(f[1]), SEAS[f[0]])] = float(f[-1])
    return out


def style():
    plt.rcParams.update({
        'font.family': ['Hiragino Sans GB', 'Arial Unicode MS', 'DejaVu Sans'], 'font.size': 8.5, 'axes.titlesize': 9.5,
        'axes.labelsize': 8.5, 'legend.fontsize': 7.5, 'xtick.labelsize': 8, 'ytick.labelsize': 8, 'axes.spines.top': False,
        'axes.spines.right': False, 'figure.dpi': 110, 'savefig.dpi': 200, 'legend.frameon': False, 'axes.titleweight': 'bold',
        'axes.titlelocation': 'left', 'axes.unicode_minus': True,
    })


def save(fig, name):
    FIG.mkdir(exist_ok=True)
    fig.savefig(FIG/name, bbox_inches='tight', facecolor='white')
    plt.close(fig)
