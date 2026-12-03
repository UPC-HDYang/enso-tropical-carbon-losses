#!/usr/bin/env python3
"""Monthly mass closure of a prior-flux run (PLANB_DESIGN_20261106.md section 5 "先验运行：各月质量闭合"; the check was in the design but
had not been implemented - written 2026-11-08). Read-only. For every month with restarts at its start and end:
  dM = M(t1) - M(t0), M = sum SpeciesRst_CO2 x DELPDRY*100/g x AREA x 12.011/28.9644 (kg C);
  E = sum over the 8 HEMCO categories (BalBiosph ... CO2SurfCorr) x AREA x seconds x 12.011/44.01 (monthly diagnostics, all levels;
      version 2: EmisCO2_Total of the diagnostics excludes BiomassBurn, found on the 2015-2020 run; E_Total also reported);
  P = sum ProdCO2fromCO x Met_AIRVOL x 1e6 x seconds / N_A x 12.011e-3 (ProdLoss and StateMet monthly means);
  residual = dM - E - P (PgC); also the dry-air mass change of the month and the residual after removing X_global(t0) x dMdry.
Usage: python3 -B pb_priorflux_closure.py 2015_2020|2021_2026 -> planb/gates/priorflux_closure_<run>.json
"""

from pathlib import Path
import os
RELEASE_ROOT = Path(__file__).resolve().parents[2]
RELEASE_MODEL_ROOT = Path(os.environ.get("GCB2D_ROOT", RELEASE_ROOT / "external" / "gcb2d"))

import calendar
import glob
import hashlib
import json
import sys
from pathlib import Path

sys.path.insert(0, str(RELEASE_MODEL_ROOT / 'science_restart_20260929/main_line/holdout_201808'))
import numpy as np  # noqa: E402
from ncreader import NC  # noqa: E402

RUN = sys.argv[1]
R = Path(str(RELEASE_MODEL_ROOT / 'rundirs/priorflux_%s') % RUN)
OUT = Path(str(RELEASE_ROOT / 'planb/gates/priorflux_closure_v2_%s.json') % RUN)
CATS = ['BalBiosph', 'NetTerrExch', 'BiomassBurn', 'FossilFuel', 'Ocean', 'Ship', 'Aviation', 'CO2SurfCorr']
G, MAIR, MC, MCO2, NA = 9.80665, 28.9644, 12.011, 44.01, 6.02214076e23


def restart(ym):
    with NC(str(R/('Restarts/GEOSChem.Restart.%04d%02d01_0000z.nc4' % ym))) as n:
        x = np.asarray(n.read('SpeciesRst_CO2')[0], float)
        dp = np.asarray(n.read('Met_DELPDRY')[0], float)
        area = np.asarray(n.read('AREA'), float)
    mdry = dp*100./G*area[None]
    return float((x*mdry).sum()*MC/MAIR), float(mdry.sum()), float((x*mdry).sum()/mdry.sum())


def nxt(y, m):
    return (y+1, 1) if m == 12 else (y, m+1)


def main():
    assert not OUT.exists(), OUT
    months = sorted({(int(p.name[17:21]), int(p.name[21:23])) for p in (R/'Restarts').glob('GEOSChem.Restart.*_0000z.nc4')})
    rows = []
    for ym in months:
        if nxt(*ym) not in months:
            continue
        y, m = ym
        sec = calendar.monthrange(y, m)[1]*86400.
        hd = R/('OutputDir/HEMCO_diagnostics.%04d%02d010000.nc' % ym)
        pl = R/('OutputDir/GEOSChem.ProdLoss.%04d%02d01_0000z.nc4' % ym)
        sm = R/('OutputDir/GEOSChem.StateMet.%04d%02d01_0000z.nc4' % ym)
        if not (hd.exists() and pl.exists() and sm.exists()):
            continue
        m0, d0, x0 = restart(ym)
        m1, d1, _ = restart(nxt(*ym))
        with NC(str(hd)) as n:
            area = np.asarray(n.read('AREA'), float)
            def tot(v):
                x = np.asarray(n.read(v)[0], float)
                return float(((x.sum(axis=0) if x.ndim == 3 else x)*area).sum()*sec*MC/MCO2)
            E_total = tot('EmisCO2_Total')
            E = sum(tot('EmisCO2_'+c) for c in CATS)
        with NC(str(pl)) as n:
            p = np.asarray(n.read('ProdCO2fromCO')[0], float)
        with NC(str(sm)) as n:
            vol = np.asarray(n.read('Met_AIRVOL')[0], float)
        P = float((p*vol*1e6).sum()*sec/NA*MC*1e-3)
        dM = m1-m0
        res = dM-E-P
        rows.append({'month': '%04d-%02d' % ym, 'dM_PgC': dM*1e-12, 'E_PgC': E*1e-12, 'E_Total_diag_PgC': E_total*1e-12, 'P_PgC': P*1e-12,
                     'residual_PgC': res*1e-12,
                     'dMdry_rel': (d1-d0)/d0, 'residual_after_dry_mass_PgC': (res-x0*(d1-d0)*MC/MAIR)*1e-12})
    r = np.array([q['residual_PgC'] for q in rows])
    ra = np.array([q['residual_after_dry_mass_PgC'] for q in rows])
    out = {'run': str(R), 'script_sha256': hashlib.sha256(Path(__file__).resolve().read_bytes()).hexdigest(), 'n_months': len(rows),
           'max_abs_residual_PgC': float(abs(r).max()), 'mean_abs_residual_PgC': float(abs(r).mean()),
           'max_abs_residual_after_dry_mass_PgC': float(abs(ra).max()), 'mean_abs_E_PgC': float(np.mean([abs(q['E_PgC']) for q in rows])),
           'rows': rows}
    OUT.write_text(json.dumps(out, indent=1))
    print(json.dumps({k: v for k, v in out.items() if k != 'rows'}))


if __name__ == '__main__':
    main()
