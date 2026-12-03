#!/usr/bin/env python3
"""H2 of RESEARCH_DESIGN_20261105.md section 4 (ADDENDUM_1 D), read-only: robustness of the 2015-16 Tropical Asia anomaly of this
project's 2015-2020 one-year joint updates (production prior B0, original 4x5 transport) to leaving out the tropical-Indian ocean
glint. Event years 2015, 2016; baseline years 2017, 2018, 2020 (neutral by annual-mean ONI, ADDENDUM_1 A). Anomaly = event mean -
baseline mean, for the 'all' and the 'noOGind' configuration of multiyear_2015_2020/oco_noind/y<Y>_orig.json (stored, unchanged);
robust if |anomaly(all) - anomaly(noOGind)| < 0.5 |anomaly(all)|. Output analysis/h2_trop_asia.json. Usage: python3 -B h2_trop_asia.py
"""

from pathlib import Path
import os
RELEASE_ROOT = Path(__file__).resolve().parents[1]
RELEASE_MODEL_ROOT = Path(os.environ.get("GCB2D_ROOT", RELEASE_ROOT / "external" / "gcb2d"))

import json
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import enso_io as io  # noqa: E402

NI = Path(str(RELEASE_MODEL_ROOT / 'science_restart_20260929/main_line/multiyear_2015_2020/oco_noind'))
OUT = io.ROOT/'analysis/h2_trop_asia.json'
EVENT, BASE, TA = (2015, 2016), (2017, 2018, 2020), 8


def main():
    io.check_docs()
    assert not OUT.exists(), OUT
    aoni = {}
    for (y, m), v in io.oni().items():
        aoni.setdefault(y, []).append(v)
    aoni = {y: float(np.mean(v)) for y, v in aoni.items() if len(v) == 12}
    assert all(abs(aoni[y]) < 0.5 for y in BASE) and abs(aoni[2019]) >= 0.5, {y: aoni[y] for y in range(2015, 2021)}
    ta, files = {'all': {}, 'noOGind': {}}, {}
    for y in range(2015, 2021):
        p = NI/('y%d_orig.json' % y)
        d = json.loads(p.read_text())
        assert d['year'] == y and d['transport'] == 'orig' and d['regions'][TA] == 'Trop_Asia', (y, d['regions'][TA])
        files[str(p)] = io.sha(p)
        for c in ta:
            ta[c][y] = d['configs'][c]['B0']['annual_absolute_PgC_yr'][TA]
    an = {c: float(np.mean([v[y] for y in EVENT])-np.mean([v[y] for y in BASE])) for c, v in ta.items()}
    diff = an['all']-an['noOGind']
    out = {'design_sha256': io.DESIGN_SHA, 'addendum1_sha256': io.ADD1_SHA, 'script_sha256': io.sha(Path(__file__).resolve()),
           'inputs_sha256': dict(files, **io.USED), 'annual_mean_oni': {y: aoni[y] for y in range(2015, 2021)},
           'trop_asia_B0_PgC_yr': ta, 'event_years': EVENT, 'baseline_years': BASE, 'event_anomaly_PgC_yr': an,
           'difference_all_minus_noOGind': diff, 'criterion': '|diff| < 0.5 |anomaly(all)|',
           'H2': 'robust' if abs(diff) < 0.5*abs(an['all']) else 'not_robust'}
    OUT.write_text(json.dumps(out, indent=1))
    print(json.dumps({k: out[k] for k in ('trop_asia_B0_PgC_yr', 'event_anomaly_PgC_yr', 'difference_all_minus_noOGind', 'H2')}, indent=1))


if __name__ == '__main__':
    main()
