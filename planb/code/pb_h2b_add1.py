#!/usr/bin/env python3
"""H2-B under PLANB_ADDENDUM_1 (user consent 2026-11-07). NOT pre-specified for the verdict; the computation is pb_h2b.main() unchanged.
Pre-specified outcome (PLANB_DESIGN_20261106.md section 4): 2023 check 3 failed -> 2023 H2-B not judged -> H2-B not judged.
This script runs the pre-specified computation (pb_h2b.main, output redirected), then relabels: the key 'H2B' becomes
'H2B_post_hoc_addendum1', and 'H2B_pre_specified' = 'not judged' is added. Requires 2023 prior_inputs_planb.json to carry the
'addendum1' field and 2024 not. The pre-specified script pb_h2b.py is not run on its own (its unlabelled verdict would be misleading).
Output planb/h2b_2023_2024_add1.json. Usage: python3 -B pb_h2b_add1.py
"""

from pathlib import Path
RELEASE_ROOT = Path(__file__).resolve().parents[2]

import hashlib
import json
import os
import sys
from pathlib import Path

sys.path.insert(0, str(RELEASE_ROOT / 'planb/code'))
import pb_h2b as hb  # noqa: E402

PB = hb.PB
FINAL = PB/'h2b_2023_2024_add1.json'
PART = PB/'h2b_2023_2024_add1.partial.json'


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def main():
    assert not FINAL.exists() and not PART.exists() and not hb.OUT.exists()
    p23, p24 = (json.loads((PB/('y%d/prior_inputs_planb.json' % y)).read_text()) for y in (2023, 2024))
    assert 'addendum1' in p23 and 'addendum1' not in p24
    hb.OUT = PART
    hb.main()
    res = json.loads(PART.read_text())
    verdict = res.pop('H2B')
    out = {'H2B_pre_specified': 'not judged: 2023 check 3 failed (1.006e-5 vs 1e-5); PLANB_DESIGN_20261106.md section 4',
           'H2B_post_hoc_addendum1': verdict,
           'label': 'NOT pre-specified: 2023 continued under PLANB_ADDENDUM_1 (confirmatory test passed, user consent 2026-11-07)',
           'addendum1_2023': p23['addendum1'], 'pb_h2b_sha256': sha(hb.__file__), 'script_sha256': sha(Path(__file__).resolve())}
    out.update(res)
    PART.write_text(json.dumps(out, indent=1))
    os.replace(PART, FINAL)
    print(json.dumps({k: out[k] for k in ('H2B_pre_specified', 'H2B_post_hoc_addendum1', 'trop_asia_event_anomaly_PgC_yr',
                                          'difference_all_minus_noOGind')}))


if __name__ == '__main__':
    main()
