#!/usr/bin/env python3
"""PLANB_ADDENDUM_1 section 4 (user consent 2026-11-07): 2023 production-prior inputs with check 3 recorded instead of asserted.
NOT pre-specified. The function is generated from the source of my_prior_inputs.production_prior by replacing exactly one line (the
final assert) with the same assert on the segB pulses only; every other check stays an assert. For 2023 check 3 must then equal the
value recorded in the addendum (1.005847525159775e-05) and the confirmatory test (diag/check3_result.json) must say 'hypothesis holds'.
--gate (YEAR 2018 or 2024): the generated function must return bit-identical monthly, glob and checks to the original; writes
diag/add1_gate_<Y>.json. Main run (YEAR 2023 only): both gates passed -> pb_prior_inputs.main() with the generated function, then the
field 'addendum1' is added to <OUT>/prior_inputs_planb.json. Usage: GCB_YEAR=Y python3 -B pb_prior_inputs_add1.py [--gate]
"""

from pathlib import Path
RELEASE_ROOT = Path(__file__).resolve().parents[2]

import hashlib
import inspect
import json
import sys
from pathlib import Path

sys.path.insert(0, str(RELEASE_ROOT / 'planb/code'))
import numpy as np  # noqa: E402

import my_config as cfg  # noqa: E402
import my_prior_inputs as mp  # noqa: E402
import pb_prior_inputs as pbi  # noqa: E402

DIAG = Path(str(RELEASE_ROOT / 'planb/diag'))
DOC = Path(str(RELEASE_ROOT / 'docs/PLANB_ADDENDUM_1_CHECK3_20261107.md'))
DOC_SHA = '8d5180bc29befe29e2157eb0e049699cd4ddfd3edf472332460919a1f1f1141d'
RECORDED = 1.005847525159775e-05
OLD = "    assert checks['segB_pulses_max_abs'] == 0. and checks['segB_global_rel_err_max'] < 1e-5, checks\n"
NEW = "    assert checks['segB_pulses_max_abs'] == 0., checks\n"


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def generated():
    src = inspect.getsource(mp.production_prior)
    assert src.count(OLD) == 1, 'final assert not found exactly once'
    new = src.replace(OLD, NEW)
    a, b = src.splitlines(), new.splitlines()
    assert len(a) == len(b) and sum(x != y for x, y in zip(a, b)) == 1
    ns = {}
    exec(compile(new, mp.__file__+':production_prior[addendum1]', 'exec'), mp.__dict__, ns)
    return ns['production_prior']


def gate():
    assert cfg.YEAR in (2018, 2024), cfg.YEAR
    W, pgc = mp.pc.weights(), mp.year_pgc()
    m0, g0, c0 = mp.production_prior(W, pgc)
    m1, g1, c1 = generated()(W, pgc)
    res = {'year': cfg.YEAR, 'monthly_identical': all(np.array_equal(m0[c], m1[c]) for c in m0) and set(m0) == set(m1),
           'glob_identical': all(np.array_equal(g0[c], g1[c]) for c in g0) and set(g0) == set(g1), 'checks_identical': c0 == c1,
           'checks': c1, 'script_sha256': sha(Path(__file__).resolve())}
    res['gate_pass'] = res['monthly_identical'] and res['glob_identical'] and res['checks_identical']
    (DIAG/('add1_gate_%d.json' % cfg.YEAR)).write_text(json.dumps(res, indent=1))
    print(json.dumps(res))
    return res['gate_pass']


def main():
    assert cfg.YEAR == 2023, cfg.YEAR
    assert sha(DOC) == DOC_SHA, 'addendum changed'
    for y in (2018, 2024):
        assert json.loads((DIAG/('add1_gate_%d.json' % y)).read_text())['gate_pass'], 'gate %d' % y
    c3 = json.loads((DIAG/'check3_result.json').read_text())
    assert c3['P2']['verdict'] == 'hypothesis holds', c3['P2']
    gen, seen = generated(), {}

    def production_prior_add1(W, pgc):
        monthly, glob, checks = gen(W, pgc)
        assert checks['segB_global_rel_err_max'] == RECORDED, checks
        seen.update(checks)
        return monthly, glob, checks

    mp.production_prior = production_prior_add1
    pbi.main()
    path = cfg.OUT/'prior_inputs_planb.json'
    out = json.loads(path.read_text())
    assert out['production_prior_checks'] == seen
    out['addendum1'] = {'label': 'NOT pre-specified (PLANB_ADDENDUM_1, user consent 2026-11-07)', 'doc': str(DOC), 'doc_sha256': DOC_SHA,
                        'check3_value': RECORDED, 'check3_threshold': 1e-5, 'check3_passed': False,
                        'pre_specified_outcome': '2023 H2-B not judged (PLANB_DESIGN_20261106.md section 4)',
                        'confirmatory_P2': c3['P2'], 'check3_result_sha256': sha(DIAG/'check3_result.json'),
                        'gates_sha256': {y: sha(DIAG/('add1_gate_%d.json' % y)) for y in (2018, 2024)},
                        'script_sha256': sha(Path(__file__).resolve())}
    path.write_text(json.dumps(out, indent=1))
    print(json.dumps({'addendum1': out['addendum1']['label'], 'check3': RECORDED}))


if __name__ == '__main__':
    if '--gate' in sys.argv:
        sys.exit(0 if gate() else 1)
    main()
