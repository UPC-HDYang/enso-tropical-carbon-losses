#!/usr/bin/env python3
"""List the variables (shape, units, long_name) of netCDF files, read-only. Usage: python3 -B inspect_nc.py <file> [...]"""

from pathlib import Path
import os
RELEASE_ROOT = Path(__file__).resolve().parents[1]
RELEASE_MODEL_ROOT = Path(os.environ.get("GCB2D_ROOT", RELEASE_ROOT / "external" / "gcb2d"))

import ctypes as ct
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, str(RELEASE_MODEL_ROOT / 'science_restart_20260929/main_line/holdout_201808'))
import ncreader  # noqa: E402
from ncreader import NC  # noqa: E402

LIB = ncreader._lib


def attr(f, name, var):
    try:
        return f.attr(name, var)
    except Exception:  # noqa: BLE001
        return ''


for p in sys.argv[1:]:
    with NC(p) as f:
        nv = ct.c_int()
        f._ok(LIB.nc_inq_nvars(f.id, ct.byref(nv)))
        print('==', p)
        for i in range(nv.value):
            buf = ct.create_string_buffer(256)
            f._ok(LIB.nc_inq_varname(f.id, i, buf))
            n = buf.value.decode()
            print('  ', n, f.shape(n), attr(f, 'units', n), '|', str(attr(f, 'long_name', n))[:70])
