"""Shared set-up of the CEE manuscript figures/values: reuses the stage-report source_data (report_20261106/source_data, sha256 in
SHA256SUMS) and its loaders; English labels; figures to manuscript/figures."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
MS = HERE.parent
REP = MS.parent/'report_20261106'
sys.path.insert(0, str(REP/'scripts'))

import common as rc  # noqa: E402  (stage-report loaders: J, colours, ONI / NOAA readers)
from common import BLUE, GRAY, GREEN, ORANGE, PCOL, SKY, TROP, VERM, YELLOW, PURPLE, J, noaa_growth, oni, plt  # noqa: E402,F401

sys.path.insert(0, str(MS.parent/'figstyle'))
import sci_style as ss  # noqa: E402  (style of 2026-11-19, after Lin et al. 2026, Science)

BLUE, SKY, GREEN, ORANGE, VERM, PURPLE, YELLOW, GRAY = ss.BLUE, ss.SKY, ss.TEAL, ss.ORANGE, ss.RED, ss.PURPLE, ss.GOLD, ss.GREY
PCOL = {k: ss.PRODUCT[k] for k in rc.PCOL}
FIG = MS/'figures'
TROP_EN = {'SA_tropical': 'Tropical S. America', 'N_Africa': 'Northern Africa', 'S_Africa': 'Southern Africa', 'Trop_Asia': 'Tropical Asia'}
PROD_EN = [('CT2026', 'CarbonTracker CT2026'), ('CAMS_surface', 'CAMS (in situ)'), ('CAMS_satellite', 'CAMS (satellite)'),
           ('Jena_r57_v2025', 'Jena CarboScope'), ('MIP_LNLGOGIS_EnsMean', 'OCO-2 v10 MIP mean'),
           ('this_project_2015_2020', 'This study (GEOS-Chem)')]


def doc(fn):
    """A frozen document: the project root, or docs/ inside the data-and-code bundle."""
    return MS.parent/'docs'/fn


def style():
    ss.apply()


def save(fig, name):
    ss.save(fig, FIG/name)


def protocol_digest(name):
    """Read the archival digest and verify the original protocol when supplied."""
    import csv
    import hashlib
    with (MS.parent / 'PROTOCOLS.tsv').open() as stream:
        records = {Path(row['archive_path']).name: row['archive_sha256'] for row in csv.DictReader(stream, delimiter='\t')}
    expected = records[name]
    source = doc(name)
    if source.is_file() and hashlib.sha256(source.read_bytes()).hexdigest() != expected:
        raise ValueError(f'Protocol checksum mismatch: {name}')
    return expected
