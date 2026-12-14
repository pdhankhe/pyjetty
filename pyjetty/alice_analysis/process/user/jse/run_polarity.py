"""
Solenoid (L3) field polarity per run, for the dphi* track-merging pair cut.

The dphi* cut depends on charge * Bz, so the sign of the field of the run a
track was recorded in (data) or anchored to (MC) is needed. It is stored on
each particle together with its charge: ecorrel.set_charge(pj, q, bfield_sign).

LHC24_ppref: these 13 runs are all the runs in the data BerkeleyTrees and in
the anchored MC (LHC26c5). Add new runs here; an unknown run raises an error
rather than silently assuming a polarity.
"""

import os
import re

BFIELD_SIGN = {
    # positive polarity
    559348: +1,
    559361: +1,
    559362: +1,
    559385: +1,
    559387: +1,
    # negative polarity
    559408: -1,
    559409: -1,
    559410: -1,
    559423: -1,
    559437: -1,
    559443: -1,
    559444: -1,
    559456: -1,
}


def bfield_sign(run_number):
    """+1 / -1 field polarity of a run. Raises KeyError for unknown runs."""
    run_number = int(run_number)
    if run_number not in BFIELD_SIGN:
        raise KeyError(f"Run {run_number} has no field polarity in run_polarity.py "
                       f"(needed for the dphi* pair cut). Please add it to BFIELD_SIGN.")
    return BFIELD_SIGN[run_number]


def run_number_from_path(path):
    """Anchored run number from an MC file path, e.g.
    .../mc_central/LHC26c5/0/559423/14/BerkeleyTrees.root -> 559423
    (the first path component that is a 6-digit number). None if not found."""
    for part in os.path.normpath(path).split(os.sep):
        if re.fullmatch(r"\d{6}", part):
            return int(part)
    return None
