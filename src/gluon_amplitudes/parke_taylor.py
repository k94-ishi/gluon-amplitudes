"""Step 3: the Parke-Taylor (MHV) formula, and its anti-MHV parity conjugate.

Not yet implemented -- out of scope for the current MVP (see README.md,
"Status"). This module fixes the planned interface and target formula so
that it can eventually be cross-checked against Step 2 (feynman.BerendsGiele)
and reused as a closed-form building block by Step 4 (BCFW, see bcfw.py).

Planned formula (reference: references/references.jsonl id
"dixon-1996-efficient-amplitudes", eq. (65)):

    A_n(1^+,...,i^-,...,j^-,...,n^+) = i <ij>^4 / (<12><23>...<n-1,n><n1>)

including the explicit overall `i`, matching the normalization already fixed
in feynman.py (see docs/conventions.md, "Normalization: the overall i and the
gluon propagator").

The eventual `closed_form_amplitude(lams, lamts, helicities)` entry point
should take plain lists of spinors (not a single global Kinematics object),
since Step 4's internal BCFW line has spinors that don't belong to the
external kinematic point, and should dispatch on helicity content: exactly 2
negative helicities -> MHV formula, exactly 2 positive -> anti-MHV formula
(by parity), anything else -> identically zero (Dixon, eq. (38)-(39) and
their parity conjugate). This covers every n <= 5 sub-amplitude needed to
BCFW-factorize the project's 6-point NMHV Goal amplitude.
"""

from __future__ import annotations


def mhv_amplitude(*args, **kwargs):
    """Planned: the Parke-Taylor MHV amplitude. Not yet implemented."""
    raise NotImplementedError(
        "Step 3 (Parke-Taylor formula) is not yet implemented; see this "
        "module's docstring for the planned approach and README.md for "
        "project status."
    )


def anti_mhv_amplitude(*args, **kwargs):
    """Planned: the anti-MHV (parity-conjugate) amplitude. Not yet implemented."""
    raise NotImplementedError(
        "Step 3 (Parke-Taylor formula) is not yet implemented; see this "
        "module's docstring for the planned approach and README.md for "
        "project status."
    )


def closed_form_amplitude(*args, **kwargs):
    """Planned: dispatch to mhv_amplitude / anti_mhv_amplitude / zero based on
    helicity content, for use by Step 4 (BCFW). Not yet implemented.
    """
    raise NotImplementedError(
        "Step 3 (Parke-Taylor formula) is not yet implemented; see this "
        "module's docstring for the planned approach and README.md for "
        "project status."
    )
