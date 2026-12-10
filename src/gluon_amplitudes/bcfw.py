"""Step 4: BCFW on-shell recursion.

Not yet implemented -- out of scope for the current MVP (see README.md,
"Status"). This module fixes the planned interface and approach so that it
can eventually be cross-checked against Step 2 (feynman.BerendsGiele) for the
project's Goal amplitude.

Reference: references/references.jsonl id "britto-cachazo-feng-2005-bcfw".

Planned approach: the `[1,n>` shift between the first and last leg of a color
ordering (cyclically adjacent, which keeps the channel bookkeeping simple),
requiring leg 0 to have negative helicity and leg n-1 positive:

    lambda~_0(z)    = lambda~_0 + z * lambda~_{n-1}
    lambda_{n-1}(z) = lambda_{n-1} - z * lambda_0

Both shifted legs stay massless for all z (each shift only touches one spinor
of its leg, so the momentum bispinor stays rank-1), and the shift direction
R = |0> (as a bispinor) |n-1] is itself null (R^2 = 0), which is what makes
P_I(z)^2 -- the propagator invariant for any channel I containing leg 0 but
not leg n-1 (or vice versa) -- *linear* in z, with a single root z_I. At that
root, decompose the (now-null) internal momentum into spinors and recurse:

    A(0,...,n-1) = sum_I A_L(hat 0, ..., -P_I_hat) * (1/P_I^2) * A_R(P_I_hat, ..., hat n-1)

summed over the helicity of the internal line and over which contiguous block
of the remaining legs sits on each side of the propagator. Since every
sub-amplitude needed to reach the project's Goal (n <= 6) is itself n <= 5,
each A_L / A_R above should be evaluable via
parke_taylor.closed_form_amplitude instead of needing a second level of
recursion -- see that module (also not yet implemented; Step 3 should be
picked up before Step 4 for exactly this reason).
"""

from __future__ import annotations


def bcfw_amplitude(*args, **kwargs):
    """Planned: BCFW-recurse the color-ordered amplitude for legs 0..n-1
    using the `[1,n>` shift described in this module's docstring. Not yet
    implemented.
    """
    raise NotImplementedError(
        "Step 4 (BCFW) is not yet implemented; see this module's docstring "
        "for the planned approach and README.md for project status."
    )
