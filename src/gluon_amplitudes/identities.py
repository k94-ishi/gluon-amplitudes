"""Step 5: consistency-check suite.

Not yet implemented -- out of scope for the current MVP (see README.md,
"Status"). Planned checks:

- Little-group scaling: A_n(...,i^h,...) must scale as t^(-2h) under
  lambda_i -> t*lambda_i, lambda~_i -> lambda~_i/t (which leaves the momentum
  p_i fixed).
- The U(1) photon-decoupling identity (Dixon, eq. 8 /
  references/references.jsonl id "dixon-1996-efficient-amplitudes"):
  sum over cyclic-preserving relabelings of the color trace structure of the
  partial amplitudes vanishes.
- Soft and collinear limits.
- Kleiss-Kuijf relations.

Both of the first two would exercise the already-implemented Step 2
(feynman.BerendsGiele) on configurations it was not specifically tuned for,
and are the natural first checks to implement once this module is picked up.
"""

from __future__ import annotations


def little_group_scaling_holds(*args, **kwargs):
    """Planned: check that an amplitude scales correctly under the
    little-group rescaling of one leg's spinors. Not yet implemented.
    """
    raise NotImplementedError(
        "Step 5 (consistency checks) is not yet implemented; see this "
        "module's docstring for the planned checks and README.md for "
        "project status."
    )


def u1_decoupling_sum(*args, **kwargs):
    """Planned: the photon-decoupling / dual Ward identity sum (Dixon eq. 8),
    which should be exactly zero. Not yet implemented.
    """
    raise NotImplementedError(
        "Step 5 (consistency checks) is not yet implemented; see this "
        "module's docstring for the planned checks and README.md for "
        "project status."
    )
