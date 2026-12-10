import sympy as sp

from gluon_amplitudes import spinors as S
from gluon_amplitudes.feynman import BerendsGiele


def _default_refs(n: int) -> dict:
    return {i: (i + 1) % n for i in range(n)}


def test_berends_giele_is_independent_of_reference_momentum_choice():
    k = S.generate_kinematics(5, seed=12)
    helicities = {0: "-", 1: "+", 2: "-", 3: "+", 4: "+"}

    refs_a = _default_refs(5)
    refs_b = {0: 2, 1: 3, 2: 4, 3: 0, 4: 1}

    amp_a = BerendsGiele(k, helicities, refs_a).amplitude()
    amp_b = BerendsGiele(k, helicities, refs_b).amplitude()
    assert sp.simplify(amp_a - amp_b) == 0


def test_berends_giele_reflection_identity_at_5_points():
    # A(1,...,n) = (-1)^n A(n,...,1); n = 5 is odd so this is an overall minus sign.
    k = S.generate_kinematics(5, seed=13)
    helicities = {0: "-", 1: "+", 2: "-", 3: "+", 4: "+"}

    forward = BerendsGiele(k, helicities, _default_refs(5)).amplitude()

    k_rev = S.Kinematics(n=5, lam=list(reversed(k.lam)), lamt=list(reversed(k.lamt)))
    helicities_rev = {i: helicities[4 - i] for i in range(5)}
    refs_rev = {i: (i + 1) % 5 for i in range(5)}
    backward = BerendsGiele(k_rev, helicities_rev, refs_rev).amplitude()

    assert sp.simplify(forward + backward) == 0
