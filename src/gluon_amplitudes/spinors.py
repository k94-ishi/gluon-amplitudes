"""Step 1: kinematics -- exact (Gaussian-)rational on-shell momenta, spinor
products, and four-vectors built from them.

The whole point of this module is to avoid ever taking a square root. Real
momenta related to their spinors by k^+ = k^0+k^3 etc. (see e.g. Dixon,
references/references.jsonl id "dixon-1996-efficient-amplitudes", eq. 13-15)
necessarily involve sqrt(k^+), sqrt(k^-); instead we go the other direction:
pick lambda_i, lambda~_i directly as independent rational (or Gaussian
rational, i.e. a+b*i with a, b in Q) 2-spinors, and derive the momentum
four-vector from them. That map is purely polynomial (no square roots), so
every spinor product, every momentum component, and (as shown in feynman.py)
every amplitude built from them stays in the field Q(i) of Gaussian rationals.

Conventions: docs/conventions.md. In particular, lambda and lambda~ are
treated as independent (this is the standard "complex kinematics" trick for
validating spinor-helicity identities symbolically).
"""

from __future__ import annotations

import random
from dataclasses import dataclass

import sympy as sp

I = sp.I

SIGMA0 = sp.eye(2)
SIGMA1 = sp.Matrix([[0, 1], [1, 0]])
SIGMA2 = sp.Matrix([[0, -I], [I, 0]])
SIGMA3 = sp.Matrix([[1, 0], [0, -1]])
SIGMA = (SIGMA0, SIGMA1, SIGMA2, SIGMA3)

Spinor = sp.Matrix  # 2x1


def angle(lam_i: Spinor, lam_j: Spinor) -> sp.Expr:
    """<i j> = lam_i^1 lam_j^2 - lam_i^2 lam_j^1."""
    return lam_i[0] * lam_j[1] - lam_i[1] * lam_j[0]


def square(lamt_i: Spinor, lamt_j: Spinor) -> sp.Expr:
    """[i j] = lamt_i^1 lamt_j^2 - lamt_i^2 lamt_j^1."""
    return lamt_i[0] * lamt_j[1] - lamt_i[1] * lamt_j[0]


def bispinor(lam: Spinor, lamt: Spinor) -> sp.Matrix:
    """p_{a adot} = lambda_a lambda~_adot, as a 2x2 matrix."""
    return lam * lamt.T


def vector_from_bispinor(m: sp.Matrix) -> sp.Matrix:
    """Invert p_{a adot} = p^0 SIGMA0 + p^1 SIGMA1 + p^2 SIGMA2 + p^3 SIGMA3
    for p^mu, returned as a 4x1 sympy Matrix. Purely linear (no square roots).
    """
    p0 = (m[0, 0] + m[1, 1]) / 2
    p3 = (m[0, 0] - m[1, 1]) / 2
    p1 = (m[0, 1] + m[1, 0]) / 2
    p2 = (m[1, 0] - m[0, 1]) / (2 * I)
    return sp.Matrix([p0, p1, p2, p3])


def momentum_vector(lam: Spinor, lamt: Spinor) -> sp.Matrix:
    """p^mu for the massless momentum with spinors (lam, lamt)."""
    return vector_from_bispinor(bispinor(lam, lamt))


def mixed_vector(lam_a: Spinor, lamt_b: Spinor) -> sp.Matrix:
    """The "<a| gamma^mu |b]" four-vector (mixed, not generally symmetric in
    a <-> b). Normalized so that mixed_vector(lam_i, lamt_i) = 2 * k_i^mu
    (matching the standard Dirac-trace identity <i|gamma^mu|i] = 2 k_i^mu,
    e.g. references/references.jsonl id "dixon-1996-efficient-amplitudes" eq.
    19). Used to build polarization vectors without ever invoking explicit
    4x4 gamma matrices (see docs/conventions.md).
    """
    return 2 * vector_from_bispinor(bispinor(lam_a, lamt_b))


def dot(p: sp.Matrix, q: sp.Matrix) -> sp.Expr:
    """p . q with metric diag(+1,-1,-1,-1)."""
    return p[0] * q[0] - p[1] * q[1] - p[2] * q[2] - p[3] * q[3]


def polarization_vector(
    helicity: str,
    lam_k: Spinor,
    lamt_k: Spinor,
    lam_q: Spinor,
    lamt_q: Spinor,
) -> sp.Matrix:
    """eps^+_mu(k,q) = <q|gamma_mu|k] / (sqrt(2) <qk>)
    eps^-_mu(k,q) = <k|gamma_mu|q] / (sqrt(2) [kq])

    `q` (lam_q, lamt_q) is the reference momentum: any massless momentum with
    q != k. Physical (gauge-invariant) amplitudes must not depend on this
    choice; see tests/test_feynman.py.
    """
    sqrt2 = sp.sqrt(2)
    if helicity == "+":
        denom = angle(lam_q, lam_k)
        return mixed_vector(lam_q, lamt_k) / (sqrt2 * denom)
    if helicity == "-":
        denom = square(lamt_k, lamt_q)
        return mixed_vector(lam_k, lamt_q) / (sqrt2 * denom)
    raise ValueError("helicity must be '+' or '-'")


@dataclass
class Kinematics:
    n: int
    lam: list  # lam[i] for particle i+1 (0-indexed list of length n)
    lamt: list


def _rand_rational(rng: random.Random, lo=-4, hi=4, denom_choices=(1, 1, 1, 2, 3)):
    num = 0
    while num == 0:
        num = rng.randint(lo, hi)
    den = rng.choice(denom_choices)
    return sp.Rational(num, den)


def _rand_gaussian_rational(rng: random.Random):
    return _rand_rational(rng) + I * _rand_rational(rng)


def _rand_spinor(rng: random.Random) -> Spinor:
    return sp.Matrix([_rand_gaussian_rational(rng), _rand_gaussian_rational(rng)])


def generate_kinematics(n: int, seed: int = 0, max_tries: int = 200) -> Kinematics:
    """Generate n outgoing, massless, momentum-conserving four-momenta with
    exact Gaussian-rational spinor components.

    Method: draw lambda_i, lambda~_i freely at random for the first n-2
    particles; fix lambda for the last two particles to the standard basis
    (1,0) and (0,1); solve the (linear!) momentum-conservation constraint for
    lambda~ of the last two particles. Retries with a new random seed if any
    two-particle angle/square bracket needed for a generic kinematic point
    vanishes.
    """
    for attempt in range(max_tries):
        rng = random.Random(f"{seed}-{attempt}")
        lams = [_rand_spinor(rng) for _ in range(n - 2)]
        lamts = [_rand_spinor(rng) for _ in range(n - 2)]

        s = sp.zeros(2, 2)
        for lam, lamt in zip(lams, lamts):
            s += bispinor(lam, lamt)
        m = -s

        lam_nm2 = sp.Matrix([1, 0])
        lam_nm1 = sp.Matrix([0, 1])
        lamt_nm2 = m.row(0).T
        lamt_nm1 = m.row(1).T

        all_lam = lams + [lam_nm2, lam_nm1]
        all_lamt = lamts + [lamt_nm2, lamt_nm1]

        generic = True
        for i in range(n):
            for j in range(i + 1, n):
                if angle(all_lam[i], all_lam[j]) == 0 or square(all_lamt[i], all_lamt[j]) == 0:
                    generic = False
                    break
            if not generic:
                break
        if generic:
            return Kinematics(n=n, lam=all_lam, lamt=all_lamt)

    raise RuntimeError(f"could not find generic kinematics for n={n} within {max_tries} tries")


def momenta(k: Kinematics) -> list[sp.Matrix]:
    return [momentum_vector(k.lam[i], k.lamt[i]) for i in range(k.n)]


def mandelstam(k: Kinematics, i: int, j: int) -> sp.Expr:
    """s_ij = (p_i + p_j)^2 = -<i j> [j i] (0-indexed i, j).

    The sign here is fixed by, and tested against, the explicit four-vector
    dot product in tests/test_spinors.py -- do not "correct" it to the more
    commonly quoted +<ij>[ji] without re-deriving it from the mixed_vector /
    momentum_vector dictionary actually used in this module, which fixes an
    overall relative sign against some textbook conventions.
    """
    return -angle(k.lam[i], k.lam[j]) * square(k.lamt[j], k.lamt[i])
