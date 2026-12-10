"""Step 2: color-ordered Feynman rules and the Berends-Giele recursion.

This is the project's independent "baseline" computation that Step 3
(Parke-Taylor, not yet implemented -- see parke_taylor.py) and Step 4 (BCFW,
not yet implemented -- see bcfw.py) are meant to be checked against once they
exist. Vertex Feynman rules and
the current recursion are taken verbatim (same normalization, including the
overall factors of i and 1/sqrt(2)) from
references/references.jsonl id "dixon-1996-efficient-amplitudes", eqs. (52)-(54):

    J^mu(1,...,n) = (-i / P_{1,n}^2) *
        [ sum_{i=1}^{n-1} V3^{mu nu rho}(P_{1,i}, P_{i+1,n}) J_nu(1,...,i) J_rho(i+1,...,n)
        + sum_{i=1}^{n-2} sum_{j=i+1}^{n-1} V4^{mu nu rho sigma}
              J_nu(1,...,i) J_rho(i+1,...,j) J_sigma(j+1,...,n) ]

    V3^{mu nu rho}(P,Q) = (i/sqrt(2)) ( g^{nu rho}(P-Q)^mu + 2 g^{rho mu} Q^nu - 2 g^{mu nu} P^rho )
    V4^{mu nu rho sigma} = (i/2) ( 2 g^{mu rho} g^{nu sigma} - g^{mu nu} g^{rho sigma} - g^{mu sigma} g^{nu rho} )

with J^mu(i) = eps_i^mu (the external polarization vector) as the base case.
The amplitude is obtained by amputating the last propagator (Dixon, the
paragraph above eq. (63)): with legs 0..n-1 (0-indexed) and the current built
from legs 0..n-2,

    A(0,...,n-1) = eps_{n-1} . [bracket content of J(0,...,n-2), without its own
                                  -i/P^2 prefactor]

which is finite as the external momenta are taken on-shell (no "0/0" division
ever occurs, because that P^2 -> 0 limit is taken analytically here instead of
numerically -- see current_numerator vs. current below).
"""

from __future__ import annotations

from dataclasses import dataclass

import sympy as sp

from . import spinors as S

I = sp.I
SQRT2 = sp.sqrt(2)


def _zero4() -> sp.Matrix:
    return sp.Matrix([0, 0, 0, 0])


@dataclass
class BerendsGiele:
    """Color-ordered Feynman-diagram (Berends-Giele) amplitude builder for a
    fixed color ordering 0, 1, ..., n-1 and a fixed helicity assignment.
    """

    kinematics: S.Kinematics
    helicities: dict  # {leg_index: '+' or '-'}
    reference: dict  # {leg_index: reference_leg_index}, ref != leg

    def __post_init__(self):
        self._momenta = S.momenta(self.kinematics)
        self._current_cache: dict[tuple[int, ...], sp.Matrix] = {}

    def momentum_sum(self, indices: tuple[int, ...]) -> sp.Matrix:
        total = _zero4()
        for i in indices:
            total += self._momenta[i]
        return total

    def _base_current(self, i: int) -> sp.Matrix:
        q = self.reference[i]
        k_ = self.kinematics
        return S.polarization_vector(
            self.helicities[i], k_.lam[i], k_.lamt[i], k_.lam[q], k_.lamt[q]
        )

    def current(self, indices: tuple[int, ...]) -> sp.Matrix:
        if indices in self._current_cache:
            return self._current_cache[indices]
        if len(indices) == 1:
            result = self._base_current(indices[0])
        else:
            num = self.current_numerator(indices)
            p = self.momentum_sum(indices)
            p_sq = S.dot(p, p)
            result = ((-I / p_sq) * num).applyfunc(sp.expand)
        self._current_cache[indices] = result
        return result

    @staticmethod
    def _v3_contracted(p: sp.Matrix, q: sp.Matrix, jl: sp.Matrix, jr: sp.Matrix) -> sp.Matrix:
        jl_dot_jr = S.dot(jl, jr)
        q_dot_jl = S.dot(q, jl)
        p_dot_jr = S.dot(p, jr)
        return (I / SQRT2) * (jl_dot_jr * (p - q) + 2 * q_dot_jl * jr - 2 * p_dot_jr * jl)

    @staticmethod
    def _v4_contracted(jl: sp.Matrix, jm: sp.Matrix, jr: sp.Matrix) -> sp.Matrix:
        jl_dot_jr = S.dot(jl, jr)
        jm_dot_jr = S.dot(jm, jr)
        jl_dot_jm = S.dot(jl, jm)
        return (I / 2) * (2 * jm * jl_dot_jr - jl * jm_dot_jr - jr * jl_dot_jm)

    def current_numerator(self, indices: tuple[int, ...]) -> sp.Matrix:
        n = len(indices)
        total = _zero4()
        for i in range(1, n):
            left, right = indices[:i], indices[i:]
            p = self.momentum_sum(left)
            q = self.momentum_sum(right)
            total += self._v3_contracted(p, q, self.current(left), self.current(right))
        for i in range(1, n - 1):
            for j in range(i + 1, n):
                left, mid, right = indices[:i], indices[i:j], indices[j:]
                total += self._v4_contracted(self.current(left), self.current(mid), self.current(right))
        return total.applyfunc(sp.expand)

    def amplitude(self) -> sp.Expr:
        n = self.kinematics.n
        last = n - 1
        all_but_last = tuple(range(n - 1))
        num = self.current_numerator(all_but_last)
        eps_last = self._base_current(last)
        return sp.nsimplify(sp.simplify(S.dot(eps_last, num)))
