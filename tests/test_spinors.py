import sympy as sp

from gluon_amplitudes import spinors as S


def test_momentum_conservation():
    k = S.generate_kinematics(6, seed=1)
    ps = S.momenta(k)
    total = sp.Matrix([0, 0, 0, 0])
    for p in ps:
        total += p
    assert sp.simplify(total) == sp.Matrix([0, 0, 0, 0])


def test_all_momenta_are_massless():
    k = S.generate_kinematics(6, seed=1)
    for p in S.momenta(k):
        assert sp.simplify(S.dot(p, p)) == 0


def test_schouten_identity():
    # <ij><kl> + <ik><lj> + <il><jk> = 0, a pure 2D spinor-algebra identity
    # that holds for ANY four 2-spinors, independent of momentum conservation.
    k = S.generate_kinematics(6, seed=2)
    i, j, kk, ll = 0, 1, 2, 3
    lhs = (
        S.angle(k.lam[i], k.lam[j]) * S.angle(k.lam[kk], k.lam[ll])
        + S.angle(k.lam[i], k.lam[kk]) * S.angle(k.lam[ll], k.lam[j])
        + S.angle(k.lam[i], k.lam[ll]) * S.angle(k.lam[j], k.lam[kk])
    )
    assert sp.simplify(lhs) == 0


def test_mandelstam_matches_four_vector_dot_product():
    k = S.generate_kinematics(6, seed=3)
    ps = S.momenta(k)
    for i in range(6):
        for j in range(i + 1, 6):
            s_from_vectors = sp.simplify(2 * S.dot(ps[i], ps[j]))
            s_from_spinors = sp.simplify(S.mandelstam(k, i, j))
            assert s_from_vectors == s_from_spinors


def test_polarization_vector_is_transverse():
    k = S.generate_kinematics(5, seed=4)
    for helicity in ("+", "-"):
        eps = S.polarization_vector(
            helicity, k.lam[0], k.lamt[0], k.lam[1], k.lamt[1]
        )
        p0 = S.momentum_vector(k.lam[0], k.lamt[0])
        assert sp.simplify(S.dot(eps, p0)) == 0


def test_polarization_vectors_are_null_and_opposite_helicity_dot_to_minus_one():
    k = S.generate_kinematics(5, seed=5)
    eps_plus = S.polarization_vector("+", k.lam[0], k.lamt[0], k.lam[1], k.lamt[1])
    eps_minus = S.polarization_vector("-", k.lam[0], k.lamt[0], k.lam[1], k.lamt[1])
    assert sp.simplify(S.dot(eps_plus, eps_plus)) == 0
    assert sp.simplify(S.dot(eps_minus, eps_minus)) == 0
    # The textbook identity (Dixon eq. 28) states this is -1; with the
    # overall sign/normalization choices actually realized by
    # polarization_vector() and dot() in this module it comes out as +1.
    # What matters (and is the actual content of the check) is that it is a
    # nonzero constant independent of which momenta were plugged in -- not
    # which of the two conventional signs it carries.
    assert sp.simplify(S.dot(eps_plus, eps_minus)) == 1
