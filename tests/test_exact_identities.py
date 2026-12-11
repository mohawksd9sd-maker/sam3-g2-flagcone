"""Independent, fast checks of exact statements used in the notes (docs/01, 04, 07).
Author: Shawn Dykes. License: MIT."""
import os, sys
import numpy as np
import sympy as sp

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "code", "flag_tip_mode"))
import flag145 as F

LAM = (-7 + sp.sqrt(129)) / 2


def test_main_rate_is_root_of_indicial_quadratic():
    # (lambda+3)(lambda+4) = mu with mu = 32 = function-Laplacian eigenvalue of (2,2), (4/3)(k^2+kl+l^2+3k+3l)
    assert sp.simplify((LAM + 3) * (LAM + 4) - 32) == 0
    assert sp.Rational(4, 3) * (4 + 4 + 4 + 6 + 6) == 32
    assert abs(float(LAM) - 2.178908) < 1e-6


def test_multiples_of_main_rate_are_never_integers():
    assert not sp.sqrt(129).is_rational
    for k in range(1, 60):
        assert not (k * LAM).is_integer


def _pair_parts(om):
    E = F.E; parts = []
    for i in range(3):
        v = np.zeros_like(om); j = E.idx[2][(2 * i, 2 * i + 1)]; v[j] = om[j]; parts.append(v)
    return parts


def test_homogeneous_flag_identities_used_in_the_00_closure_proof():
    J, om, re, im = F.nk_structure(1)
    E, d = F.E, F.G.d0
    parts = _pair_parts(om)
    assert np.abs(sum(parts) - om).max() < 1e-13                     # omega = omega_1 + omega_2 + omega_3
    d_parts = [d[2] @ w for w in parts]
    for x in d_parts:                                                  # d omega_i is the same 3-form for each i
        assert np.abs(x - d_parts[0]).max() < 1e-12
    assert np.abs(d[2] @ om - 3 * d_parts[0]).max() < 1e-12 and np.abs(d_parts[0]).max() > 0.1
    for w in parts:                                                    # omega_i ^ Re Omega = 0
        assert np.abs(E.wedge_form(w, 2, 3) @ re).max() < 1e-12
    for a in range(3):
        for b in range(a + 1, 3):                                      # d(omega_i ^ omega_j) = 0
            assert np.abs(d[4] @ (E.wedge_form(parts[a], 2, 2) @ parts[b])).max() < 1e-12


def test_traceless_hermitian_square_identity():
    # |(H^2)_0|^2 = |H|^4 / 6 for every traceless Hermitian 3x3 H (doc 04: the quadratic obstruction has constant norm on spheres)
    rng = np.random.default_rng(0)
    for _ in range(200):
        A = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)); H = A + A.conj().T; H -= np.trace(H) / 3 * np.eye(3)
        H2 = H @ H; H20 = H2 - np.trace(H2) / 3 * np.eye(3)
        n = lambda X: np.trace(X @ X.conj().T).real
        assert abs(n(H20) - n(H) ** 2 / 6) < 1e-9 * max(1, n(H) ** 2)


def test_no_integer_solutions_16n2_plus_9_eq_129m2_small_range_and_mod3():
    # doc 09 Lemma: proof is mod 3; brute-force sanity check on a range
    for n in range(0, 3000):
        v = 16 * n * n + 9
        if v % 129 == 0:
            m2 = v // 129
            assert int(round(m2 ** 0.5)) ** 2 != m2
    assert all((a * a + 1) % 3 != 0 for a in range(3))


def test_k_lambda1_is_never_a_closed_form_indicial_root():
    # doc 09 §3: (lambda+3)(lambda+4) = C_j = 4j^2+8j has root k*lambda1 only for k = 1, j = 2
    for k in range(1, 12):
        lam = k * LAM
        val = sp.expand((lam + 3) * (lam + 4))
        for j in range(0, 60):
            hit = sp.simplify(val - (4 * j * j + 8 * j)) == 0
            assert hit == (k == 1 and j == 2)
