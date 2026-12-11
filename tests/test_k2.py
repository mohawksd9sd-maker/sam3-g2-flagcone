import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "checks"))
import sympy as sp
import kcheck as K

def test_Qk_formula():
    for k in range(2, 9):
        mu, Q, S, N = K.Qk(k)
        assert S == 89 * k * k - 49 * k + 24
        assert sp.discriminant(Q.as_expr(), K.x) == 129 * (7 * k * (k - 1)) ** 2

def test_k2_small_sectors_and_control(tmp_path):
    r = K.run(2, jmax=2, control=True, save=False)
    assert r["N_k"] == 13560
    assert r["control_k1"]["detects_known_mode"]
    assert r["all_pass"]
