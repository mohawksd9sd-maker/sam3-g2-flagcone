"""Note 170 tests (originator: Shawn Dykes): symbolic branch formulas for all j, the mod-3 lemma,
non-resonance of mu_k against the proven branches for all k>=2, and agreement with the stored numerics."""
import json, os
import sympy as sp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
j, nu, c = sp.symbols("j nu c", positive=True)
lam = sp.Symbol("lambda")
s129 = sp.sqrt(129)

def test_casimir_plus_4_is_square():
    C = 4 * j**2 + 8 * j
    assert sp.expand(C + 4 - (2 * j + 2) ** 2) == 0
    assert sp.expand(4 * C + 25 - (16 * (j + 1) ** 2 + 9)) == 0

def test_f_branch_and_typeC_give_same_pair():
    for eq in ((lam + 2) * (lam + 7) - c, lam * (lam + 5) - c):
        ds = [sp.expand((r + 3) * (r + 4)) - c - 7 for r in sp.solve(eq, lam)]
        assert len(ds) == 2
        assert all(sp.simplify(sp.expand(d ** 2) - (4 * c + 25)) == 0 for d in ds)
        assert sp.simplify(ds[0] + ds[1]) == 0

def test_typeB_shift_is_two():
    for r in sp.solve((lam + 2) * (lam + 5) - nu, lam):
        assert sp.simplify(sp.expand((r + 3) * (r + 4)) - nu - 2) == 0

def test_mod3_lemma():
    # 16 n^2 + 9 = 129 m^2 has no integer solution: n = 3n', m = 3m' forces 129 m'^2 = 16 n'^2 + 1, impossible mod 3
    for n in range(0, 3): assert (16 * n * n + 9) % 3 != 0 or n % 3 == 0
    for n in range(0, 3): assert (16 * n * n + 1) % 3 != 0
    for n in range(0, 3000):
        q, r = divmod(16 * n * n + 9, 129)
        assert r != 0 or sp.integer_nthroot(q, 2)[1] is False

def test_mu_k_avoids_proven_branches():
    lam1 = (-7 + s129) / 2
    for k in range(2, 40):
        mu = sp.expand((k * lam1 + 3) * (k * lam1 + 4))
        a, b = mu.as_independent(s129)
        assert sp.simplify(b / s129) == -sp.Rational(7 * k * (k - 1), 2) != 0   # irrational: never c, never c+6, never rational
        m = 7 * k * (k - 1) // 2
        # f-branch c+7 +- sqrt(16(j+1)^2+9) would need 16(j+1)^2+9 = 129 m^2
        n2, r = divmod(129 * m * m - 9, 16)
        assert r != 0 or sp.integer_nthroot(n2, 2)[1] is False

def test_numerics_match_universal_formulas():
    res = json.load(open(os.path.join(ROOT, "results", "closed170.json")))
    checked = [k for k, v in res.items() if "ok" in v]
    assert len(checked) >= 26
    assert all(res[k]["ok"] for k in checked)
    for jj in range(1, 13): assert res[f"({jj},{jj})"]["ok"]
