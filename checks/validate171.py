"""Note 171 cross-validation: realise the normal-ordered operators of identity171 in explicit SU(3) sectors
(d_i -> A |-> -A rho_V(m_i) on Hom_T(V, W)) and compare with the independent doc-145 spectra / closed forms.
Also: non-trivial controls (the identities are not vacuous). Originator: Shawn Dykes."""
import sys, os, json, math
import numpy as np, sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import identity171 as T
import kcheck as K
F, SA = K.F, K.SA

def homT(V, k):
    dW = T.DIM[k]; dV = V["dim"]
    rows = []
    for a in range(2):
        RW = np.array(T.rho[k][a].evalf(), dtype=complex) if k else np.zeros((1, 1))
        RV = V["h"][a]
        rows.append(np.kron(RW, np.eye(dV)) - np.kron(np.eye(dW), RV.T))   # vec_row(A): RW A - A RV
    N = SA.null(np.vstack(rows))
    return [N[:, i].reshape(dW, dV) for i in range(N.shape[1])]

def realise(O, V, bs, bt):
    """matrix of operator O : Hom_T(V,W_src) -> Hom_T(V,W_tgt) in orthonormal bases bs, bt (lists of matrices)"""
    Mx = np.zeros((len(bt), len(bs)), complex)
    rhoV = V["m"]
    for jcol, A in enumerate(bs):
        out = 0
        for w, C in O.items():
            assert all(l[0] == 'm' for l in w)
            B = A.copy()
            for l in reversed(w): B = -B @ rhoV[l[1]]
            out = out + np.array(C.evalf(), dtype=complex) @ B
        for irow, Bt in enumerate(bt): Mx[irow, jcol] = np.vdot(Bt, out)
    return Mx

def sector(p, q):
    V, lab, cas = F.irrep(p, q)
    b0, b1 = homT(V, 0), homT(V, 1)
    D0 = realise(T.normal(T.d0, 0), V, b0, b1) if b0 else np.zeros((len(b1), 0))
    S = T.normal(T.comp(T.const(T.J * T.ALPHA), T.d1), 1)
    hodge = T.normal(T.lin((1, T.comp(T.d1s, T.d1)), (1, T.comp(T.d0, T.d0s))), 1)
    Hm = realise(hodge, V, b1, b1); Sm = realise(S, V, b1, b1)
    Kc = SA.null(D0.conj().T) if D0.shape[1] else np.eye(len(b1))
    co1 = np.linalg.eigvalsh((Kc.conj().T @ Hm @ Kc + (Kc.conj().T @ Hm @ Kc).conj().T) / 2)
    c = F.cas_formula(p, q)
    pred = sorted([c + 4] * len(b0) + [c + 2 - math.sqrt(c + 4), c + 2 + math.sqrt(c + 4)] * ((len(b1) - 2 * len(b0)) // 2))
    return dict(p=p, q=q, c=c, n0=len(b0), n1=len(b1), cas_check=float(abs(cas - c)), co1=[round(x, 9) for x in co1],
                match=bool(len(co1) == len(pred) and np.allclose(sorted(co1), pred, atol=1e-8)),
                hodge_plus_S_minus_c=float(np.abs(Hm + Sm - c * np.eye(len(b1))).max()))

if __name__ == "__main__":
    out = {"sectors": [sector(p, q) for (p, q) in [(1, 1), (2, 2), (3, 3), (0, 3), (3, 0), (1, 4)]]}
    z = lambda O, k: T.normal(O, k) == {}
    out["controls"] = dict(hodge_ne_cas=not z(T.lin((1, T.comp(T.d1s, T.d1)), (1, T.comp(T.d0, T.d0s)), (-1, T.cas(1))), 1),
                           S_ne_0=not z(T.comp(T.const(T.J * T.ALPHA), T.d1), 1),
                           Sminus_sq_ne_cas_plus_4=not z(T.lin((1, T.comp(T.lin((1, T.comp(T.const(T.J * T.ALPHA), T.d1)), (2, T.const(sp.eye(6)))),
                                                                              T.lin((1, T.comp(T.const(T.J * T.ALPHA), T.d1)), (2, T.const(sp.eye(6)))))),
                                                             (-1, T.cas(1)), (-4, T.const(sp.eye(6)))), 1))
    for s_ in out["sectors"]: print(s_["p"], s_["q"], "c", s_["c"], "n0", s_["n0"], "n1", s_["n1"], "match", s_["match"], "|H+S-c|", s_["hodge_plus_S_minus_c"])
    print(out["controls"])
    json.dump(out, open(os.path.join(K.ROOT, "results", "validate171.json"), "w"), indent=1)
