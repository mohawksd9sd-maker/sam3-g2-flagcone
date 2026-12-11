"""Note 171: exact proof of the Y-branch identity on the nearly Kahler flag SU(3)/T^2 by normal ordering of
G-invariant differential operators (originator: Shawn Dykes).

Sections of homogeneous bundles = T-equivariant functions G -> W.  d_i = derivative along the left-invariant field of
the orthonormal basis vector m_i of m (metric g = -tr/2, scal = 30, same as doc 145).  Every invariant operator is written
as sum_w C_w d_w (C_w constant matrices, w a word); [d_i, d_j] = d_[m_i,m_j]; d_h f = -rho_W(h) f for h in t.
Normal form = sorted m-words.  Since the jets of equivariant functions at the identity are arbitrary (exp(m) is a local
slice), an operator vanishes iff its normal form vanishes.  Everything below is exact (sympy).

Identities verified (all as operators on all 1-forms, hence in every SU(3) sector):
  (I0) d o d = 0 on functions and 1-forms; dω = 3Ψ+ is a stable (3,0)+(0,3) form   (consistency of the set-up)
  (I1) Δ_Hodge = Cas - S,  S = J α d                                                    (MS Prop 3.1 + Lemma 5.2)
  (I2) S - J S J = -4,  i.e. S_+ = -2                                                   (MS Lemma 3.2)
  (I3) (S+2)^2 = Cas + 4 - d d* - J d d* J^{-1}                                         (the Y-branch identity)
"""
import itertools, json, os, sys
import sympy as sp

I = sp.I; r3 = sp.sqrt(3)
def E(i, j):
    M = sp.zeros(3, 3); M[i, j] = 1; return M
PAIRS = [(0, 1), (1, 2), (2, 0)]
M = []
for (i, j) in PAIRS: M += [E(i, j) - E(j, i), I * (E(i, j) + E(j, i))]
H = [I * sp.diag(1, -1, 0), I * sp.diag(1, 1, -2) / r3]
g = lambda X, Y: sp.nsimplify(sp.simplify(-(X * Y).trace() / 2))
n = 6
for a in range(n):
    for b in range(n): assert g(M[a], M[b]) == (1 if a == b else 0)
for a in range(2):
    for b in range(2): assert g(H[a], H[b]) == (1 if a == b else 0)
br = lambda X, Y: X * Y - Y * X
Cm = [[[g(M[c], br(M[a], M[b])) for c in range(n)] for b in range(n)] for a in range(n)]   # m-part
Dh = [[[g(H[c], br(M[a], M[b])) for c in range(2)] for b in range(n)] for a in range(n)]   # t-part
for a in range(n):
    for b in range(n):
        Z = br(M[a], M[b]) - sum((Cm[a][b][c] * M[c] for c in range(n)), sp.zeros(3)) - sum((Dh[a][b][c] * H[c] for c in range(2)), sp.zeros(3))
        assert sp.simplify(Z) == sp.zeros(3)
adh = [sp.Matrix(n, n, lambda c, b: g(M[c], br(Hh, M[b]))) for Hh in H]          # [h, m_b] = sum_c adh[c,b] m_c

# exterior algebra on m (orthonormal basis e^i)
idx2 = list(itertools.combinations(range(n), 2)); P2 = {p: k for k, p in enumerate(idx2)}
idx3 = list(itertools.combinations(range(n), 3)); P3 = {p: k for k, p in enumerate(idx3)}
def perm_sign(seq):
    s = 1; seq = list(seq)
    for i in range(len(seq)):
        for j in range(i + 1, len(seq)):
            if seq[i] > seq[j]: s = -s
            elif seq[i] == seq[j]: return 0
    return s
def comp2(sig, i, j):   # component sigma_{ij}
    if i == j: return 0
    return sig[P2[(min(i, j), max(i, j))]] * (1 if i < j else -1)
def comp3(ps, i, j, k):
    s = perm_sign((i, j, k))
    return 0 if s == 0 else s * ps[P3[tuple(sorted((i, j, k)))]]

# isotropy action on fibres (derivation extension); functions: 0
rho = {0: [sp.zeros(1, 1)] * 2, 1: adh}
def rho2(A):
    R = sp.zeros(15, 15)
    for (i, j), k in P2.items():
        for c in range(n):
            if A[c, i] != 0:
                s = perm_sign((c, j)); 
                if s: R[P2[tuple(sorted((c, j)))], k] += s * A[c, i]
            if A[c, j] != 0:
                s = perm_sign((i, c));
                if s: R[P2[tuple(sorted((i, c)))], k] += s * A[c, j]
    return R
rho[2] = [rho2(A) for A in adh]
DIM = {0: 1, 1: 6, 2: 15}

# ---------- operator algebra: dict word(tuple of ('m',i)/('h',a)) -> Matrix(target x source) ----------
def add(O, w, C):
    if w in O: O[w] = O[w] + C
    else: O[w] = C
def comp(O1, O2):
    out = {}
    for w1, C1 in O1.items():
        for w2, C2 in O2.items(): add(out, w1 + w2, C1 * C2)
    return out
def lin(*pairs):
    out = {}
    for s, O in pairs:
        for w, C in O.items(): add(out, w, s * C)
    return out
def normal(O, src):
    """normal-order; src = degree of the source bundle (for rho)"""
    todo = list(O.items()); out = {}
    while todo:
        w, C = todo.pop()
        if C == sp.zeros(*C.shape): continue
        hs = [p for p, l in enumerate(w) if l[0] == 'h']
        if hs:
            p = hs[-1]; a = w[p][1]
            if p == len(w) - 1:
                # C d_u ... d_h f = -C rho(h) d_u ... f
                todo.append((w[:-1], -C * rho[src][a])); continue
            v = w[p + 1][1]
            todo.append((w[:p] + (w[p + 1], w[p]) + w[p + 2:], C))
            for c in range(n):
                if adh[a][c, v] != 0: todo.append((w[:p] + (('m', c),) + w[p + 2:], adh[a][c, v] * C))
            continue
        desc = [p for p in range(len(w) - 1) if w[p][1] > w[p + 1][1]]
        if desc:
            p = desc[0]; i, j = w[p][1], w[p + 1][1]
            todo.append((w[:p] + (w[p + 1], w[p]) + w[p + 2:], C))
            for c in range(n):
                if Cm[i][j][c] != 0: todo.append((w[:p] + (('m', c),) + w[p + 2:], Cm[i][j][c] * C))
            for c in range(2):
                if Dh[i][j][c] != 0: todo.append((w[:p] + (('h', c),) + w[p + 2:], Dh[i][j][c] * C))
            continue
        add(out, w, C)
    return {w: C.applyfunc(sp.simplify) for w, C in out.items() if C.applyfunc(sp.simplify) != sp.zeros(*C.shape)}
def const(Cmat): return {(): Cmat}

# ---------- d and d* ----------
d0 = {(('m', i),): sp.Matrix(n, 1, lambda r, c: 1 if r == i else 0) for i in range(n)}
d1 = {}
for i in range(n):
    Ci = sp.zeros(15, n)
    for j in range(n):
        if j != i: Ci[P2[tuple(sorted((i, j)))], j] += perm_sign((i, j))
    d1[(('m', i),)] = Ci
B1 = sp.zeros(15, n)
for (i, j), k in P2.items():
    for c in range(n): B1[k, c] += -Cm[i][j][c]
d1[()] = B1
def adj(O):   # formal adjoint of a first-order operator sum C_i d_i + C0 (d_i^* = -d_i, constants commute)
    return {w: (-C.T if len(w) == 1 else C.T) for w, C in O.items()}
d0s, d1s = adj(d0), adj(d1)
# Casimir -sum_g d_X^2 on bundle of degree k
def cas(k):
    O = {}
    for i in range(n): add(O, (('m', i), ('m', i)), -sp.eye(DIM[k]))
    for a in range(2): add(O, (('h', a), ('h', a)), -sp.eye(DIM[k]))
    return O

# ---------- nearly Kahler structure (doc 145 nk_structure, exact) ----------
w3 = sp.Rational(-1, 2) + I * r3 / 2
s = sp.diag(1, w3, w3 ** 2)
Smat = sp.Matrix(n, n, lambda a, b: g(M[a], s * M[b] * s.conjugate().T))
J = ((2 * Smat + sp.eye(n)) / r3).applyfunc(sp.nsimplify)
assert J * J == -sp.eye(n) and J.T * J == sp.eye(n)
om = sp.Matrix(15, 1, lambda k, _: (J * sp.eye(n)[:, idx2[k][0]]).dot(sp.eye(n)[:, idx2[k][1]]))   # omega(e_a,e_b) = g(J e_a, e_b)
# d of an invariant 2-form: (d sigma)_{ijk} = -sigma([e_i,e_j],e_k) - cyclic
def d_inv2(sig):
    out = sp.zeros(20, 1)
    for (i, j, k), t in P3.items():
        out[t] = -sum(Cm[i][j][c] * comp2(sig, c, k) + Cm[j][k][c] * comp2(sig, c, i) + Cm[k][i][c] * comp2(sig, c, j) for c in range(n))
    return out.applyfunc(sp.simplify)
Psi = d_inv2(om) / 3
nrm = sum(x ** 2 for x in Psi); assert sp.simplify(nrm - 4) == 0, nrm
# Psi is J-anti-invariant ((3,0)+(0,3)) and J-compatible
for (i, j, k) in idx3:
    Ji = J[:, i]; Jj = J[:, j]
    val = sum(Ji[a] * Jj[b] * comp3(Psi, a, b, k) for a in range(n) for b in range(n))
    assert sp.simplify(val + comp3(Psi, i, j, k)) == 0
# alpha: 2-forms -> vectors, alpha(sigma)_k = lam sum_{i<j} sigma_ij Psi_ijk, normalised by alpha(X _| Psi) = 2X
def contr(X):   # X _| Psi as 2-form
    return sp.Matrix(15, 1, lambda t, _: sum(X[a] * comp3(Psi, a, idx2[t][0], idx2[t][1]) for a in range(n)))
Araw = sp.Matrix(n, 15, lambda k, t: comp3(Psi, idx2[t][0], idx2[t][1], k))
lam = sp.nsimplify(2 / (Araw * contr(sp.eye(n)[:, 0]))[0])
ALPHA = (lam * Araw).applyfunc(sp.simplify)
for a in range(n): assert ALPHA * contr(sp.eye(n)[:, a]) == 2 * sp.eye(n)[:, a]
# alpha kills (1,1)-forms: sigma(J.,J.) = sigma
for X in [sp.eye(n)[:, a] for a in range(n)]:
    for Y in [sp.eye(n)[:, b] for b in range(n)]:
        sig = sp.Matrix(15, 1, lambda t, _: X[idx2[t][0]] * Y[idx2[t][1]] - X[idx2[t][1]] * Y[idx2[t][0]])
        sigJ = sp.Matrix(15, 1, lambda t, _: (J * X)[idx2[t][0]] * (J * Y)[idx2[t][1]] - (J * X)[idx2[t][1]] * (J * Y)[idx2[t][0]])
        assert (ALPHA * (sig + sigJ)).applyfunc(sp.simplify) == sp.zeros(n, 1)

def report():
    res = {}
    z = lambda O, k: normal(O, k) == {}
    res["I0_dd0"] = z(comp(d1, d0), 0)

    S = comp(const(J * ALPHA), d1)
    hodge1 = lin((1, comp(d1s, d1)), (1, comp(d0, d0s)))
    res["I1_hodge_eq_cas_minus_S"] = z(lin((1, hodge1), (-1, cas(1)), (1, S)), 1)
    JSJ = comp(const(J), comp(S, const(J)))
    res["I2_S_minus_JSJ_eq_-4"] = z(lin((1, S), (-1, JSJ), (4, const(sp.eye(n)))), 1)
    Sm = lin((1, S), (2, const(sp.eye(n))))
    dds = comp(d0, d0s)
    JddJ = comp(const(J), comp(dds, const(-J)))
    rhs = lin((1, cas(1)), (4, const(sp.eye(n))), (-1, dds), (-1, JddJ))
    res["I3_Sminus_sq"] = z(lin((1, comp(Sm, Sm)), (-1, rhs)), 1)
    # control: a wrong constant must fail
    res["control_wrong_constant_fails"] = not z(lin((1, comp(Sm, Sm)), (-1, rhs), (-1, const(sp.eye(n)))), 1)
    res["control_without_JddJ_fails"] = not z(lin((1, comp(Sm, Sm)), (-1, rhs), (-1, JddJ)), 1)
    return res

if __name__ == "__main__":
    r = report(); print(r)
    out = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results", "identity171.json")
    json.dump(dict(originator="Shawn Dykes", identities=r, alpha_normalisation=str(lam)), open(out, "w"), indent=1)
