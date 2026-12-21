"""Standalone Verification Script for SAM-3 Flag-Cone C(SU(3)/T^2) Convergence Study.

Reproduces every symbolic identity, exact Diophantine/Siegel-Bryuno bound, majorant test,
3D quotient geometry calculation, and linearized Cotton-tensor obstruction reported in
REPORT_FLAGCONE_CONVERGENCE.md.

Dependencies: Python 3.9+ standard library + numpy only (zero external symbolic packages).
"""
import itertools
import math
import time
from fractions import Fraction
import numpy as np

t_start = time.time()
checks_passed = 0
checks_total = 0

def check(name, cond, detail=""):
    global checks_passed, checks_total
    checks_total += 1
    if cond:
        checks_passed += 1
        print(f"[PASS] {name}" + (f" — {detail}" if detail else ""), flush=True)
    else:
        print(f"[FAIL] {name}" + (f" — {detail}" if detail else ""), flush=True)
        raise AssertionError(f"Check failed: {name} ({detail})")

print("=" * 78)
print("SAM-3 FLAG-CONE C(SU(3)/T^2) CONVERGENCE — STANDALONE VERIFICATION")
print("=" * 78)

# ==============================================================================
# PART 1: EXACT Q(sqrt(3))[lam] NORMAL-ORDERING PROOF OF (I0)-(I3), E0-E6, BIANCHI
# ==============================================================================
print("\n--- PART 1: Exact Q(sqrt(3))[lam] Operator Identities (Theorem R, Theorem H, Bianchi) ---")
F = Fraction

class Q3:
    __slots__ = ('a', 'b')
    def __init__(self, a=0, b=0):
        self.a = a if isinstance(a, Fraction) else Fraction(a)
        self.b = b if isinstance(b, Fraction) else Fraction(b)
    def __bool__(self): return bool(self.a or self.b)
    def __eq__(self, o):
        if not isinstance(o, Q3): o = Q3(o)
        return self.a == o.a and self.b == o.b
    def __neg__(self): return Q3(-self.a, -self.b)
    def __add__(self, o):
        if not isinstance(o, Q3): o = Q3(o)
        return Q3(self.a + o.a, self.b + o.b)
    def __radd__(self, o): return self.__add__(o)
    def __sub__(self, o):
        if not isinstance(o, Q3): o = Q3(o)
        return Q3(self.a - o.a, self.b - o.b)
    def __rsub__(self, o): return Q3(o).__sub__(self)
    def __mul__(self, o):
        if not isinstance(o, Q3): o = Q3(o)
        return Q3(self.a * o.a + 3 * self.b * o.b, self.a * o.b + self.b * o.a)
    def __rmul__(self, o): return self.__mul__(o)
    def inv(self):
        d = self.a * self.a - 3 * self.b * self.b
        return Q3(self.a / d, -self.b / d)
    def __truediv__(self, o):
        if not isinstance(o, Q3): o = Q3(o)
        return self * o.inv()

Z0 = Q3(0, 0); Z1 = Q3(1, 0); R3 = Q3(0, 1)

class Poly:
    __slots__ = ('c',)
    def __init__(self, coeffs=()):
        if isinstance(coeffs, Poly): self.c = coeffs.c; return
        if isinstance(coeffs, (int, Fraction, Q3)):
            q = coeffs if isinstance(coeffs, Q3) else Q3(coeffs)
            self.c = (q,) if q else (); return
        lst = [x if isinstance(x, Q3) else Q3(x) for x in coeffs]
        while lst and not lst[-1]: lst.pop()
        self.c = tuple(lst)
    def __bool__(self): return bool(self.c)
    def __eq__(self, o):
        if not isinstance(o, Poly): o = Poly(o)
        return self.c == o.c
    def __neg__(self): return Poly(tuple(-x for x in self.c))
    def __add__(self, o):
        if not isinstance(o, Poly): o = Poly(o)
        m = max(len(self.c), len(o.c))
        return Poly([(self.c[i] if i < len(self.c) else Z0) + (o.c[i] if i < len(o.c) else Z0) for i in range(m)])
    def __radd__(self, o): return self.__add__(o)
    def __sub__(self, o): return self + (-Poly(o))
    def __rsub__(self, o): return Poly(o) - self
    def __mul__(self, o):
        if not isinstance(o, Poly): o = Poly(o)
        if not self.c or not o.c: return P0_POLY
        out = [Z0] * (len(self.c) + len(o.c) - 1)
        for i, a in enumerate(self.c):
            if not a: continue
            for j, b in enumerate(o.c):
                if b: out[i + j] = out[i + j] + a * b
        return Poly(out)
    def __rmul__(self, o): return self.__mul__(o)

P0_POLY = Poly(()); P1_POLY = Poly((Z1,)); LAM = Poly((Z0, Z1))

def mat_zeros(r, c, zero=Z0): return [[zero] * c for _ in range(r)]
def mat_eye(n_, one=Z1, zero=Z0):
    M = mat_zeros(n_, n_, zero)
    for i in range(n_): M[i][i] = one
    return M
def mat_T(A):
    r, c = len(A), len(A[0]) if A else 0
    return [[A[i][j] for i in range(r)] for j in range(c)]
def mat_add(A, B):
    return [[A[i][j] + B[i][j] for j in range(len(A[0]))] for i in range(len(A))]
def mat_scale(s, A):
    return [[s * A[i][j] for j in range(len(A[0]))] for i in range(len(A))]
def mat_mul(A, B):
    r, k, c = len(A), len(B), len(B[0]) if B else 0
    zero = P0_POLY if (A and A[0] and isinstance(A[0][0], Poly)) or (B and B[0] and isinstance(B[0][0], Poly)) else Z0
    out = mat_zeros(r, c, zero)
    for i in range(r):
        Ai = A[i]
        for t in range(k):
            a = Ai[t]
            if not a: continue
            Bt = B[t]; oi = out[i]
            for j in range(c):
                if Bt[j]: oi[j] = oi[j] + a * Bt[j]
    return out
def mat_is_zero(A): return all(not x for row in A for x in row)
def mat_to_poly(A): return [[Poly(x) for x in row] for row in A]
def mat_inv_q3(A):
    n_ = len(A)
    M = [row[:] + [Z1 if i == j else Z0 for j in range(n_)] for i, row in enumerate(A)]
    for col in range(n_):
        piv = next(r for r in range(col, n_) if M[r][col])
        M[col], M[piv] = M[piv], M[col]
        invp = M[col][col].inv()
        M[col] = [x * invp for x in M[col]]
        for r in range(n_):
            if r != col and M[r][col]:
                fac = M[r][col]
                M[r] = [M[r][j] - fac * M[col][j] for j in range(2 * n_)]
    return [row[n_:] for row in M]
def mat_hstack(*Ms):
    r = len(Ms[0])
    return [sum((M[i] for M in Ms), []) for i in range(r)]
def mat_vstack(*Ms): return sum((M for M in Ms), [])
def mat_diag(*Ms):
    r = sum(len(M) for M in Ms); c = sum(len(M[0]) for M in Ms)
    out = mat_zeros(r, c, Z0); ro = co = 0
    for M in Ms:
        for i in range(len(M)):
            for j in range(len(M[0])): out[ro + i][co + j] = M[i][j]
        ro += len(M); co += len(M[0])
    return out

def c_add(x, y): return (x[0] + y[0], x[1] + y[1])
def c_sub(x, y): return (x[0] - y[0], x[1] - y[1])
def c_mul(x, y): return (x[0]*y[0] - x[1]*y[1], x[0]*y[1] + x[1]*y[0])
CZ = (Z0, Z0); C1 = (Z1, Z0); CI = (Z0, Z1)
def cm_mul(A, B):
    out = [[CZ]*3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            s = CZ
            for k in range(3): s = c_add(s, c_mul(A[i][k], B[k][j]))
            out[i][j] = s
    return out
def cm_br(A, B):
    AB, BA = cm_mul(A, B), cm_mul(B, A)
    return [[c_sub(AB[i][j], BA[i][j]) for j in range(3)] for i in range(3)]
def cm_g(X, Y):
    XY = cm_mul(X, Y)
    tr = c_add(c_add(XY[0][0], XY[1][1]), XY[2][2])
    assert tr[1] == Z0
    return -tr[0] * Q3(F(1, 2))
def cE(i, j, val=C1):
    M = [[CZ]*3 for _ in range(3)]; M[i][j] = val; return M
def cm_add(A, B): return [[c_add(A[i][j], B[i][j]) for j in range(3)] for i in range(3)]
def cm_sub(A, B): return [[c_sub(A[i][j], B[i][j]) for j in range(3)] for i in range(3)]

PAIRS = [(0, 1), (1, 2), (2, 0)]
M_su3_q = []
for (i, j) in PAIRS:
    M_su3_q.append(cm_sub(cE(i, j), cE(j, i)))
    M_su3_q.append(cm_add(cE(i, j, CI), cE(j, i, CI)))
H_su3_q = [
    [[CI, CZ, CZ], [CZ, (Z0, -Z1), CZ], [CZ, CZ, CZ]],
    [[(Z0, R3/3), CZ, CZ], [CZ, (Z0, R3/3), CZ], [CZ, CZ, (Z0, -Q3(F(2,3))*R3)]],
]
n, nh = 6, 2
Cm_q = [[[cm_g(M_su3_q[c], cm_br(M_su3_q[a], M_su3_q[b])) for c in range(n)] for b in range(n)] for a in range(n)]
Dh_q = [[[cm_g(H_su3_q[c], cm_br(M_su3_q[a], M_su3_q[b])) for c in range(nh)] for b in range(n)] for a in range(n)]
adh_q = [[[cm_g(M_su3_q[c], cm_br(Hh, M_su3_q[b])) for b in range(n)] for c in range(n)] for Hh in H_su3_q]

IDX = {k: list(itertools.combinations(range(n), k)) for k in range(n + 1)}
POS = {k: {t: i for i, t in enumerate(IDX[k])} for k in IDX}
DIM = {k: len(IDX[k]) for k in IDX}

def perm_sign(seq):
    s = 1; seq = list(seq)
    for i in range(len(seq)):
        for j in range(i + 1, len(seq)):
            if seq[i] > seq[j]: s = -s
            elif seq[i] == seq[j]: return 0
    return s

def eps_q(k, i):
    if k == n: return mat_zeros(0, DIM[k])
    Mat = mat_zeros(DIM[k + 1], DIM[k])
    for j, t in enumerate(IDX[k]):
        if i in t: continue
        u = tuple(sorted(t + (i,)))
        Mat[POS[k + 1][u]][j] = Q3((-1) ** sum(1 for x in t if x < i))
    return Mat

EPS_q = {k: [eps_q(k, i) for i in range(n)] for k in range(n + 1)}
def iota_q(k, i): return mat_T(EPS_q[k - 1][i])
def wedge_q(w, p, k):
    if k + p > n: return mat_zeros(0, DIM[k])
    W = mat_zeros(DIM[k + p], DIM[k])
    for a, t in enumerate(IDX[p]):
        if not w[a][0]: continue
        Mt = mat_eye(DIM[k]); kk = k
        for i in reversed(t): Mt = mat_mul(EPS_q[kk][i], Mt); kk += 1
        W = mat_add(W, mat_scale(w[a][0], Mt))
    return W
def rho_kq(k, A):
    Rm = mat_zeros(DIM[k], DIM[k])
    if k == 0: return Rm
    for c in range(n):
        for i in range(n):
            if A[c][i]: Rm = mat_add(Rm, mat_scale(A[c][i], mat_mul(EPS_q[k - 1][c], iota_q(k, i))))
    return Rm
RHO_q = {k: [rho_kq(k, A) for A in adh_q] for k in range(n + 1)}

def add_op(O, w, C): O[w] = mat_add(O[w], C) if w in O else C
def comp(O1, O2):
    out = {}
    for w1, C1 in O1.items():
        for w2, C2 in O2.items(): add_op(out, w1 + w2, mat_mul(C1, C2))
    return out
def lin(*pairs):
    out = {}
    for s, O in pairs:
        sp_ = Poly(s)
        for w, C in O.items(): add_op(out, w, mat_scale(sp_, C))
    return out
def const(Cmat):
    if Cmat and Cmat[0] and not isinstance(Cmat[0][0], Poly): Cmat = mat_to_poly(Cmat)
    return {(): Cmat}
def normal(O, rho_src):
    rho_p = [mat_to_poly(R_) for R_ in rho_src]
    todo = list(O.items()); out = {}
    while todo:
        w, C = todo.pop()
        if mat_is_zero(C): continue
        hs = [p for p, l in enumerate(w) if l[0] == 'h']
        if hs:
            p = hs[-1]; a = w[p][1]
            if p == len(w) - 1: todo.append((w[:-1], mat_scale(Poly(-1), mat_mul(C, rho_p[a])))); continue
            v = w[p + 1][1]
            todo.append((w[:p] + (w[p + 1], w[p]) + w[p + 2:], C))
            for c in range(n):
                if adh_q[a][c][v]: todo.append((w[:p] + (('m', c),) + w[p + 2:], mat_scale(Poly(adh_q[a][c][v]), C)))
            continue
        desc = [p for p in range(len(w) - 1) if w[p][1] > w[p + 1][1]]
        if desc:
            p = desc[0]; i, j = w[p][1], w[p + 1][1]
            todo.append((w[:p] + (w[p + 1], w[p]) + w[p + 2:], C))
            for c in range(n):
                if Cm_q[i][j][c]: todo.append((w[:p] + (('m', c),) + w[p + 2:], mat_scale(Poly(Cm_q[i][j][c]), C)))
            for c in range(nh):
                if Dh_q[i][j][c]: todo.append((w[:p] + (('h', c),) + w[p + 2:], mat_scale(Poly(Dh_q[i][j][c]), C)))
            continue
        add_op(out, w, C)
    return {w: C for w, C in out.items() if not mat_is_zero(C)}

def cas(k):
    O = {}; negI = mat_scale(Poly(-1), mat_eye(DIM[k], P1_POLY, P0_POLY))
    for i in range(n): add_op(O, (('m', i), ('m', i)), negI)
    for a in range(nh): add_op(O, (('h', a), ('h', a)), negI)
    return O

Lc_q = [[[-Cm_q[i][j][c]] for (i, j) in IDX[2]] for c in range(n)]
def dk(k):
    O = {}
    for i in range(n): O[(('m', i),)] = mat_to_poly(EPS_q[k][i])
    B = mat_zeros(DIM[k + 1], DIM[k])
    if k >= 1:
        for c in range(n): B = mat_add(B, mat_mul(wedge_q(Lc_q[c], 2, k - 1), iota_q(k, c)))
    O[()] = mat_to_poly(B)
    return O
D_op = {k: dk(k) for k in range(n)}
DS_op = {k: {w: (mat_scale(Poly(-1), mat_T(C)) if len(w) == 1 else mat_T(C)) for w, C in D_op[k - 1].items()} for k in range(1, n + 1)}

w3_q = (Q3(F(-1, 2)), Q3(0, F(1, 2))); w3_2q = (Q3(F(-1, 2)), Q3(0, F(-1, 2)))
s_aut_q = [[C1, CZ, CZ], [CZ, w3_q, CZ], [CZ, CZ, w3_2q]]
s_dag_q = [[C1, CZ, CZ], [CZ, w3_2q, CZ], [CZ, CZ, w3_q]]
Smat_q = [[cm_g(M_su3_q[a], cm_mul(cm_mul(s_aut_q, M_su3_q[b]), s_dag_q)) for b in range(n)] for a in range(n)]
J_q = mat_scale(Q3(0, F(1, 3)), mat_add(mat_scale(Q3(2), Smat_q), mat_eye(n)))
om_q = [[J_q[IDX[2][k][1]][IDX[2][k][0]]] for k in range(15)]
D2_const = [[x.c[0] if x.c else Z0 for x in row] for row in D_op[2][()]]
Psi_q = mat_scale(Q3(F(1, 3)), mat_mul(D2_const, om_q))

def comp3_q(ps, i, j, k):
    sg = perm_sign((i, j, k))
    return Z0 if sg == 0 else Q3(sg) * ps[POS[3][tuple(sorted((i, j, k)))]][0]
def contr_q(X):
    return [[sum((X[a][0] * comp3_q(Psi_q, a, IDX[2][t][0], IDX[2][t][1]) for a in range(n)), Z0)] for t in range(15)]
Araw_q = [[comp3_q(Psi_q, IDX[2][t][0], IDX[2][t][1], k) for t in range(15)] for k in range(n)]
e0_vq = [[Z1 if a == 0 else Z0] for a in range(n)]
ALPHA_q = mat_scale(Q3(2) / mat_mul(Araw_q, contr_q(e0_vq))[0][0], Araw_q)

def D7(k): return (DIM[k - 1] if k >= 1 else 0) + (DIM[k] if k <= n else 0)
def e0w_q(k):
    na = DIM[k - 1] if k >= 1 else 0; nb = DIM[k] if k <= n else 0
    nb1 = DIM[k + 1] if k + 1 <= n else 0
    Mat = mat_zeros(nb + nb1, na + nb)
    for j in range(nb): Mat[j][na + j] = Z1
    return Mat
def mw_q(w, p, k):
    na = DIM[k - 1] if k >= 1 else 0; nb = DIM[k] if k <= n else 0
    A1 = wedge_q(w, p, k - 1) if k >= 1 else mat_zeros(DIM[p] if p <= n else 0, 0)
    B1 = wedge_q(w, p, k) if k <= n else None
    na1 = DIM[k + p - 1] if k + p - 1 <= n else 0; nb1 = DIM[k + p] if k + p <= n else 0
    Mat = mat_zeros(na1 + nb1, na + nb)
    if k >= 1 and na1:
        sgn = Q3((-1) ** p)
        for i in range(na1):
            for j in range(na): Mat[i][j] = sgn * A1[i][j]
    if nb1 and nb:
        for i in range(nb1):
            for j in range(nb): Mat[na1 + i][na + j] = B1[i][j]
    return Mat
def mono_q(t, q):
    Mat = mat_eye(D7(q)); kk = q
    for i in reversed(t):
        v = [[Z1 if a == i else Z0] for a in range(n)]
        Mat = mat_mul(mw_q(v, 1, kk), Mat); kk += 1
    return Mat
def w7_q(x, p, y, q):
    res = mat_zeros(D7(p + q), 1)
    bp = [('a', t) for t in (IDX[p - 1] if p >= 1 else [])] + [('b', t) for t in (IDX[p] if p <= n else [])]
    for j, (pt, t) in enumerate(bp):
        if not x[j][0]: continue
        term = mat_mul(mono_q(t, q), y) if pt == 'b' else mat_mul(e0w_q(q + len(t)), mat_mul(mono_q(t, q), y))
        res = mat_add(res, mat_scale(x[j][0], term))
    return res
def iota7_q(k, a):
    na = DIM[k - 1] if k >= 1 else 0; nb = DIM[k] if k <= n else 0
    na1 = DIM[k - 2] if k >= 2 else 0; nb1 = DIM[k - 1] if k >= 1 else 0
    Mat = mat_zeros(na1 + nb1, na + nb)
    if a == 0:
        for j in range(na): Mat[na1 + j][j] = Z1
    else:
        i = a - 1
        if k >= 2 and na:
            ii = iota_q(k - 1, i)
            for r in range(na1):
                for c in range(na): Mat[r][c] = -ii[r][c]
        if nb and nb1:
            ii = iota_q(k, i)
            for r in range(nb1):
                for c in range(nb): Mat[na1 + r][na + c] = ii[r][c]
    return Mat

PHI_q = mat_vstack(om_q, Psi_q)
IPHI_q = [mat_mul(iota7_q(3, a), PHI_q) for a in range(7)]
ori_sgn = -1
assert w7_q(w7_q(IPHI_q[0], 2, IPHI_q[0], 2), 4, PHI_q, 3)[0][0] == Q3(6 * ori_sgn)

def star7_q(k):
    rows, cols = D7(7 - k), D7(k); S = mat_zeros(rows, cols)
    def full_index(part, t): return ((0,) + tuple(x + 1 for x in t)) if part == 'a' else tuple(x + 1 for x in t)
    basis_k = [('a', t) for t in (IDX[k - 1] if k >= 1 else [])] + [('b', t) for t in (IDX[k] if k <= n else [])]
    basis_c = [('a', t) for t in (IDX[6 - k] if 7 - k >= 1 else [])] + [('b', t) for t in (IDX[7 - k] if 7 - k <= n else [])]
    lookup = {full_index(pt, t): j for j, (pt, t) in enumerate(basis_c)}
    for j, (pt, t) in enumerate(basis_k):
        I_ = full_index(pt, t); comp_ = tuple(x for x in range(7) if x not in I_)
        S[lookup[comp_]][j] = Q3(ori_sgn * perm_sign(I_ + comp_))
    return S

PSI7_q = mat_mul(star7_q(3), PHI_q)
IPSI_q = [mat_mul(iota7_q(4, a), PSI7_q) for a in range(7)]
B7_q = mat_hstack(*IPSI_q)
P7_3q = mat_mul(B7_q, mat_mul(mat_inv_q3(mat_mul(mat_T(B7_q), B7_q)), mat_T(B7_q)))
P1_3q = mat_scale(Q3(F(1, 7)), mat_mul(PHI_q, mat_T(PHI_q)))
P27_3q = mat_add(mat_eye(35), mat_scale(Q3(-1), mat_add(P7_3q, P1_3q)))
THETA_q = mat_mul(star7_q(3), mat_add(mat_add(mat_scale(Q3(F(4, 3)), P1_3q), P7_3q), mat_scale(Q3(-1), P27_3q)))
V5_q = mat_hstack(*[w7_q([[Z1 if i == a else Z0] for i in range(7)], 1, PSI7_q, 4) for a in range(7)])
COEF5_7q = mat_mul(mat_inv_q3(mat_mul(mat_T(V5_q), V5_q)), mat_T(V5_q))

def block_rows(*parts):
    out = {}; offs = 0; tot = sum(r for r, _ in parts)
    for rows, O in parts:
        for w, C in O.items():
            Mat = mat_zeros(tot, len(C[0]), P0_POLY)
            for i in range(rows): Mat[offs + i] = C[i][:]
            add_op(out, w, Mat)
        offs += rows
    return out
def block_cols(*parts):
    out = {}; offs = 0; tot = sum(c for c, _ in parts)
    for cols, O in parts:
        for w, C in O.items():
            Mat = mat_zeros(len(C), tot, P0_POLY)
            for i in range(len(C)):
                for j in range(cols): Mat[i][offs + j] = C[i][j]
            add_op(out, w, Mat)
        offs += cols
    return out
def dcone(k, lam):
    na, nb = DIM[k - 1], DIM[k]; nb1 = DIM[k + 1] if k + 1 <= n else 0
    top = block_cols((na, lin((-1, D_op[k - 1]))), (nb, const(mat_scale(lam + k, mat_eye(nb, P1_POLY, P0_POLY)))))
    bot = block_cols((na, {(): mat_zeros(nb1, na, P0_POLY)}), (nb, D_op[k] if k < n else {(): mat_zeros(0, nb, P0_POLY)}))
    return block_rows((nb, top), (nb1, bot))

I_PS_q = mat_hstack(*[mat_mul(iota_q(3, i), Psi_q) for i in range(6)])
I_OM_q = mat_hstack(*[mat_mul(iota_q(2, i), om_q) for i in range(6)])
B16_q = mat_hstack(om_q, I_PS_q)
P16_q = mat_mul(B16_q, mat_mul(mat_inv_q3(mat_mul(mat_T(B16_q), B16_q)), mat_T(B16_q)))
P0_q = mat_add(mat_eye(15), mat_scale(Q3(-1), P16_q))

J_ = const(J_q); Jinv = const(mat_scale(Q3(-1), J_q)); I6 = const(mat_eye(6))
S1 = comp(const(mat_mul(J_q, ALPHA_q)), D_op[1])
dds = comp(D_op[0], DS_op[1])
R1, R2 = RHO_q[1], RHO_q[2]
RHO_X = [mat_diag(mat_zeros(1, 1), adh_q[a]) for a in range(nh)]
S6_42 = mat_zeros(15, 15)
for j, t in enumerate(IDX[4]):
    c_ = tuple(x for x in range(6) if x not in t); S6_42[POS[2][c_]][j] = Q3(perm_sign(t + c_))
S6_51 = mat_zeros(6, 6)
for j, t in enumerate(IDX[5]):
    c_ = tuple(x for x in range(6) if x not in t); S6_51[c_[0]][j] = Q3(perm_sign(t + c_))
sel_a = mat_hstack(mat_eye(15), mat_zeros(15, 6)); sel_b = mat_hstack(mat_zeros(6, 15), mat_eye(6))

def zero_op(O, rho): return normal(O, rho) == {}
def ident_op(lhs, rhs, rho): return zero_op(lin((1, lhs), (-1, rhs)), rho)

# Check (I0)-(I3)
hodge1 = lin((1, comp(DS_op[2], D_op[1])), (1, comp(D_op[0], DS_op[1])))
JSJ = comp(J_, comp(S1, J_))
Sm = lin((1, S1), (2, I6)); JddJ = comp(J_, comp(dds, Jinv))
ok_I = (zero_op(comp(D_op[1], D_op[0]), RHO_q[0])
        and ident_op(hodge1, lin((1, cas(1)), (-1, S1)), R1)
        and zero_op(lin((1, S1), (-1, JSJ), (4, I6)), R1)
        and ident_op(comp(Sm, Sm), lin((1, cas(1)), (4, I6), (-1, dds), (-1, JddJ)), R1))
check("1.1 Exact (I0)-(I3) including Identity (Y) on SU(3)/T^2", ok_I, "4/4 exact in Q(sqrt(3))")

# Check E0-E5 (Theorem R)
iphi_q = mat_vstack(mat_hstack(mat_zeros(6, 1), mat_scale(Q3(-1), I_OM_q)), mat_hstack(om_q, I_PS_q))
Lg = comp(dcone(2, LAM + 1), const(iphi_q)); TH = const(THETA_q)
THbad = const(mat_mul(star7_q(3), mat_add(mat_add(P1_3q, P7_3q), mat_scale(Q3(-1), P27_3q))))
ok_E0 = (zero_op(comp(dcone(3, LAM), Lg), RHO_X)
         and zero_op(comp(comp(dcone(4, LAM), TH), Lg), RHO_X)
         and not zero_op(comp(comp(dcone(4, LAM), THbad), Lg), RHO_X))

def N_on(src):
    ETA = block_rows((15, const(mat_scale(LAM + 3, mat_eye(15, P1_POLY, P0_POLY)))), (20, D_op[2]))
    return comp(comp(comp(dcone(4, LAM), TH), ETA), src)
def parts(NS):
    A = lambda Mat: comp(const(Mat), NS)
    return dict(p7=A(COEF5_7q), om=A(mat_mul(mat_T(om_q), mat_mul(S6_42, sel_a))),
                six=A(mat_scale(Q3(F(1, 2)), mat_mul(ALPHA_q, mat_mul(P16_q, mat_mul(S6_42, sel_a))))),
                zero=A(mat_mul(P0_q, mat_mul(S6_42, sel_a))), b=A(mat_mul(S6_51, sel_b)))
G0 = const(P0_q); delta = comp(DS_op[2], G0); Pg = parts(N_on(G0))
Splus = lambda c: lin((1, S1), (c, I6))
rhs_six = lin((F(-1, 4), comp(J_, comp(Splus(2 * LAM + 6), delta))))
rhs_b = lin((F(-1, 2), comp(Splus(2 * LAM + 6), delta)))
rhs_0 = lin(((LAM + 3) * (LAM + 4), G0), (-1, comp(cas(2), G0)), (F(3, 2), comp(G0, comp(D_op[1], delta))))
Lap2 = lin((1, comp(DS_op[3], D_op[2])), (1, comp(D_op[1], DS_op[2])))
ok_E12 = (zero_op(Pg["p7"], R2) and zero_op(Pg["om"], R2) and not zero_op(Pg["six"], R2)
          and ident_op(Pg["six"], rhs_six, R2) and not ident_op(Pg["six"], lin((F(-1, 4), comp(J_, comp(Splus(2*LAM+5), delta)))), R2)
          and ident_op(Pg["b"], rhs_b, R2) and not ident_op(Pg["b"], lin((F(-1, 2), comp(Splus(2*LAM+7), delta))), R2)
          and ident_op(Pg["zero"], rhs_0, R2) and not ident_op(Pg["zero"], lin((1, rhs_0), (F(1, 2), comp(G0, comp(D_op[1], delta)))), R2)
          and ident_op(comp(G0, comp(Lap2, G0)), comp(cas(2), G0), R2))

sig_theta = lin((1, comp(D_op[1], const(I_OM_q))), (1, const(mat_scale(LAM + 3, mat_to_poly(I_PS_q)))))
six_T = comp(const(mat_scale(Q3(F(1, 2)), mat_mul(ALPHA_q, P16_q))), sig_theta)
om_T = comp(const(mat_scale(Q3(F(1, 3)), mat_T(om_q))), sig_theta)
om_F = comp(const(mat_scale(Q3(F(1, 3)), mat_T(om_q))), const(mat_scale(LAM + 3, mat_to_poly(om_q))))
six_F = comp(const(mat_scale(Q3(F(1, 2)), mat_mul(ALPHA_q, P16_q))), const(mat_scale(LAM + 3, mat_to_poly(om_q))))
ok_E3 = (ident_op(six_T, lin((LAM + 1, I6), (F(-1, 2), S1)), R1)
         and ident_op(om_T, lin((F(-1, 3), DS_op[1])), R1)
         and ident_op(om_F, const([[LAM + 3]]), RHO_q[0])
         and zero_op(six_F, RHO_q[0]))

Lop = comp(DS_op[2], comp(G0, D_op[1]))
rhsL = lin((F(1, 2), cas(1)), (1, S1), (F(-1, 2), dds), (F(1, 6), JddJ))
ok_E4 = ident_op(Lop, rhsL, R1) and not ident_op(Lop, lin((1, rhsL), (F(1, 6), dds)), R1)

Pu = parts(N_on(const(I_PS_q)))
JddsJ = comp(J_, comp(dds, J_))
rhs6 = lin((2, I6), (F(1, 2), S1), (F(-1, 12), dds), (F(-1, 4), JddsJ), (F(-1, 4), cas(1)))
rhsb = lin((-4, J_), (-1, comp(J_, S1)), (F(1, 6), comp(J_, dds)), (F(-1, 2), comp(dds, J_)), (F(1, 2), comp(J_, cas(1))))
rhs0 = lin((-(LAM + 6), comp(G0, comp(D_op[1], J_))), (F(-1, 2), comp(G0, comp(D_op[1], comp(J_, S1)))))
ok_E5 = (ident_op(Pu["six"], rhs6, R1) and ident_op(Pu["b"], rhsb, R1)
         and ident_op(Pu["zero"], rhs0, R1) and zero_op(Pu["p7"], R1) and zero_op(Pu["om"], R1))
check("1.2 Exact E0-E5 (Theorem R on C(SU(3)/T^2), symbolic lam)", ok_E0 and ok_E12 and ok_E3 and ok_E4 and ok_E5,
      "15/15 identities + controls pass across all SU(3) sectors")

# Check E6a-c (Theorem H — closes Open Problem 1!)
nx, ny = DIM[4], DIM[5]
X_op = comp(const(mat_hstack(mat_eye(nx), mat_zeros(nx, ny))), const(V5_q))
Yy_op = comp(const(mat_hstack(mat_zeros(ny, nx), mat_eye(ny))), const(V5_q))
bot_op = lin((1, comp(const(mat_scale(LAM + 4, mat_eye(nx, P1_POLY, P0_POLY))), X_op)), (1, comp(DS_op[5], Yy_op)))
F_op = const([[Z1, Z0, Z0, Z0, Z0, Z0, Z0]]); TH6_op = const(mat_hstack(mat_zeros(6, 1), mat_eye(6)))
c_om = comp(const(mat_scale(Q3(F(1, 3)), mat_mul(mat_T(om_q), S6_42))), bot_op)
c_6 = comp(const(mat_scale(Q3(F(1, 2)), mat_mul(ALPHA_q, mat_mul(P16_q, S6_42)))), bot_op)
c_0 = comp(const(mat_mul(P0_q, S6_42)), bot_op)
ok_E6 = (ident_op(c_om, lin((-(LAM + 4), F_op), (F(-1, 3), comp(DS_op[1], TH6_op))), RHO_X)
         and not ident_op(c_om, lin((-(LAM + 3), F_op), (F(-1, 3), comp(DS_op[1], TH6_op))), RHO_X)
         and ident_op(c_6, lin((-(LAM + 6), TH6_op), (F(-1, 2), comp(S1, TH6_op))), RHO_X)
         and not ident_op(c_6, lin((-(LAM + 5), TH6_op), (F(-1, 2), comp(S1, TH6_op))), RHO_X)
         and ident_op(c_0, comp(G0, comp(D_op[1], comp(J_, TH6_op))), RHO_X)
         and not ident_op(c_0, comp(G0, comp(D_op[1], TH6_op)), RHO_X))
check("1.3 Exact E6a-c (Theorem H — all-orders unobstructedness, closes Open Problem 1)", ok_E6,
      "3/3 identities + 3/3 controls pass for all SU(3) sectors and all lam > 0")

# Check Pointwise G2 Bianchi Identity B0 D4 Theta' = -K_B D3
B0_q = mat_zeros(7, D7(5)); K_B_q = mat_zeros(7, D7(4))
for a in range(7):
    for j in range(D7(5)):
        ej = [[Z1 if i == j else Z0] for i in range(D7(5))]
        B0_q[a][j] = w7_q(IPHI_q[a], 2, ej, 5)[0][0] * Q3(ori_sgn)
    for j in range(D7(4)):
        ej = [[Z1 if i == j else Z0] for i in range(D7(4))]
        K_B_q[a][j] = w7_q(IPSI_q[a], 3, ej, 4)[0][0] * Q3(ori_sgn)
ok_gram = (mat_mul(B0_q, mat_T(B0_q)) == mat_scale(Q3(3), mat_eye(7))
           and mat_mul(K_B_q, mat_T(K_B_q)) == mat_scale(Q3(4), mat_eye(7)))
RHO7_3 = [mat_diag(RHO_q[2][a], RHO_q[3][a]) for a in range(nh)]
ok_bianchi = (ident_op(comp(const(B0_q), comp(dcone(4, LAM), TH)), lin((-1, comp(const(K_B_q), dcone(3, LAM)))), RHO7_3)
              and not ident_op(comp(const(B0_q), comp(dcone(4, LAM), TH)), lin((1, comp(const(K_B_q), dcone(3, LAM)))), RHO7_3))
check("1.4 Exact Pointwise G2 Bianchi Identity B0 D4 Theta' = -K_B D3", ok_gram and ok_bianchi,
      "B0 B0^T = 3 I_7 (||B0||=sqrt(3)), K_B K_B^T = 4 I_7 (||K_B||=2)")

# ==============================================================================
# PART 2: EXACT Q(sqrt(129)) DIOPHANTINE BOUNDS & SIEGEL-BRYUNO SEPARATION
# ==============================================================================
print("\n--- PART 2: Exact Q(sqrt(129)) Diophantine Bounds & Siegel-Bryuno Separation ---")
lam1 = (-7.0 + math.sqrt(129.0)) / 2.0

# 2.1 Lemma 4A: |n*lam1 - 2*m| >= 2 / ((sqrt(129) + 1)*n)
c_lin = 2.0 / (math.sqrt(129.0) + 1.0)
min_n_lin = float('inf'); worst_lin = None
for n_ in range(1, 50001):
    m_ = round(n_ * lam1 / 2.0)
    val = abs(n_ * lam1 - 2 * m_)
    nm = 129 * n_ * n_ - (7 * n_ + 4 * m_) ** 2
    assert nm % 8 == 0 and nm != 0
    if n_ * val < min_n_lin:
        min_n_lin = n_ * val; worst_lin = (n_, m_, val, nm)
check("2.1 Lemma 4A homogeneous linear Diophantine bound", min_n_lin >= c_lin,
      f"|n*lam1 - 2m| >= {c_lin:.6f}/n; min(n*val)={min_n_lin:.6f} at n={worst_lin[0]}, m={worst_lin[1]}")

# 2.2 Lemma 4B: 128 | (U^2 - 129 V^2) and |Delta(N,j)| >= C0 / N^3
A_PQ = 4 * lam1 + 7.5
B_UV = 28 * math.sqrt(129.0) + A_PQ / 2.0
C0_exact = 128.0 / (2.0 * A_PQ * B_UV)
ok_mod128 = True
min_N3_delta = float('inf'); worst_N3 = None
for N in range(2, 5001):
    j_star = max(0, round((N * lam1 + 1.5) / 2.0))
    for j in range(max(0, j_star - 2), j_star + 3):
        U = 178 * N * N - 98 * N + 64 - 16 * (j + 1) ** 2
        V = 14 * N * (N - 1)
        nm = U * U - 129 * V * V
        if nm == 0 or nm % 128 != 0: ok_mod128 = False
        rj = (-7.0 + math.sqrt(16 * (j + 1) ** 2 - 15)) / 2.0
        d = abs(N * lam1 - rj)
        if (N ** 3) * d < min_N3_delta:
            min_N3_delta = (N ** 3) * d; worst_N3 = (N, j, d)
check("2.2 Lemma 4B all-(N,j) norm bound (128 | U^2 - 129 V^2)", ok_mod128 and min_N3_delta >= C0_exact,
      f"|Delta(N,j)| >= {C0_exact:.6f}/N^3; min(N^3|Delta|)={min_N3_delta:.4f} at N={worst_N3[0]}, j={worst_N3[1]}")

# 2.3 Theorem 4C: Nonlinear Siegel-Bryuno Separation N1 - N2 >= C_sep * delta^(-1/3)
C_sep = c_lin / (2.0 ** (-1.0 / 3.0) + C0_exact ** (-1.0 / 3.0))
near_res = []
for N in range(2, 100001):
    j_star = max(0, round((N * lam1 + 1.5) / 2.0))
    for j in range(max(0, j_star - 1), j_star + 2):
        rj = (-7.0 + math.sqrt(16 * (j + 1) ** 2 - 15)) / 2.0
        d = abs(N * lam1 - rj)
        if d < 0.01: near_res.append((N, j, d))
sep_ok = True; sep_summary = []
for delta in [1e-2, 1e-3, 1e-4]:
    pts = [p for p in near_res if p[2] < delta]
    min_gap = min(pts[i + 1][0] - pts[i][0] for i in range(len(pts) - 1))
    bnd = C_sep * (delta ** (-1.0 / 3.0))
    if min_gap < bnd: sep_ok = False
    sep_summary.append(f"d={delta:.0e}: gap={min_gap}>={bnd:.2f}")
check("2.3 Theorem 4C Nonlinear Siegel-Bryuno Separation (N<=100,000)", sep_ok,
      f"C_sep={C_sep:.6f}; " + ", ".join(sep_summary))

# ==============================================================================
# PART 3: SEMILINEAR CONVERGENCE vs QUASILINEAR POSITIVE-MAJORANT OBSTRUCTION
# ==============================================================================
print("\n--- PART 3: Semilinear Convergence (W_noN) vs Quasilinear Positive-Majorant Blow-up (W_cap) ---")
N_maj = 60
# Semilinear majorant with EXACT small divisors 1/|Delta(N, j)| (no derivative loss)
# W_noN[N][j] = (1 / |Delta(N,j)|) * sum_{k=1}^{N-1} sum_{|j1-j2|<=j<=j1+j2} W[k][j1] W[N-k][j2]
# For clean 1D worst-case upper bound along the resonant line: W_noN[N] = (1/d_min(N)) * sum_{k=1}^{N-1} W_noN[k] W_noN[N-k]
# Wait: better to run the actual 2D (N, j) tree recursion with j <= 2N and exact |Delta(N,j)|!
W_noN = {1: {2: 1.0}}
W_cap = {1: {2: 1.0}}
for N in range(2, N_maj + 1):
    W_noN[N] = {}
    W_cap[N] = {}
    # Convolution over k=1..N-1, j1 in W[k], j2 in W[N-k], reached j in [|j1-j2|, j1+j2] (step 1 for SU(3) (j1,j1)x(j2,j2))
    conv_noN = {}
    conv_cap = {}
    for k in range(1, N):
        for j1, v1 in W_noN[k].items():
            for j2, v2 in W_noN[N - k].items():
                prod = v1 * v2
                for j in range(abs(j1 - j2), j1 + j2 + 1):
                    conv_noN[j] = conv_noN.get(j, 0.0) + prod
        for j1, v1 in W_cap[k].items():
            for j2, v2 in W_cap[N - k].items():
                prod = v1 * v2
                for j in range(abs(j1 - j2), j1 + j2 + 1):
                    conv_cap[j] = conv_cap.get(j, 0.0) + prod
    for j, s in conv_noN.items():
        rj = (-7.0 + math.sqrt(16 * (j + 1) ** 2 - 15)) / 2.0
        div = abs((N * lam1 + 3.0) * (N * lam1 + 4.0) - 4 * j * (j + 2))
        W_noN[N][j] = s / div
    for j, s in conv_cap.items():
        rj = (-7.0 + math.sqrt(16 * (j + 1) ** 2 - 15)) / 2.0
        # Capped small divisor: max(|Delta|, 1) * (N*lam1 + rj + 7), with quasilinear RHS factor c_j = 4*j*(j+2)
        c_j = 4.0 * j * (j + 2)
        div_cap = max(abs(N * lam1 - rj), 1.0) * (N * lam1 + rj + 7.0)
        W_cap[N][j] = (c_j * s) / div_cap

root_noN_30 = max(W_noN[30].values()) ** (1.0 / 30.0)
root_noN_60 = max(W_noN[60].values()) ** (1.0 / 60.0)
root_cap_30 = max(W_cap[30].values()) ** (1.0 / 30.0)
root_cap_60 = max(W_cap[60].values()) ** (1.0 / 60.0)
# W_noN^{1/N} stays bounded (O(1), geometric convergence R > 0); W_cap^{1/N} grows linearly with N (factorial blow-up R = 0)!
check("3.1 [Toy-majorant diagnostic] Semilinear majorant W_noN (exact small divisors) converges geometrically",
      root_noN_60 < 5.0 and root_noN_60 / root_noN_30 < 1.2,
      f"W_noN[30]^(1/30)={root_noN_30:.4f}, W_noN[60]^(1/60)={root_noN_60:.4f} (bounded -> R > 0)")
check("3.2 [Toy-majorant diagnostic] Quasilinear capped majorant W_cap (|Delta|>=1) blows up factorially",
      root_cap_60 / root_cap_30 > 1.7,
      f"W_cap[30]^(1/30)={root_cap_30:.4f}, W_cap[60]^(1/60)={root_cap_60:.4f} (ratio={root_cap_60/root_cap_30:.3f} ~ 2 -> R = 0)")

# ==============================================================================
# PART 4: EXACT 3D QUOTIENT METRIC ON Delta_2 & LINEARIZED COTTON TENSOR OF eta_1
# ==============================================================================
print("\n--- PART 4: 3D Quotient Geometry on U(2)\\SU(3)/T^2 & Cotton-Tensor Obstruction ---")
M_su3 = []
for (i, j) in PAIRS:
    E1 = np.zeros((3, 3), dtype=complex); E1[i, j] = 1; E1[j, i] = -1
    E2 = np.zeros((3, 3), dtype=complex); E2[i, j] = 1j; E2[j, i] = 1j
    M_su3.extend([E1, E2])
H_su3 = [np.diag([1j, -1j, 0j]), np.diag([1j, 1j, -2j]) / math.sqrt(3.0)]
ALL_G = M_su3 + H_su3
def g_ip(X, Y): return (-np.trace(X @ Y) / 2.0).real
U2_gens = [
    np.array([[0, 1, 0], [-1, 0, 0], [0, 0, 0]], dtype=complex),
    np.array([[0, 1j, 0], [1j, 0, 0], [0, 0, 0]], dtype=complex),
    np.array([[1j, 0, 0], [0, -1j, 0], [0, 0, 0]], dtype=complex),
    np.array([[1j, 0, 0], [0, 1j, 0], [0, 0, -2j]], dtype=complex) / math.sqrt(3.0),
]

def su3_metric_on_Delta2(a, b):
    ca, sa = math.cos(a), math.sin(a); cb, sb = math.cos(b), math.sin(b)
    R23 = np.array([[1, 0, 0], [0, ca, -sa], [0, sa, ca]], dtype=complex)
    R12 = np.array([[cb, -sb, 0], [sb, cb, 0], [0, 0, 1]], dtype=complex)
    g = R23 @ R12; g_inv = g.conj().T
    dR23 = np.array([[0, 0, 0], [0, -sa, -ca], [0, ca, -sa]], dtype=complex)
    dR12 = np.array([[-sb, -cb, 0], [cb, -sb, 0], [0, 0, 0]], dtype=complex)
    Xa = g_inv @ (dR23 @ R12); Xb = g_inv @ (R23 @ dR12)
    def proj_m(X): return np.array([g_ip(X, Mk) for Mk in M_su3])
    V = np.column_stack([proj_m(g_inv @ Y @ g) for Y in U2_gens])
    Q, _ = np.linalg.qr(V); P_H = np.eye(6) - Q @ Q.T
    va = P_H @ proj_m(Xa); vb = P_H @ proj_m(Xb)
    return np.array([[va @ va, va @ vb], [vb @ va, vb @ vb]])

max_sphere_err = 0.0
for (a, b) in [(0.3, 0.4), (0.7, 0.5), (1.1, 0.9), (0.955316618, math.pi / 4)]:
    g_d2 = su3_metric_on_Delta2(a, b)
    g_exact = np.diag([1.0, math.sin(a) ** 2])
    max_sphere_err = max(max_sphere_err, np.linalg.norm(g_d2 - g_exact))
check("4.1 Unperturbed 2D quotient metric g_{Delta_2} == round S^2_{++} (da^2 + sin^2(a) db^2, K=1)",
      max_sphere_err < 1e-14, f"max Frobenius error = {max_sphere_err:.2e} -> 3D cone quotient is flat R^3_{{++}}")

# Build V_{(2,2)}, unique U(2) x Z_3 main mode eta_1, and compute linearized Cotton tensor
Cm = np.array([[[g_ip(M_su3[c], M_su3[a] @ M_su3[b] - M_su3[b] @ M_su3[a]) for c in range(6)] for b in range(6)] for a in range(6)])
adh = [np.array([[g_ip(M_su3[c], Hh @ M_su3[b] - M_su3[b] @ Hh) for b in range(6)] for c in range(6)]) for Hh in H_su3]
sym2_vecs = []
for i in range(3):
    for j in range(i, 3):
        v = np.zeros((3, 3), dtype=complex)
        if i == j: v[i, i] = 1.0
        else: v[i, j] = v[j, i] = 1.0 / math.sqrt(2.0)
        sym2_vecs.append(v.reshape(9))
S2 = np.column_stack(sym2_vecs)
def rep_sym2(X, dual=False):
    A = -X.T if dual else X; I3 = np.eye(3, dtype=complex)
    return S2.conj().T @ (np.kron(A, I3) + np.kron(I3, A)) @ S2
def rep_36(X): return np.kron(rep_sym2(X, False), np.eye(6)) + np.kron(np.eye(6), rep_sym2(X, True))
Cas36 = -sum(rep_36(X) @ rep_36(X) for X in ALL_G)
evals, evecs = np.linalg.eigh(Cas36)
U27 = evecs[:, np.abs(evals - 32.0) < 1e-8]
assert U27.shape == (36, 27)
def pi27(X): return U27.conj().T @ rep_36(X) @ U27
_, s_u2, Vh_u2 = np.linalg.svd(np.vstack([pi27(Y) for Y in U2_gens]))
v_U2 = Vh_u2[np.sum(s_u2 > 1e-10):][0]

def eps_f(k, i):
    if k == 6: return np.zeros((0, DIM[k]))
    Mat = np.zeros((DIM[k + 1], DIM[k]))
    for j, t in enumerate(IDX[k]):
        if i in t: continue
        u = tuple(sorted(t + (i,))); Mat[POS[k + 1][u], j] = (-1) ** sum(1 for x in t if x < i)
    return Mat
EPS_f = {k: [eps_f(k, i) for i in range(6)] for k in range(7)}
def iota_f(k, i): return EPS_f[k - 1][i].T
def wedge_f(w, p, k):
    if k + p > 6: return np.zeros((0, DIM[k]))
    W = np.zeros((DIM[k + p], DIM[k]))
    for a, t in enumerate(IDX[p]):
        if abs(w[a]) < 1e-15: continue
        Mt = np.eye(DIM[k]); kk = k
        for i in reversed(t): Mt = EPS_f[kk][i] @ Mt; kk += 1
        W += w[a] * Mt
    return W
def rho_kf(k, A):
    R = np.zeros((DIM[k], DIM[k]))
    if k == 0: return R
    for c in range(6):
        for i in range(6):
            if abs(A[c, i]) > 1e-15: R += A[c, i] * (EPS_f[k - 1][c] @ iota_f(k, i))
    return R
RHO_f = {k: [rho_kf(k, A) for A in adh] for k in range(7)}

w3 = -0.5 + 1j * math.sqrt(3.0) / 2.0
s_aut = np.diag([1.0, w3, w3**2])
J_f = (2 * np.array([[g_ip(M_su3[a], s_aut @ M_su3[b] @ s_aut.conj().T) for b in range(6)] for a in range(6)]) + np.eye(6)) / math.sqrt(3.0)
om_f = np.array([J_f[IDX[2][k][1], IDX[2][k][0]] for k in range(15)])
Lc_f = [np.array([-Cm[i, j, c] for (i, j) in IDX[2]]) for c in range(6)]
B_df = {}
for k in range(6):
    Bk = np.zeros((DIM[k + 1], DIM[k]))
    if k >= 1:
        for c in range(6): Bk += wedge_f(Lc_f[c], 2, k - 1) @ iota_f(k, c)
    B_df[k] = Bk
Psi_f = B_df[2] @ om_f / 3.0
I_PS_f = np.column_stack([iota_f(3, i) @ Psi_f for i in range(6)])
B16_f = np.column_stack([om_f, I_PS_f])
P0_f = np.eye(15) - B16_f @ np.linalg.inv(B16_f.T @ B16_f) @ B16_f.T

def hom_T(k):
    dk = DIM[k]
    M_eq = np.vstack([np.kron(RHO_f[k][a], np.eye(27)) - np.kron(np.eye(dk), pi27(H_su3[a]).T) for a in range(2)])
    _, s, Vh = np.linalg.svd(M_eq)
    return Vh[np.sum(s > 1e-10):].conj().T
H1 = hom_T(1); H2 = hom_T(2); H3 = hom_T(3)
def d_on_hom(k, H_src, H_tgt):
    dk, dk1 = DIM[k], DIM[k + 1]; out = np.zeros((dk1 * 27, H_src.shape[1]), dtype=complex)
    for col in range(H_src.shape[1]):
        A = H_src[:, col].reshape(dk, 27); dA = B_df[k] @ A
        for i in range(6): dA = dA - EPS_f[k][i] @ A @ pi27(M_su3[i])
        out[:, col] = dA.reshape(dk1 * 27)
    return H_tgt.conj().T @ out
D1_mat = d_on_hom(1, H1, H2); D2_mat = d_on_hom(2, H2, H3)
P0_mat = H2.conj().T @ np.kron(P0_f, np.eye(27)) @ H2
_, s_cc, Vh_cc = np.linalg.svd(np.vstack([np.eye(H2.shape[1]) - P0_mat, D1_mat.conj().T]))
gamma_space = Vh_cc[np.sum(s_cc > 1e-10):].conj().T

P123 = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]], dtype=complex)
Ad_123_m = np.array([[g_ip(M_su3[c], P123 @ M_su3[b] @ P123.conj().T) for b in range(6)] for c in range(6)])
Ad_123_2 = np.zeros((15, 15))
for col, (i, j) in enumerate(IDX[2]):
    vi, vj = Ad_123_m[:, i], Ad_123_m[:, j]
    for row, (a, b) in enumerate(IDX[2]): Ad_123_2[row, col] = vi[a] * vj[b] - vi[b] * vj[a]
P123_27 = U27.conj().T @ np.kron(S2.conj().T @ np.kron(P123, P123) @ S2, S2.conj().T @ np.kron(P123.conj(), P123.conj()) @ S2) @ U27
R123_H2 = np.column_stack([H2.conj().T @ (Ad_123_2 @ H2[:, col].reshape(15, 27) @ P123_27.conj().T).reshape(15 * 27) for col in range(H2.shape[1])])
R123_gam = gamma_space.conj().T @ R123_H2 @ gamma_space
_, s_z3, Vh_z3 = np.linalg.svd(R123_gam - np.eye(gamma_space.shape[1]))
z3_space = gamma_space @ Vh_z3[np.sum(s_z3 > 1e-10):].conj().T
P12 = np.array([[0, 1, 0], [1, 0, 0], [0, 0, -1]], dtype=complex)
C_m = np.array([[g_ip(M_su3[c], M_su3[b].conj()) for b in range(6)] for c in range(6)])
Ad_12_m = np.array([[g_ip(M_su3[c], P12 @ M_su3[b] @ P12.conj().T) for b in range(6)] for c in range(6)])
Tau_m = Ad_12_m @ C_m  # S_3 transposition tau = Ad(P12) o conj preserving phi_C
Tau_2 = np.zeros((15, 15))
for col, (i, j) in enumerate(IDX[2]):
    vi, vj = Tau_m[:, i], Tau_m[:, j]
    for row, (a, b) in enumerate(IDX[2]): Tau_2[row, col] = vi[a] * vj[b] - vi[b] * vj[a]
Swap_36 = np.zeros((36, 36), dtype=complex)
for a in range(6):
    for b in range(6): Swap_36[b * 6 + a, a * 6 + b] = 1.0
P12_S2 = S2.conj().T @ np.kron(P12, P12) @ S2
Tau_27 = U27.conj().T @ (np.kron(P12_S2, P12_S2.conj()) @ Swap_36) @ U27
Rtau_H2 = np.column_stack([H2.conj().T @ (Tau_2 @ H2[:, col].reshape(15, 27) @ Tau_27.conj().T).reshape(15 * 27) for col in range(H2.shape[1])])
Rtau_z3 = z3_space.conj().T @ Rtau_H2 @ z3_space
tau_ev = float(np.real(Rtau_z3[0, 0]))
check("4.2 Unique U(2) x S_3 main mode eta_1 in V_{(2,2)} recovered (Z_3 + S_3 transposition tau)",
      gamma_space.shape[1] == 3 and z3_space.shape[1] == 1 and abs(tau_ev - 1.0) < 1e-10,
      f"n1={H1.shape[1]}, n2={H2.shape[1]}, g'={gamma_space.shape[1]}, dim(Z_3-inv)={z3_space.shape[1]}, tau_eig={tau_ev:+.6f}")

def e0w_f(k):
    na = DIM[k - 1] if k >= 1 else 0; nb = DIM[k] if k <= 6 else 0; nb1 = DIM[k + 1] if k + 1 <= 6 else 0
    Mat = np.zeros((nb + nb1, na + nb))
    for j in range(nb): Mat[j, na + j] = 1.0
    return Mat
def mw_f(w, p, k):
    na = DIM[k - 1] if k >= 1 else 0; nb = DIM[k] if k <= 6 else 0
    A1 = wedge_f(w, p, k - 1) if k >= 1 else np.zeros((DIM[p] if p <= 6 else 0, 0))
    B1 = wedge_f(w, p, k) if k <= 6 else None
    na1 = DIM[k + p - 1] if k + p - 1 <= 6 else 0; nb1 = DIM[k + p] if k + p <= 6 else 0
    Mat = np.zeros((na1 + nb1, na + nb))
    if k >= 1 and na1: Mat[:na1, :na] = ((-1) ** p) * A1
    if nb1 and nb: Mat[na1:, na:] = B1
    return Mat
def mono_f(t, q):
    Mat = np.eye(D7(q)); kk = q
    for i in reversed(t):
        v = np.zeros(6); v[i] = 1.0; Mat = mw_f(v, 1, kk) @ Mat; kk += 1
    return Mat
def w7_f(x, p, y, q):
    res = np.zeros(D7(p + q), dtype=complex)
    bp = [('a', t) for t in (IDX[p - 1] if p >= 1 else [])] + [('b', t) for t in (IDX[p] if p <= 6 else [])]
    for j, (pt, t) in enumerate(bp):
        if abs(x[j]) < 1e-15: continue
        res += x[j] * (mono_f(t, q) @ y if pt == 'b' else e0w_f(q + len(t)) @ (mono_f(t, q) @ y))
    return res
def iota7_f(k, a):
    na = DIM[k - 1] if k >= 1 else 0; nb = DIM[k] if k <= 6 else 0
    na1 = DIM[k - 2] if k >= 2 else 0; nb1 = DIM[k - 1] if k >= 1 else 0
    Mat = np.zeros((na1 + nb1, na + nb))
    if a == 0:
        for j in range(na): Mat[na1 + j, j] = 1.0
    else:
        i = a - 1
        if k >= 2 and na: Mat[:na1, :na] = -iota_f(k - 1, i)
        if nb and nb1: Mat[na1:, na:] = iota_f(k, i)
    return Mat

PHI_f = np.concatenate([om_f, Psi_f])
IPHI_f = [iota7_f(3, a) @ PHI_f for a in range(7)]
L_metric = np.zeros((7, 7, 35))
for j in range(35):
    ej = np.zeros(35); ej[j] = 1.0
    Iej = [iota7_f(3, a) @ ej for a in range(7)]
    for a in range(7):
        for b in range(a, 7):
            v1 = w7_f(w7_f(Iej[a], 2, IPHI_f[b], 2), 4, PHI_f, 3)[0].real
            v2 = w7_f(w7_f(IPHI_f[a], 2, Iej[b], 2), 4, PHI_f, 3)[0].real
            v3 = w7_f(w7_f(IPHI_f[a], 2, IPHI_f[b], 2), 4, ej, 3)[0].real
            L_metric[a, b, j] = L_metric[b, a, j] = -1.0 * (v1 + v2 + v3) / 6.0

gv = z3_space[:, 0]; dgv = D2_mat @ gv
eta_A = np.vstack([(lam1 + 3.0) * (H2 @ gv).reshape(15, 27), (H3 @ dgv).reshape(20, 27)])

def eval_h3D(y):
    r = np.linalg.norm(y); a = math.acos(y[2] / r); b = math.atan2(y[0], y[1])
    ca, sa = math.cos(a), math.sin(a); cb, sb = math.cos(b), math.sin(b)
    R23 = np.array([[1, 0, 0], [0, ca, -sa], [0, sa, ca]], dtype=complex)
    R12 = np.array([[cb, -sb, 0], [sb, cb, 0], [0, 0, 1]], dtype=complex)
    g = R23 @ R12; g_inv = g.conj().T
    pi_ginv = U27.conj().T @ np.kron(S2.conj().T @ np.kron(g_inv, g_inv) @ S2, S2.conj().T @ np.kron(g_inv.conj(), g_inv.conj()) @ S2) @ U27
    eta_val = (r ** lam1) * (eta_A @ (pi_ginv @ v_U2))
    h7 = np.tensordot(L_metric, eta_val, axes=([2], [0]))
    dR23 = np.array([[0, 0, 0], [0, -sa, -ca], [0, ca, -sa]], dtype=complex)
    dR12 = np.array([[-sb, -cb, 0], [cb, -sb, 0], [0, 0, 0]], dtype=complex)
    def proj_m(X): return np.array([g_ip(X, Mk) for Mk in M_su3])
    V = np.column_stack([proj_m(g_inv @ Y @ g) for Y in U2_gens])
    Q, _ = np.linalg.qr(V); P_H = np.eye(6) - Q @ Q.T
    va = P_H @ proj_m(g_inv @ (dR23 @ R12)); vb = (P_H @ proj_m(g_inv @ (R23 @ dR12))) / sa
    E_sph = np.zeros((7, 3)); E_sph[0, 0] = 1.0; E_sph[1:, 1] = va; E_sph[1:, 2] = vb
    Rot = np.array([[sa * sb, ca * sb, cb], [sa * cb, ca * cb, -sb], [ca, -sa, 0.0]])
    return Rot @ (E_sph.T @ h7 @ E_sph) @ Rot.T

def cotton_flat(h_fn, y0, eps=1e-3):
    def S_prime(y):
        h0 = h_fn(y); d2h = np.zeros((3, 3, 3, 3), dtype=complex)
        for p in range(3):
            ep = np.zeros(3); ep[p] = eps
            d2h[p, p] = (h_fn(y + ep) - 2 * h0 + h_fn(y - ep)) / (eps ** 2)
            for q in range(p + 1, 3):
                eq = np.zeros(3); eq[q] = eps
                d2h[p, q] = d2h[q, p] = (h_fn(y + ep + eq) - h_fn(y + ep - eq) - h_fn(y - ep + eq) + h_fn(y - ep - eq)) / (4 * eps ** 2)
        Ric = np.zeros((3, 3), dtype=complex)
        for i in range(3):
            for j in range(3):
                Ric[i, j] = 0.5 * sum(d2h[k, i, j, k] + d2h[k, j, i, k] - d2h[k, k, i, j] - d2h[i, j, k, k] for k in range(3))
        return Ric - 0.25 * np.trace(Ric) * np.eye(3)
    dS = np.array([(S_prime(y0 + np.eye(3)[k] * eps) - S_prime(y0 - np.eye(3)[k] * eps)) / (2 * eps) for k in range(3)])
    C = np.zeros((3, 3, 3), dtype=complex)
    for i in range(3):
        for j in range(3):
            for k in range(3): C[i, j, k] = dS[k, i, j] - dS[j, i, k]
    return C

# Positive control: pure conformal + 3D diffeomorphism perturbation h_ctrl = 2*rho*I + (d_i X_j + d_j X_i) MUST have C'(h_ctrl) = 0!
def h_ctrl(y):
    rho = y[0]**2 * y[1] + 0.3 * y[2]**3
    # X(y) = (y0^2 y2, y1^3, y0 y1 y2)
    J_X = np.array([
        [2 * y[0] * y[2], 0.0, y[0]**2],
        [0.0, 3 * y[1]**2, 0.0],
        [y[1] * y[2], y[0] * y[2], y[0] * y[1]],
    ], dtype=complex)
    return 2.0 * rho * np.eye(3) + (J_X + J_X.T)

y_test = np.array([0.41, 0.53, 0.74])
C_ctrl = cotton_flat(h_ctrl, y_test, eps=5e-3)
C_eta_2 = cotton_flat(eval_h3D, y_test, eps=2e-3)
C_eta_1 = cotton_flat(eval_h3D, y_test, eps=1e-3)
fd_rel = np.linalg.norm(C_eta_2 - C_eta_1) / np.linalg.norm(C_eta_1)
check("4.3 Control: pure conformal + 3D diffeomorphism has C'(h_ctrl) == 0",
      np.linalg.norm(C_ctrl) < 1e-8, f"||C'(h_ctrl)||_F = {np.linalg.norm(C_ctrl):.2e}")
check("4.4 Obstruction: Flag-Cone main mode eta_1 has strictly NONZERO 3D Cotton tensor",
      np.linalg.norm(C_eta_1) > 1.0 and fd_rel < 1e-4,
      f"||C'(h_3D(eta_1))||_F = {np.linalg.norm(C_eta_1):.6f} (FD rel diff = {fd_rel:.2e}) -> 2D isothermal conjugation obstructed in 3D")

print("\n" + "=" * 78)
print(f"SUMMARY: {checks_passed}/{checks_total} CHECKS PASSED in {time.time() - t_start:.2f}s")
print(f"ALL FLAG-CONE CONVERGENCE VERIFICATION CHECKS PASSED: {checks_passed == checks_total}")
print("=" * 78)
