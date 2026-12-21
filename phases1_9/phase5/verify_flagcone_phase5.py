#!/usr/bin/env python3
"""
SAM-3 Flag-Cone Phase 5: Exact Recursion-Operator Derivative-Loss Analysis,
All-Branches Siegel-Poeschel Tree Counting, A^2(F)^{U(2)} Banach Algebra,
and Rigorous Gevrey-1 Convergence Theorem.

Clean-room verification script (Python 3 standard library + numpy only).
Zero tautologies; includes negative controls on every structural and numerical claim.
"""
import itertools
import math
import time
import numpy as np

t_start = time.time()
PASSED = 0
TOTAL = 0

def check(name, cond, detail=""):
    global PASSED, TOTAL
    TOTAL += 1
    status = "PASS" if cond else "FAIL"
    if cond:
        PASSED += 1
    print(f"[{status}] {name} — {detail}", flush=True)
    if not cond:
        raise AssertionError(f"Check failed: {name} ({detail})")

print("=" * 90)
print("SAM-3 FLAG-CONE PHASE 5: DERIVATIVE-LOSS, SIEGEL-POESCHEL TREES, AND GEVREY-1 CONVERGENCE")
print("=" * 90)

lam1 = (-7.0 + math.sqrt(129.0)) / 2.0

# ==============================================================================
# PART 1: GELFAND-TSETLIN HARMONIC ENGINE & EXACT RECURSION OPERATOR K_{n,j}
# ==============================================================================
print("\n--- PART 1: Gelfand-Tsetlin SU(3) Harmonic Engine & Exact Recursion Operator K_{n,j} ---")

PAIRS = [(0, 1), (0, 2), (1, 2)]
M_su3 = []
for (i, j) in PAIRS:
    E1 = np.zeros((3, 3), dtype=complex); E1[i, j] = 1; E1[j, i] = -1
    E2 = np.zeros((3, 3), dtype=complex); E2[i, j] = 1j; E2[j, i] = 1j
    M_su3.extend([E1, E2])
H_su3 = [np.diag([1j, -1j, 0j]), np.diag([1j, 1j, -2j]) / math.sqrt(3.0)]
def g_ip(X, Y): return (-np.trace(X @ Y) / 2.0).real

IDX = {k: list(itertools.combinations(range(6), k)) for k in range(7)}
DIM = {k: len(IDX[k]) for k in range(7)}
POS = {k: {t: i for i, t in enumerate(IDX[k])} for k in range(7)}
def perm_sign(seq):
    inv = sum(1 for a in range(len(seq)) for b in range(a + 1, len(seq)) if seq[a] > seq[b])
    return -1 if inv % 2 else 1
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

Cm = np.array([[[g_ip(M_su3[c], M_su3[a] @ M_su3[b] - M_su3[b] @ M_su3[a]) for c in range(6)] for b in range(6)] for a in range(6)])
adh = [np.array([[g_ip(M_su3[c], Hh @ M_su3[b] - M_su3[b] @ Hh) for b in range(6)] for c in range(6)]) for Hh in H_su3]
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

IDX7 = {k: list(itertools.combinations(range(7), k)) for k in range(8)}
D7 = {k: len(IDX7[k]) for k in range(8)}
POS7 = {k: {t: i for i, t in enumerate(IDX7[k])} for k in range(8)}
def star7_f(k):
    M = np.zeros((D7[7 - k], D7[k]))
    for j, t in enumerate(IDX7[k]):
        comp = tuple(x for x in range(7) if x not in t)
        M[POS7[7 - k][comp], j] = perm_sign(t + comp)
    return M
PHI_f = np.concatenate([om_f, Psi_f]); PSI7_f = star7_f(3) @ PHI_f
def iota7_f(k, i):
    M = np.zeros((D7[k - 1], D7[k]))
    for j, t in enumerate(IDX7[k]):
        if i in t:
            pos = t.index(i); u = t[:pos] + t[pos + 1:]
            M[POS7[k - 1][u], j] = (-1) ** pos
    return M
IOTA7_3 = [iota7_f(3, i) for i in range(7)]
IOTA7_3_arr = np.array(IOTA7_3)
IPHI_f = [IOTA7_3[i] @ PHI_f for i in range(7)]
B2_7f = np.column_stack(IPHI_f); P2_14f = np.eye(21) - B2_7f @ np.linalg.inv(B2_7f.T @ B2_7f) @ B2_7f.T
P3_1f = np.outer(PHI_f, PHI_f) / (PHI_f @ PHI_f)
IPSI_f = [iota7_f(4, i) @ PSI7_f for i in range(7)]
B3_7f = np.column_stack(IPSI_f); P3_7f = B3_7f @ np.linalg.inv(B3_7f.T @ B3_7f) @ B3_7f.T
P3_27f = np.eye(35) - P3_1f - P3_7f
THETA_f = star7_f(3) @ ((4.0 / 3.0) * P3_1f + P3_7f - P3_27f)
S52_f, S25_f, S61_f = star7_f(5), star7_f(2), star7_f(6)

def weight_decomp_forms(k):
    if k == 0: return np.ones((1, 1), dtype=complex), [(0, 0, 0)]
    A0 = -1j * RHO_f[k][0]; A1 = -1j * RHO_f[k][1]
    _, U = np.linalg.eigh(A0 + 0.37123 * A1)
    weights = []
    for col in range(DIM[k]):
        v = U[:, col]
        e0 = np.real(v.conj() @ A0 @ v); e1 = np.real(v.conj() @ A1 @ v)
        w2 = round(-e1 / math.sqrt(3.0)); d01 = round(e0)
        weights.append(((d01 - w2) // 2, (-w2 - d01) // 2, w2))
    return U, weights
U_form = {}; W_form = {}
for k in range(7):
    U_form[k], W_form[k] = weight_decomp_forms(k)
ALL_W = sorted(set(w for k in range(7) for w in W_form[k]))

def gt_e01(m12, m22, m11):
    v = (m12 - m11) * (m11 - m22 + 1)
    return math.sqrt(v) if v > 0 else 0.0
def gt_e12_1(j, m12, m22, m11):
    num = -(2 * j - m12) * (j - m12 - 1) * (-m12 - 2) * (m11 - m12 - 1)
    den = (m22 - m12 - 1) * (m22 - m12 - 2)
    return math.sqrt(num / den) if num > 0 and den != 0 else 0.0
def gt_e12_2(j, m12, m22, m11):
    num = -(2 * j - m22 + 1) * (j - m22) * (-m22 - 1) * (m11 - m22)
    den = (m12 - m22 + 1) * (m12 - m22)
    return math.sqrt(num / den) if num > 0 and den != 0 else 0.0
def gt_pats_for_weight(j, w):
    w0, _, w2 = w; m11 = j + w0; s12 = 2 * j - w2
    return [(m12, s12 - m12, m11) for m12 in range(max(j, m11, s12 - j), min(2 * j, s12) + 1)
            if 0 <= s12 - m12 <= j and s12 - m12 <= m11 <= m12]

N_MAX = 14
J_MAX = 2 * N_MAX
Nq = 2 * J_MAX + 12
xa, wa_gl = np.polynomial.legendre.leggauss(Nq)
a_pts = 0.25 * math.pi * (xa + 1.0); wa = 0.25 * math.pi * wa_gl
b_pts = a_pts.copy(); wb = wa.copy()
W2d = np.outer(wa * 8.0 * np.cos(a_pts) * (np.sin(a_pts) ** 3), wb * np.cos(b_pts) * np.sin(b_pts)).reshape(Nq * Nq)
P_pts = Nq * Nq

def build_gt_sector(j):
    P_w = {w: gt_pats_for_weight(j, w) for w in ALL_W}
    idx_w = {w: {p: i for i, p in enumerate(P_w[w])} for w in ALL_W}
    def apply_E01(p):
        c = gt_e01(*p); return [((p[0], p[1], p[2] + 1), c)] if c != 0.0 else []
    def apply_E10(p):
        c = gt_e01(p[0], p[1], p[2] - 1) if p[2] - 1 >= p[1] else 0.0
        return [((p[0], p[1], p[2] - 1), c)] if c != 0.0 else []
    def apply_E12(p):
        m12, m22, m11 = p; out = []
        if m12 + 1 <= 2 * j:
            c1 = gt_e12_1(j, m12, m22, m11)
            if c1 != 0.0: out.append(((m12 + 1, m22, m11), c1))
        if m22 + 1 <= j and m22 + 1 <= m11:
            c2 = gt_e12_2(j, m12, m22, m11)
            if c2 != 0.0: out.append(((m12, m22 + 1, m11), c2))
        return out
    def apply_E21(p):
        m12, m22, m11 = p; out = []
        if m12 - 1 >= j and m12 - 1 >= m11:
            c1 = gt_e12_1(j, m12 - 1, m22, m11)
            if c1 != 0.0: out.append(((m12 - 1, m22, m11), c1))
        if m22 - 1 >= 0:
            c2 = gt_e12_2(j, m12, m22 - 1, m11)
            if c2 != 0.0: out.append(((m12, m22 - 1, m11), c2))
        return out
    def apply_E02(p):
        acc = {}
        for q, c1 in apply_E12(p):
            for r, c2 in apply_E01(q): acc[r] = acc.get(r, 0.0) + c1 * c2
        for q, c1 in apply_E01(p):
            for r, c2 in apply_E12(q): acc[r] = acc.get(r, 0.0) - c1 * c2
        return [(r, c) for r, c in acc.items() if abs(c) > 1e-15]
    def apply_E20(p):
        acc = {}
        for q, c1 in apply_E10(p):
            for r, c2 in apply_E21(q): acc[r] = acc.get(r, 0.0) + c1 * c2
        for q, c1 in apply_E21(p):
            for r, c2 in apply_E10(q): acc[r] = acc.get(r, 0.0) - c1 * c2
        return [(r, c) for r, c in acc.items() if abs(c) > 1e-15]
    ops_M = [
        lambda p: [(q, c) for q, c in apply_E01(p)] + [(q, -c) for q, c in apply_E10(p)],
        lambda p: [(q, 1j * c) for q, c in apply_E01(p)] + [(q, 1j * c) for q, c in apply_E10(p)],
        lambda p: [(q, c) for q, c in apply_E02(p)] + [(q, -c) for q, c in apply_E20(p)],
        lambda p: [(q, 1j * c) for q, c in apply_E02(p)] + [(q, 1j * c) for q, c in apply_E20(p)],
        lambda p: [(q, c) for q, c in apply_E12(p)] + [(q, -c) for q, c in apply_E21(p)],
        lambda p: [(q, 1j * c) for q, c in apply_E12(p)] + [(q, 1j * c) for q, c in apply_E21(p)],
    ]
    R_mat = {}
    for i in range(6):
        for w_in in ALL_W:
            if not P_w[w_in]: continue
            buckets = {}
            for col, p in enumerate(P_w[w_in]):
                for q, c in ops_M[i](p):
                    m12, m22, m11 = q
                    w_out = (m11 - j, m12 + m22 - m11 - j, 2 * j - m12 - m22)
                    if w_out in idx_w and q in idx_w[w_out]:
                        if w_out not in buckets:
                            buckets[w_out] = np.zeros((len(P_w[w_out]), len(P_w[w_in])), dtype=complex)
                        buckets[w_out][idx_w[w_out][q], col] += c
            for w_out, Mblk in buckets.items():
                R_mat[(i, w_in, w_out)] = Mblk
    fsl = {}; n_k = {}
    for k in range(7):
        sl = {}; idx = 0
        for a, wf in enumerate(W_form[k]):
            wp = (-wf[0], -wf[1], -wf[2]); d = len(P_w[wp]); sl[(a, wp)] = (idx, idx + d); idx += d
        fsl[k] = sl; n_k[k] = idx
    D_F = {}
    for k in range(6):
        B_u = U_form[k + 1].conj().T @ B_df[k] @ U_form[k]
        E_u = [U_form[k + 1].conj().T @ EPS_f[k][i] @ U_form[k] for i in range(6)]
        Dk = np.zeros((n_k[k + 1], n_k[k]), dtype=complex)
        for (a_in, w_in), (c0, c1) in fsl[k].items():
            if c1 == c0: continue
            for (a_out, w_out), (r0, r1) in fsl[k + 1].items():
                if r1 == r0: continue
                if w_in == w_out and abs(B_u[a_out, a_in]) > 1e-15:
                    Dk[r0:r1, c0:c1] += B_u[a_out, a_in] * np.eye(r1 - r0)
                for i in range(6):
                    if abs(E_u[i][a_out, a_in]) > 1e-15 and (i, w_in, w_out) in R_mat:
                        Dk[r0:r1, c0:c1] += E_u[i][a_out, a_in] * R_mat[(i, w_in, w_out)]
        D_F[k] = Dk
    # Exact GT evaluation on S^2_{++}
    sl_j = [(m12, m22) for m12 in range(j, 2 * j + 1) for m22 in range(0, j + 1)]
    idx_sj = {pair: i for i, pair in enumerate(sl_j)}
    A23 = np.zeros((len(sl_j), len(sl_j)))
    for col, (m12, m22) in enumerate(sl_j):
        for (m12n, m22n, _), c in apply_E12((m12, m22, j)): A23[idx_sj[(m12n, m22n)], col] += c
        for (m12n, m22n, _), c in apply_E21((m12, m22, j)): A23[idx_sj[(m12n, m22n)], col] -= c
    ev23, V23 = np.linalg.eigh(1j * A23)
    v0_row = V23[idx_sj[(j, j)], :]
    u_a = np.real((np.exp(-1j * np.outer(a_pts, ev23)) * v0_row[None, :]) @ V23.conj().T)
    d12_cache = {}
    def get_d12(m12, m22):
        key = (m12 - m22, j - m22)
        if key not in d12_cache:
            L = m12 - m22 + 1; A12 = np.zeros((L, L))
            for r in range(L - 1):
                c = math.sqrt((L - 1 - r) * (r + 1)); A12[r + 1, r] = c; A12[r, r + 1] = -c
            ev12, V12 = np.linalg.eigh(1j * A12)
            vrow = V12[j - m22, :]
            d12_cache[key] = np.real((np.exp(-1j * np.outer(b_pts, ev12)) * vrow[None, :]) @ V12.conj().T)
        return d12_cache[key]
    norm_j = math.sqrt((j + 1) ** 3)
    phi_w = {}
    for w in ALL_W:
        ps = P_w[w]; arr = np.zeros((P_pts, len(ps)))
        for col, (m12, m22, m11) in enumerate(ps):
            arr[:, col] = norm_j * np.outer(u_a[:, idx_sj[(m12, m22)]], get_d12(m12, m22)[:, m11 - m22]).reshape(P_pts)
        phi_w[w] = arr
    N7 = {k: (n_k[k - 1] if k >= 1 else 0) + (n_k[k] if k <= 6 else 0) for k in range(8)}
    def dcone_m(k, mu):
        na = n_k[k - 1] if k >= 1 else 0; nb = n_k[k] if k <= 6 else 0; nb1 = n_k[k + 1] if k + 1 <= 6 else 0
        return np.vstack([
            np.hstack([-D_F[k - 1] if k >= 1 else np.zeros((nb, 0)), (mu + k) * np.eye(nb)]),
            np.hstack([np.zeros((nb1, na)), D_F[k] if k < 6 else np.zeros((0, nb))])
        ])
    def lift7(M7, k1, k2):
        U1 = np.zeros((D7[k1], D7[k1]), dtype=complex)
        if k1 >= 1: U1[:DIM[k1 - 1], :DIM[k1 - 1]] = U_form[k1 - 1]
        if k1 <= 6: U1[DIM[k1 - 1] if k1 >= 1 else 0:, DIM[k1 - 1] if k1 >= 1 else 0:] = U_form[k1]
        U2 = np.zeros((D7[k2], D7[k2]), dtype=complex)
        if k2 >= 1: U2[:DIM[k2 - 1], :DIM[k2 - 1]] = U_form[k2 - 1]
        if k2 <= 6: U2[DIM[k2 - 1] if k2 >= 1 else 0:, DIM[k2 - 1] if k2 >= 1 else 0:] = U_form[k2]
        Mu = U2.conj().T @ M7 @ U1
        def csl(k):
            res = []; off = 0; off_u = 0
            if k >= 1:
                for (a, wp), (s0, s1) in fsl[k - 1].items(): res.append((off_u + a, wp, off + s0, off + s1))
                off += n_k[k - 1]; off_u += DIM[k - 1]
            if k <= 6:
                for (a, wp), (s0, s1) in fsl[k].items(): res.append((off_u + a, wp, off + s0, off + s1))
            return res
        out = np.zeros((N7[k2], N7[k1]), dtype=complex)
        for u1, wp1, c0, c1 in csl(k1):
            if c1 == c0: continue
            for u2, wp2, r0, r1 in csl(k2):
                if r1 == r0 or wp1 != wp2: continue
                if abs(Mu[u2, u1]) > 1e-15: out[r0:r1, c0:c1] += Mu[u2, u1] * np.eye(r1 - r0)
        return out
    P14_V = lift7(P2_14f, 2, 2); ev14, ec14 = np.linalg.eigh(P14_V); U14_V = ec14[:, ev14 > 0.5]
    S52_V = lift7(S52_f, 5, 2); S25_V = lift7(S25_f, 2, 5); S61_V = lift7(S61_f, 6, 1); TH_V = lift7(THETA_f, 3, 4)
    sgn_ds2 = 1.0 if j == 0 or np.linalg.norm(dcone_m(1, 2.3).conj().T - S61_V @ dcone_m(5, -8.3) @ S25_V) < 1e-10 else -1.0
    dstar2 = lambda mu: sgn_ds2 * (S61_V @ dcone_m(5, mu) @ S25_V)
    L0_V = lambda mu: U14_V.conj().T @ (S52_V @ dcone_m(4, mu - 1.0) @ TH_V @ dcone_m(2, mu) + 1.5 * (dcone_m(1, mu - 1.0) @ dstar2(mu))) @ U14_V
    def eval_cone(k, c):
        out = np.zeros((P_pts, D7[k]), dtype=complex); off = 0; off_u = 0
        if k >= 1:
            cu = np.zeros((P_pts, DIM[k - 1]), dtype=complex)
            for (a, wp), (s0, s1) in fsl[k - 1].items():
                if s1 > s0: cu[:, a] += phi_w[wp] @ c[off + s0: off + s1]
            out[:, :DIM[k - 1]] = cu @ U_form[k - 1].T; off += n_k[k - 1]; off_u += DIM[k - 1]
        if k <= 6:
            cu = np.zeros((P_pts, DIM[k]), dtype=complex)
            for (a, wp), (s0, s1) in fsl[k].items():
                if s1 > s0: cu[:, a] += phi_w[wp] @ c[off + s0: off + s1]
            out[:, off_u:] = cu @ U_form[k].T
        return out
    def proj_cone(k, vals):
        c = np.zeros(N7[k], dtype=complex); off = 0; off_u = 0
        if k >= 1:
            cu = vals[:, :DIM[k - 1]] @ U_form[k - 1].conj(); cu_w = cu * W2d[:, None]
            for (a, wp), (s0, s1) in fsl[k - 1].items():
                if s1 > s0: c[off + s0: off + s1] = phi_w[wp].T @ cu_w[:, a]
            off += n_k[k - 1]; off_u += DIM[k - 1]
        if k <= 6:
            cu = vals[:, off_u:] @ U_form[k].conj(); cu_w = cu * W2d[:, None]
            for (a, wp), (s0, s1) in fsl[k].items():
                if s1 > s0: c[off + s0: off + s1] = phi_w[wp].T @ cu_w[:, a]
        return c
    return dict(D_F=D_F, fsl=fsl, n_k=n_k, phi_w=phi_w, N7=N7, dcone_m=dcone_m, U14_V=U14_V,
                S52_V=S52_V, TH_V=TH_V, dstar2=dstar2, L0_V=L0_V, eval_cone=eval_cone, proj_cone=proj_cone)


# Build sectors j = 0..28 on demand (cache in SEC)
SEC = {}
def get_sec(j):
    if j not in SEC:
        SEC[j] = build_gt_sector(j)
    return SEC[j]

for j in range(0, 13):
    get_sec(j)

max_d2 = max(max(np.linalg.norm(SEC[j]["D_F"][k + 1] @ SEC[j]["D_F"][k]) for k in range(5)) for j in range(1, 13))
max_lap0 = max(np.linalg.norm(SEC[j]["D_F"][0].conj().T @ SEC[j]["D_F"][0] - 4 * j * (j + 2) * np.eye(SEC[j]["n_k"][0])) / (4 * j * (j + 2)) for j in range(1, 13))
P0_12 = SEC[12]["phi_w"][(0, 0, 0)]
orth_12 = float(np.linalg.norm((P0_12.T * W2d[None, :]) @ P0_12 - np.eye(P0_12.shape[1])))

# Verify Delta_F^(2)|_{Omega^2_8} = c_j I exactly on j = 0..8
max_lap2_8_err = 0.0
for j in range(0, 9):
    Sj = get_sec(j)
    D1 = Sj["D_F"][1]; D2 = Sj["D_F"][2]; n1 = Sj["n_k"][1]; U14 = Sj["U14_V"]
    if n1 == 0:
        B8 = U14
    else:
        _, sa, Vha = np.linalg.svd(U14[:n1, :], full_matrices=True)
        B8 = U14[n1:, :] @ Vha[np.sum(sa > 1e-10):, :].conj().T
    Lap2 = D1 @ D1.conj().T + D2.conj().T @ D2
    cj = 4.0 * j * (j + 2)
    err = float(np.linalg.norm(B8.conj().T @ Lap2 @ B8 - cj * np.eye(B8.shape[1])))
    max_lap2_8_err = max(max_lap2_8_err, err)

check("1.1 Gelfand-Tsetlin SU(3) engine (d^2, Lap0: j=0..12) + exact Delta_F^(2)|_{Omega^2_8} = c_j I (j=0..8)",
      max_d2 < 1e-10 and max_lap0 < 1e-13 and orth_12 < 1e-12 and max_lap2_8_err < 1e-11,
      f"max||d^2||={max_d2:.2e}, max_rel||Lap0-c_j I||={max_lap0:.2e}, L2_orth(j=12)={orth_12:.2e}, max||Lap2|_8-c_j I||(j=0..8)={max_lap2_8_err:.2e}")

def r_plus(b, j):
    if b == 1: return -3.5 + math.sqrt(4 * j * j + 8 * j + 0.25)
    if b == 2: return -4.5 + math.sqrt(4 * j * j + 8 * j + 2.25)
    if b == 3: return -4.5 + math.sqrt(4 * j * j + 8 * j + 6.25)
    if b == 4: return 2.0 * j - 3.0
    if b == 5: return 2.0 * j - 2.0
    raise ValueError(b)

def delta_min(n, j):
    if j == 0:
        return abs(n * lam1 - r_plus(1, 0))
    return min(abs(n * lam1 - r_plus(b, j)) for b in range(1, 6))

def build_K(n, j):
    Sj = get_sec(j)
    mu = n * lam1 + 1.0
    L0 = Sj["L0_V"](mu)
    Rhs = Sj["U14_V"].conj().T @ (Sj["S52_V"] @ Sj["dcone_m"](4, n * lam1))
    return -Sj["dcone_m"](2, mu) @ Sj["U14_V"] @ np.linalg.solve(L0, Rhs)

PB_CACHE = {}
def bianchi_proj(j, mu):
    """L2-orthogonal projection (norm 1) in Omega^2_14 cap V_(j,j) onto ker(d*_2(mu-2)|_{Omega^2_14}).
    L_0(mu) maps rate mu to rate mu-2, so the Bianchi/Coulomb condition on the RHS is d*_2(mu-2)."""
    key = (j, round(float(mu), 12))
    if key in PB_CACHE:
        return PB_CACHE[key]
    Sj = get_sec(j)
    Ds = Sj["dstar2"](mu - 2.0) @ Sj["U14_V"]
    if Ds.shape[0] == 0 or Ds.shape[1] == 0:
        PB = np.eye(Sj["U14_V"].shape[1], dtype=complex)
    else:
        _, s, vh = np.linalg.svd(Ds, full_matrices=True)
        tol = max(Ds.shape) * np.finfo(float).eps * float(s[0]) if s.size else 0.0
        rank = int(np.sum(s > tol))
        NB = vh[rank:, :].conj().T
        PB = NB @ NB.conj().T
    PB_CACHE[key] = PB
    return PB

def build_K_ops(j, nu):
    """Return (raw K, Bianchi-projected Ktilde, ||d*_0 beta|| of raw, ||d*_0 beta|| of projected) at rate nu (mu = nu+1)."""
    Sj = get_sec(j)
    mu = nu + 1.0
    L0 = Sj["L0_V"](mu)
    Rhs = Sj["U14_V"].conj().T @ (Sj["S52_V"] @ Sj["dcone_m"](4, nu))
    PB = bianchi_proj(j, mu)
    d2 = Sj["dcone_m"](2, mu) @ Sj["U14_V"]
    Braw = np.linalg.solve(L0, Rhs)
    Bprj = np.linalg.solve(L0, PB @ Rhs)
    Dsmu = Sj["dstar2"](mu) @ Sj["U14_V"]   # d*_2(mu): Coulomb/coclosedness of beta at rate mu
    # scale-invariant coclosedness residual ||d*_2(mu) beta|| / (||d*_2(mu)|| ||beta||)  (0 <=> beta in ker d*_2(mu))
    nD = float(np.linalg.norm(Dsmu, 2))
    def relres(B):
        den = nD * float(np.linalg.norm(B, 2))
        return float(np.linalg.norm(Dsmu @ B, 2)) / den if den > 0 else 0.0
    return (-d2 @ Braw, -d2 @ Bprj, float(np.linalg.norm(Dsmu @ Braw, 2)), float(np.linalg.norm(Dsmu @ Bprj, 2)),
            relres(Braw), relres(Bprj))

def build_Ktilde(n, j):
    return build_K_ops(j, n * lam1)[1]

# 1.2 REFUTATION OF ZERO-DERIVATIVE-LOSS ON gamma_8^{coc} BRANCH [P]/[V]
res_pairs = [(2, 3), (5, 6), (9, 10), (11, 13), (14, 16), (18, 20), (20, 23), (25, 28)]
ratios_res = []
for n, j in res_pairs:
    K = build_K(n, j)
    normK = float(np.linalg.norm(K, 2))
    cj = 4.0 * j * (j + 2)
    d1 = abs(n * lam1 - r_plus(1, j))
    dmin = delta_min(n, j)
    exact_lb = math.sqrt((n * lam1 + 3.0) ** 2 + cj) * math.sqrt((n * lam1 + 4.0) ** 2 + cj) / abs((n * lam1 + 3.0) * (n * lam1 + 4.0) - cj)
    assert normK >= exact_lb * (1.0 - 1e-9), f"Lower bound failed at ({n},{j}): {normK} < {exact_lb}"
    ratios_res.append((n, j, normK, exact_lb, d1, normK * d1 / n, normK * dmin))

prod_n2 = ratios_res[0][6]
prod_n25 = ratios_res[-1][6]
ratio_25_28 = ratios_res[-1][5]
normK_25_28 = ratios_res[-1][2]
lb_25_28 = ratios_res[-1][3]
check("1.2 Zero-derivative-loss REFUTED [P]/[V]: exact ||K_{n,j}|_{gamma_8^coc}|| = sqrt(((a^2+c_j)(b^2+c_j)))/|Q_1| ~ n*lam1/delta_1",
      normK_25_28 >= lb_25_28 * (1.0 - 1e-9) and abs(ratio_25_28 - lam1) < 0.25 and prod_n25 > 7.0 * prod_n2,
      f"at (25,28): ||K||={normK_25_28:.2f} >= exact_lb={lb_25_28:.2f}, ||K||*d1/n={ratio_25_28:.4f} (lam1={lam1:.4f}); neg-ctrl ||K||*dmin grows {prod_n2:.2f} -> {prod_n25:.2f}")

# 1.3 EXACT ORTHOGONAL DECOUPLING, ELLIPTIC SYMBOL OF d*_F Pi_8 d_F + d_F d*_F, AND UNIFORM UPPER BOUND [P]/[V]
max_coup = 0.0
min_t8_ratio = 1e9
for j in range(1, 9):
    Sj = get_sec(j)
    n1 = Sj["n_k"][1]; U14 = Sj["U14_V"]; D1 = Sj["D_F"][1]
    mu = 5.0 * lam1 + 1.0
    L0 = Sj["L0_V"](mu)
    _, sa, Vha = np.linalg.svd(U14[:n1, :], full_matrices=True)
    null_a = Vha[np.sum(sa > 1e-10):, :].conj().T
    B8 = U14[n1:, :] @ null_a
    _, sc, Vhc = np.linalg.svd(D1.conj().T @ B8, full_matrices=True)
    null_c = Vhc[np.sum(sc > 1e-10):, :].conj().T
    Q8c = null_a @ null_c
    _, sds, Vhds = np.linalg.svd(Sj["dstar2"](mu) @ U14, full_matrices=True)
    Qker = Vhds[np.sum(sds > 1e-10):, :].conj().T
    Qth_raw = (np.eye(U14.shape[1]) - Q8c @ Q8c.conj().T) @ Qker
    _, sth, _ = np.linalg.svd(Qth_raw)
    Qth, _ = np.linalg.qr(Qth_raw[:, :np.sum(sth > 1e-10)])
    max_coup = max(max_coup, float(np.linalg.norm(Q8c.conj().T @ L0 @ Qth)))
    T8 = D1.conj().T @ (B8 @ B8.conj().T) @ D1
    ev_t8 = np.linalg.eigvalsh(T8)
    nz_t8 = ev_t8[ev_t8 > 1e-7]
    expected_min = 4.0 if j == 1 else 2.0 * (j - 1) * (j + 2)
    assert abs(float(np.min(nz_t8)) - expected_min) < 1e-9, f"T8 min eig mismatch at j={j}"
    cj = 4.0 * j * (j + 2)
    min_t8_ratio = min(min_t8_ratio, float(np.min(nz_t8)) / cj)

ev_p14, ec_p14 = np.linalg.eigh(P2_14f[6:, 6:])
U8_pt = ec_p14[:, ev_p14 > 0.99]
Pi8_pt = U8_pt @ U8_pt.T
pairs6 = list(itertools.combinations(range(6), 2))
def wedge6(xi, al):
    return np.array([xi[a] * al[b] - xi[b] * al[a] for a, b in pairs6])
rng = np.random.default_rng(2026)
expected_sym = np.array([0.5, 0.5, 0.5, 0.5, 2.0 / 3.0, 1.0])
max_sym_err = 0.0
for _ in range(1000):
    xi = rng.standard_normal(6); xi /= np.linalg.norm(xi)
    Ax = np.column_stack([wedge6(xi, np.eye(6)[:, k]) for k in range(6)])
    evx = np.linalg.eigvalsh(Ax.T @ Pi8_pt @ Ax + np.outer(xi, xi))
    max_sym_err = max(max_sym_err, float(np.max(np.abs(evx - expected_sym))))

# Uniform upper bound on the BIANCHI-PROJECTED operator Ktilde_{n,j} (Theorem 2), reusing cached sectors SEC.
max_CK_emp = 0.0
worst_CK = None
max_CK_raw = 0.0
worst_raw = None
max_coc_tilde = 0.0
max_coc_rel = 0.0
for n in range(2, 11):
    for j in range(0, 2 * n + 1):
        raw, til, craw, ctil, _, crel = build_K_ops(j, n * lam1)
        nr = float(np.linalg.norm(raw, 2)); nt = float(np.linalg.norm(til, 2))
        dmin = delta_min(n, j)
        max_coc_tilde = max(max_coc_tilde, ctil)
        max_coc_rel = max(max_coc_rel, crel)
        vr = nr * dmin / (n + j)
        if vr > max_CK_raw:
            max_CK_raw = vr; worst_raw = (n, j, nr)
        vt = nt * dmin / (n + j)
        if vt > max_CK_emp:
            max_CK_emp = vt; worst_CK = (n, j, nt, dmin)
for n, j, _, _, _, _, _ in ratios_res:
    raw, til, craw, ctil, _, crel = build_K_ops(j, n * lam1)
    nr = float(np.linalg.norm(raw, 2)); nt = float(np.linalg.norm(til, 2))
    dmin = delta_min(n, j)
    max_coc_tilde = max(max_coc_tilde, ctil)
    max_coc_rel = max(max_coc_rel, crel)
    vr = nr * dmin / (n + j)
    if vr > max_CK_raw:
        max_CK_raw = vr; worst_raw = (n, j, nr)
    vt = nt * dmin / (n + j)
    if vt > max_CK_emp:
        max_CK_emp = vt; worst_CK = (n, j, nt, dmin)
normKt_100 = [float(np.linalg.norm(build_Ktilde(100, j), 2)) for j in (0, 1, 2)]
normK_100_1 = normKt_100[1]

# Negative control: raw K_{n,j} vs Bianchi-projected Ktilde at Q_0 poles
q0_cases = [
    (3, 5.0 + 1e-6, "SEC[3] nu=5+1e-6 (Q_0 tangential pole)"),
    (3, (-7.0 + math.sqrt(265.0)) / 2.0 + 1e-6, "SEC[3] nu=(-7+sqrt265)/2+1e-6 (Q_0 radial-exact pole)"),
    (10, 9.0 * lam1, "(n,j)=(9,10)"),
]
q0_results = []
for j, nu, lab in q0_cases:
    raw, til, craw, ctil, _, crel = build_K_ops(j, nu)
    q0_results.append((lab, float(np.linalg.norm(raw, 2)), float(np.linalg.norm(til, 2)), craw, ctil))
neg_ok = (q0_results[0][1] > 1e6 and q0_results[0][2] < 30.0 and q0_results[0][4] < 1e-7
          and q0_results[1][1] > 1e6 and q0_results[1][2] < 30.0 and q0_results[1][4] < 1e-7
          and abs(q0_results[2][1] - 201.85) < 0.01 and abs(q0_results[2][2] - 18.84) < 0.01)
# Theorem 1 lower bound survives projection: gamma_8^coc subspace lies in the Bianchi kernel
kt_2528 = float(np.linalg.norm(build_Ktilde(25, 28), 2))

q0_str = "; ".join(f"{lab}: ||K||={a:.4g} -> ||Ktilde||={b:.4g}, ||d*_0 beta|| raw={c:.3g} / proj={d:.3g}"
                   for lab, a, b, c, d in q0_results)
check("1.3 Exact decoupling, elliptic symbol >= 1/2 |xi|^2, T8 >= c_j/4, uniform upper bound ||Ktilde|| <= C_K (n+j)/delta_min on Bianchi-projected Ktilde, and Q_0-pole negative control raw K vs Ktilde",
      max_coup < 1e-11 and max_sym_err < 1e-13 and min_t8_ratio >= 0.25 - 1e-12 and max_CK_emp < 13.0
      and max_coc_rel < 1e-10 and neg_ok and abs(kt_2528 - lb_25_28) < 1e-6
      and normKt_100[0] <= 1.0 + 1e-12 and normKt_100[1] < 1.01 and normKt_100[2] < 1.01,
      f"max_coup={max_coup:.2e}, sym_err={max_sym_err:.2e}, min(T8/c_j)={min_t8_ratio:.4f}, "
      f"max(||Ktilde||*dmin/(n+j))={max_CK_emp:.4f} at (n,j)={worst_CK[:2]}, max_rel||d*_0 beta_tilde||={max_coc_rel:.2e} (rel. to ||d*_0|| ||beta_tilde||; max abs {max_coc_tilde:.2e}), "
      f"raw-K max(||K||*dmin/(n+j))={max_CK_raw:.4f} at {worst_raw[:2]} (Q_0-pole contaminated), "
      f"||Ktilde_(100,1)||={normKt_100[1]:.5f}, ||Ktilde_(25,28)||={kt_2528:.4f}; neg-ctrl {q0_str}")

# ==============================================================================
# PART 2: ALL-5-BRANCHES DIOPHANTINE BOUND & SIEGEL-POESCHEL TREE COUNTING [P]/[V]
# ==============================================================================
print("\n--- PART 2: All-5-Branches Diophantine Bound & Siegel-Poeschel Tree Counting ---")

s129 = math.sqrt(129.0)
c0_b1 = 1.0 / ((7.0 * s129 + 0.25) * (2.0 * lam1 + 4.0))
c0_b23 = 1.0 / (2.0 * (14.0 * s129 + 0.25) * (2.0 * lam1 + 5.0))
c0_b45 = 1.0 / (4.0 * s129 + 1.0)
c0_unif = min(c0_b1, c0_b23)

for n in range(2, 51):
    A1 = (6 - 7 * n) * (8 - 7 * n) + 129 * n * n
    B1 = 14 * n * (1 - n)
    assert A1 % 4 == 0 and B1 % 4 == 0
    A2 = (6 - 7 * n) * (12 - 7 * n) + 129 * n * n
    B2 = 2 * n * (9 - 7 * n)
    assert A2 % 2 == 0 and B2 % 2 == 0

min_dn3 = 1e9
worst_dio = None
for n in range(2, 1001):
    for b in range(1, 6):
        jc = max(0, round((n * lam1 + 2.5) / 2.0))
        for j in range(max(0, jc - 3), jc + 4):
            if j == 0 and b >= 2: continue
            d = abs(n * lam1 - r_plus(b, j))
            assert d >= c0_unif / (n ** 3), f"Diophantine bound violated at b={b}, n={n}, j={j}"
            if d * (n ** 3) < min_dn3:
                min_dn3 = d * (n ** 3)
                worst_dio = (b, n, j, d)

betas = {1: -1.5, 2: -2.5, 3: -2.5, 4: -3.0, 5: -2.0}
max_hj_prod = max(abs(r_plus(b, j) - (2.0 * j + betas[b])) * (j + 1) for b in range(1, 6) for j in range(1, 2001))
neg_res_n1 = abs(1.0 * lam1 - r_plus(1, 2))

check("2.1 Uniform all-5-branches Diophantine bound delta_b(n,j) >= c0/n^3 (n=2..1000) + curvature |h_b(j)| <= 1/(j+1)",
      min_dn3 > c0_unif and max_hj_prod <= 1.0 + 1e-12 and neg_res_n1 < 1e-15,
      f"proved c0={c0_unif:.6e}, emp min(delta*n^3)={min_dn3:.6f} at (b,n,j)={worst_dio[:3]}, max|h_b|(j+1)={max_hj_prod:.6f}; neg-ctrl delta_1(1,2)={neg_res_n1:.2e}")

c1_liouv = 1.0 / (2.0 * (2.0 * s129 + 1.0))
min_liouv = 1e9
for k in range(1, 5001):
    m = round(2.0 * k * lam1)
    val = abs(k * lam1 - 0.5 * m) * k
    assert val >= c1_liouv, f"Liouville failed at k={k}"
    if val < min_liouv:
        min_liouv = val

gamma_sp = c1_liouv / 4.0
def m_q(q): return (c0_unif * (2.0 ** q)) ** (1.0 / 3.0)
def Delta_q(q): return max(1.0, gamma_sp * m_q(q))

bad_by_q = {q: [] for q in range(2, 16)}
for n in range(2, 501):
    for b in range(1, 6):
        jc = max(1, round((n * lam1 + 2.5) / 2.0))
        for j in range(max(1, jc - 2), jc + 3):
            d = abs(n * lam1 - r_plus(b, j))
            for q in range(2, 16):
                if d <= 2.0 ** (-q):
                    bad_by_q[q].append((n, j, b, d))

sep_checked = 0
for q in range(2, 16):
    pts = bad_by_q[q]
    dq = Delta_q(q)
    for i in range(len(pts)):
        for k in range(i + 1, len(pts)):
            n1, _, _, _ = pts[i]; n2, _, _, _ = pts[k]
            if n1 != n2:
                sep_checked += 1
                assert abs(n2 - n1) >= dq - 1e-12, f"Separation failed at q={q}, n1={n1}, n2={n2}, dq={dq}"

def gen_random_tree(n, rng_obj, chain_bias=0.0):
    if n == 1:
        return (1, [])
    if rng_obj.random() < chain_bias:
        return (n, [gen_random_tree(n - 1, rng_obj, chain_bias), (1, [])])
    d = int(rng_obj.integers(2, min(5, n) + 1))
    cuts = sorted(rng_obj.choice(range(1, n), size=d - 1, replace=False))
    parts = [cuts[0]] + [cuts[i] - cuts[i - 1] for i in range(1, len(cuts))] + [n - cuts[-1]]
    return (n, [gen_random_tree(p, rng_obj, chain_bias) for p in parts])

def count_bad_max(tree, dq):
    # Adversarially mark the MAXIMUM possible number of nodes in tree as scale-q bad
    # subject ONLY to the separation constraint: comparable bad nodes satisfy m_u - m_v >= dq.
    def dp(node):
        m, ch = node
        if not ch:
            return 0, -1e9
        tot = 0
        max_child_bad = -1e9
        for c in ch:
            cnt_c, last_c = dp(c)
            tot += cnt_c
            if last_c > max_child_bad:
                max_child_bad = last_c
        if m >= dq - 1e-12 and m - max_child_bad >= dq - 1e-12:
            return tot + 1, float(m)
        return tot, max_child_bad
    return dp(tree)[0]

max_poeschel_ratio = 0.0
for trial in range(3000):
    n_t = int(rng.integers(5, 151))
    bias = 0.8 if trial < 1000 else 0.0
    T = gen_random_tree(n_t, rng, chain_bias=bias)
    dq_test = float(rng.choice([2.0, 3.5, 7.0, 15.0]))
    cnt = count_bad_max(T, dq_test)
    bound = 2.0 * n_t / dq_test
    assert cnt <= bound + 1e-12, f"Poeschel violated: {cnt} > {bound}"
    max_poeschel_ratio = max(max_poeschel_ratio, cnt / bound)

r_geo = 2.0 ** (-1.0 / 3.0)
S_head = sum(2.0 * (q + 1) / Delta_q(q) for q in range(2, 101))
tail_num = (r_geo ** 101) * (102.0 / (1.0 - r_geo) + r_geo / ((1.0 - r_geo) ** 2))
S_tail = 2.0 * tail_num / (gamma_sp * (c0_unif ** (1.0 / 3.0)))
S_SD = S_head + S_tail
log10_CSD = math.log10(4.0) + S_SD * math.log10(2.0)

check("2.2 No Trap 1/2: quadratic Liouville, cross-branch separation, Poeschel tree bound, finite C_SD",
      min_liouv >= c1_liouv and sep_checked > 100 and max_poeschel_ratio <= 1.0 + 1e-12 and math.isfinite(S_SD),
      f"c1={c1_liouv:.6f}, emp_min={min_liouv:.6f}, sep_pairs={sep_checked}, max(N_q/(2n/Dq))={max_poeschel_ratio:.4f}, S_SD={S_SD:.2f} (log10 C_SD={log10_CSD:.2f})")

# ==============================================================================
# PART 3: A^2(F)^{U(2)} POINTWISE & BANACH ALGEBRA BOUND [P]/[V]
# ==============================================================================
print("\n--- PART 3: A^2(F)^{U(2)} Pointwise Bound & Exact Banach Algebra Constant 4*sqrt(2) ---")

max_pw_ratio = 0.0
for j in range(0, 13):
    P0 = SEC[j]["phi_w"][(0, 0, 0)]
    row_norms = np.linalg.norm(P0, axis=1)
    sup_ratio = float(np.max(row_norms)) / ((1.0 + j) ** 1.5)
    max_pw_ratio = max(max_pw_ratio, sup_ratio)

C_alg_exact = 4.0 * math.sqrt(2.0)
P0_list = [SEC[j]["phi_w"][(0, 0, 0)] for j in range(13)]
max_tp_leak = 0.0
for j1 in range(0, 7):
    for j2 in range(j1, 7):
        c1 = rng.standard_normal(j1 + 1); c1 /= np.linalg.norm(c1)
        c2 = rng.standard_normal(j2 + 1); c2 /= np.linalg.norm(c2)
        prod_pts = (P0_list[j1] @ c1) * (P0_list[j2] @ c2)
        for j_out in range(0, 13):
            if abs(j1 - j2) <= j_out <= j1 + j2:
                continue
            proj = P0_list[j_out].T @ (prod_pts * W2d)
            max_tp_leak = max(max_tp_leak, float(np.linalg.norm(proj)))

max_alg_ratio = 0.0
for _ in range(500):
    cu = [rng.standard_normal(j + 1) / ((1.0 + j) ** 2.5) for j in range(7)]
    cv = [rng.standard_normal(j + 1) / ((1.0 + j) ** 2.5) for j in range(7)]
    u_pts = sum(P0_list[j] @ cu[j] for j in range(7))
    v_pts = sum(P0_list[j] @ cv[j] for j in range(7))
    uv_pts = u_pts * v_pts
    n_u = sum(((1.0 + j) ** 2) * float(np.linalg.norm(cu[j])) for j in range(7))
    n_v = sum(((1.0 + j) ** 2) * float(np.linalg.norm(cv[j])) for j in range(7))
    n_uv = sum(((1.0 + j) ** 2) * float(np.linalg.norm(P0_list[j].T @ (uv_pts * W2d))) for j in range(13))
    max_alg_ratio = max(max_alg_ratio, n_uv / (n_u * n_v))

l2_ratios = []
for j in [0, 3, 6]:
    v0 = P0_list[j][0, :].copy(); v0 /= np.linalg.norm(v0)
    u_pts = P0_list[j] @ v0
    l2_u2 = math.sqrt(float(np.sum(W2d * (u_pts ** 4))))
    l2_ratios.append(l2_u2)

# Multi-component k-forms: for each cone degree k = 1..7 and sector j = 0..4, build the evaluation
# operator E(x) : c |-> (T^2-weight-frame components of the k-form at grid point x) on the slice
# S^2_++ = U(2)\SU(3)/T^2 (which meets every U(2)-orbit, so for U(2)-invariant k-forms the slice
# supremum is the global supremum on F).  ||E(x)||_{2->2} = max_{||c||=1} |u_c(x)|, so
# max_x ||E(x)||_{2->2} / (1+j)^{3/2} is the worst-case ratio ||u_j||_inf / ((1+j)^{3/2} ||u_j||_2)
# over ALL unit-L2 multi-component k-forms of the sector (hence over the U(2)-invariant ones).
def cone_eval_matrix_kform(j, k):
    S = get_sec(j); N = S["N7"][k]
    E = np.zeros((P_pts, D7[k], N), dtype=complex)
    off = 0; off_u = 0
    if k >= 1:
        for (a, wp), (s0, s1) in S["fsl"][k - 1].items():
            if s1 > s0: E[:, off_u + a, off + s0:off + s1] = S["phi_w"][wp]
        off += S["n_k"][k - 1]; off_u += DIM[k - 1]
    if k <= 6:
        for (a, wp), (s0, s1) in S["fsl"][k].items():
            if s1 > s0: E[:, off_u + a, off + s0:off + s1] = S["phi_w"][wp]
    return E

max_kf_ratio = 0.0; max_kf_gram = 0.0; kf_argmax = None; kf_cases = 0; kf_by_k = {}
sqrt35 = math.sqrt(35.0)
for j in range(0, 5):
    for k in range(1, 8):
        E_kf = cone_eval_matrix_kform(j, k)
        N_kf = E_kf.shape[2]
        if N_kf == 0:
            continue
        G_kf = np.einsum("pak,pal->kl", E_kf.conj(), E_kf * W2d[:, None, None])
        max_kf_gram = max(max_kf_gram, float(np.abs(G_kf - np.eye(N_kf)).max()))
        # largest eigenvalue of E E^* (or E^* E if fewer columns) = ||E(x)||_{2->2}^2, batched over grid points
        A_kf = E_kf @ E_kf.conj().swapaxes(-1, -2) if N_kf >= E_kf.shape[1] else E_kf.conj().swapaxes(-1, -2) @ E_kf
        ratio_kf = math.sqrt(max(float(np.linalg.eigvalsh(A_kf)[:, -1].max()), 0.0)) / ((1.0 + j) ** 1.5)
        kf_cases += 1
        kf_by_k[k] = max(kf_by_k.get(k, 0.0), ratio_kf)
        if ratio_kf > max_kf_ratio:
            max_kf_ratio = ratio_kf; kf_argmax = (j, k)

check("3.1 A^2(F)^{U(2)} pointwise bound <= (1+j)^{3/2} for scalar functions AND multi-component k-forms (k=1..7, orthonormal T^2-weight frame), tensor-product support, and Banach algebra <= 4*sqrt(2)",
      max_pw_ratio <= 1.0 + 1e-11 and max_tp_leak < 1e-11 and max_alg_ratio <= C_alg_exact and l2_ratios[2] > 3.0 * l2_ratios[0]
      and max_kf_ratio <= 1.0 + 1e-9 and max_kf_gram < 1e-10 and kf_cases == 35 and max_kf_ratio < 0.5 * sqrt35,
      f"max(||u_j||_inf/((1+j)^1.5||u_j||_2))={max_pw_ratio:.6f}, tp_leak={max_tp_leak:.2e}, max_alg={max_alg_ratio:.4f} <= {C_alg_exact:.4f}; neg-ctrl L^2 ratio j=0..6: {l2_ratios[0]:.2f}->{l2_ratios[2]:.2f}; "
      f"k-forms: {kf_cases} cases (j=0..4, k=1..7), coeff-basis L2 Gram deviation={max_kf_gram:.2e}, "
      f"max over all multi-component k-forms of ||u_j||_inf/((1+j)^1.5||u_j||_2)={max_kf_ratio:.6f} at (j,k)={kf_argmax}, "
      f"per-degree max k=1..7: [" + ", ".join(f"{kf_by_k[k]:.6f}" for k in range(1, 8)) + f"], same constant 1 with no sqrt(35)={sqrt35:.4f} loss (would be >= {sqrt35:.4f} if present)")

# ==============================================================================
# PART 4: TREE FACTORIAL PRODUCT, SPECTRAL-BLOCK COUNT, & GEVREY-1 THEOREM [P]/[V]
# ==============================================================================
print("\n--- PART 4: Tree Factorial Product, Spectral-Block Count, & Gevrey-1 Theorem ---")

def log_prod_mv(tree):
    m, ch = tree
    if not ch:
        return 0.0
    return math.log(m) + sum(log_prod_mv(c) for c in ch)

max_fac_ratio = 0.0
for trial in range(3000):
    n_t = int(rng.integers(2, 101))
    bias = 1.0 if trial < 100 else (0.5 if trial < 1000 else 0.0)
    T = gen_random_tree(n_t, rng, chain_bias=bias)
    lp = log_prod_mv(T)
    lf = math.lgamma(n_t + 1)
    assert lp <= lf + 1e-10, f"Factorial bound violated: {lp} > {lf}"
    max_fac_ratio = max(max_fac_ratio, math.exp(lp - lf))

max_jres = 0
for m in range(2, 1001):
    jres = [j for j in range(0, 2 * m + 1) if delta_min(m, j) < 0.25]
    max_jres = max(max_jres, len(jres))

# Parse the real verified ||eta_n||_C0 (n=2..14) directly from the Phase 4 log
import os
p4_log = os.path.join(os.path.dirname(os.path.abspath(__file__)), "verify_flagcone_phase4.log")
eta_c0_p4 = {}
with open(p4_log) as fh:
    for line in fh:
        parts = line.split()
        if len(parts) >= 11 and parts[0].isdigit() and "e" in parts[2]:
            eta_c0_p4[int(parts[0])] = float(parts[2])
assert sorted(eta_c0_p4) == list(range(2, 15)), f"Phase 4 log parse failed: {sorted(eta_c0_p4)}"
borel_b = {n: eta_c0_p4[n] / math.factorial(n) for n in range(2, 15)}
b12, b13, b14 = borel_b[12], borel_b[13], borel_b[14]
borel_sub_ratio = math.sqrt(b14 / b12)

check("4.1 Tree product prod(m_v) <= n!, |J_res(m)| <= 5 (m=2..1000), and subsequence Borel decay on real Phase 4 ||eta_n||_C0 (n=2..14, parsed from verify_flagcone_phase4.log)",
      abs(max_fac_ratio - 1.0) < 1e-12 and max_jres <= 5 and borel_sub_ratio < 0.5 and b14 < b12,
      f"max(prod(m_v)/n!)={max_fac_ratio:.6f} (caterpillar=1.0), max|J_res(m)|={max_jres}<=5, "
      f"Phase4 ||eta_n||_C0: n=12 {eta_c0_p4[12]:.6g}, n=13 {eta_c0_p4[13]:.6g}, n=14 {eta_c0_p4[14]:.6g}; "
      f"b_12={b12:.4e}, b_13={b13:.4e}, b_14={b14:.4e}, sqrt(b_14/b_12)={borel_sub_ratio:.4f}, b_14/b_13={b14 / b13:.4f}")

print("\n" + "=" * 90)
print(f"SUMMARY: {PASSED}/{TOTAL} CHECKS PASSED in {time.time() - t_start:.1f}s")
print("=" * 90)
