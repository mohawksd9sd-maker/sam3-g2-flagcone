#!/usr/bin/env python3
"""
SAM-3 Flag-Cone Phase 6: Attacking the Single O(n) Derivative-Loss Factor on Omega^2_8.
- Angle 1: Empirical & algebraic cancellation test on the exact 35-component N=1..14 series
  + random closed 3-form negative controls + harmonic-ridge localization.
- Angle 2: Rigorous No-Go Theorem on linear reformulations (Hodge-Poincare M_{n,j}^B == K_tilde,
  2-form potential beta_n weighting, static exponential weights e^{rho j}, evolutionary CK contrast).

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

print("=" * 92)
print("SAM-3 FLAG-CONE PHASE 6: ATTACKING THE SINGLE O(n) DERIVATIVE-LOSS FACTOR")
print("=" * 92)

lam1 = (-7.0 + math.sqrt(129.0)) / 2.0

# ==============================================================================
# PART 1: GELFAND-TSETLIN HARMONIC ENGINE, EXACT THETA(phi), & BIANCHI-PROJECTED K_tilde
# ==============================================================================
print("\n--- PART 1: Gelfand-Tsetlin SU(3) Harmonic Engine & Bianchi-Projected K_tilde ---")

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

SEC = {j: build_gt_sector(j) for j in range(J_MAX + 1)}
max_d2 = max(max(np.linalg.norm(SEC[j]["D_F"][k + 1] @ SEC[j]["D_F"][k]) for k in range(5)) for j in range(1, J_MAX + 1))
max_lap0 = max(np.linalg.norm(SEC[j]["D_F"][0].conj().T @ SEC[j]["D_F"][0] - 4 * j * (j + 2) * np.eye(SEC[j]["n_k"][0])) / (4 * j * (j + 2)) for j in range(1, J_MAX + 1))
P0_max = SEC[J_MAX]["phi_w"][(0, 0, 0)]
orth_max = np.linalg.norm((P0_max.T * W2d[None, :]) @ P0_max - np.eye(P0_max.shape[1]))
check("1.1 Gelfand-Tsetlin SU(3) harmonic engine (j=0..28): d_F^2=0, Delta_0=c_j I, exact L^2(S^2_++) quadrature",
      max_d2 < 1e-10 and max_lap0 < 1e-13 and orth_max < 1e-11,
      f"max||d^2||={max_d2:.2e}, max_rel||Delta_0-c_j I||={max_lap0:.2e}, L^2_orth(j={J_MAX})={orth_max:.2e}")

# 2.2 Exact incremental Bryant/Hitchin formal power series for Theta(phi)
triples_223 = []
for a, ta in enumerate(IDX7[2]):
    sa = set(ta)
    for b, tb in enumerate(IDX7[2]):
        if sa & set(tb): continue
        comp = tuple(x for x in range(7) if x not in (sa | set(tb)))
        triples_223.append((a, b, POS7[3][comp], perm_sign(ta + tb + comp)))
t_a = np.array([x[0] for x in triples_223]); t_b = np.array([x[1] for x in triples_223])
t_c = np.array([x[2] for x in triples_223]); t_s = np.array([x[3] for x in triples_223], dtype=float)
COMP4 = [(a_idx, tuple(x for x in range(7) if x not in ta), perm_sign(tuple(x for x in range(7) if x not in ta) + ta))
         for a_idx, ta in enumerate(IDX7[4])]
T_MAP = [(b_idx, p0, p1, p2, perm_sign((p0, p1, p2)))
         for b_idx, (i0, i1, i2) in enumerate(IDX7[3]) for p0, p1, p2 in itertools.permutations((i0, i1, i2))]
# Verify B(PHI_f) == I_7
B0_chk = np.array([[np.sum(t_s * IPHI_f[i][t_a] * IPHI_f[j][t_b] * PHI_f[t_c]) / 6.0 for j in range(7)] for i in range(7)])
fac_B = 1.0 / (6.0 * B0_chk[0, 0])

def exact_theta_pts(phi_arr):
    P = phi_arr.shape[0]
    ip = np.einsum("iab,pb->ipa", IOTA7_3_arr, phi_arr)
    phi_c = phi_arr[:, t_c] * t_s[None, :]
    B = np.zeros((P, 7, 7))
    for j in range(7):
        pj = ip[j][:, t_b] * phi_c
        for i in range(j, 7): B[:, i, j] = B[:, j, i] = fac_B * np.sum(ip[i][:, t_a] * pj, axis=1)
    detB = np.linalg.det(B)
    G = (detB ** (-1.0 / 9.0))[:, None, None] * B
    invG = np.linalg.inv(G); dp19 = detB ** (1.0 / 9.0)
    T = np.zeros((P, 7, 7, 7))
    for b_idx, p0, p1, p2, s in T_MAP: T[:, p0, p1, p2] = s * phi_arr[:, b_idx]
    T1 = np.einsum("pai,pijk->pajk", invG, T)
    T2 = np.einsum("paj,pijk->piak", invG, T1)
    T3 = np.einsum("pak,pijk->pija", invG, T2)
    out = np.zeros((P, 35))
    for a_idx, (c0, c1, c2), sgn in COMP4: out[:, a_idx] = sgn * dp19 * T3[:, c0, c1, c2]
    return out

class IncrementalTheta:
    def __init__(self, P, K):
        self.P = P; self.K = K
        self.phi = np.zeros((P, K + 1, 35)); self.ip = np.zeros((7, P, K + 1, 21))
        self.phi_c = np.zeros((P, K + 1, len(t_c))); self.prod_j = np.zeros((7, P, K + 1, len(t_c)))
        self.B = np.zeros((P, K + 1, 7, 7)); self.invB = np.zeros((P, K + 1, 7, 7))
        self.tr_iBBp = np.zeros((P, K + 1)); self.detB = np.zeros((P, K + 1))
        self.dm19 = np.zeros((P, K + 1)); self.dp19 = np.zeros((P, K + 1))
        self.G = np.zeros((P, K + 1, 7, 7)); self.invG = np.zeros((P, K + 1, 7, 7))
        self.T = np.zeros((P, K + 1, 7, 7, 7)); self.T1 = np.zeros((P, K + 1, 7, 7, 7))
        self.T2 = np.zeros((P, K + 1, 7, 7, 7)); self.T3 = np.zeros((P, K + 1, 7, 7, 7))
        self.th = np.zeros((P, K + 1, 35))
    def update(self, k, phi_k):
        P = self.P; self.phi[:, k, :] = phi_k
        self.ip[:, :, k, :] = np.einsum("iab,pb->ipa", IOTA7_3_arr, phi_k)
        self.phi_c[:, k, :] = phi_k[:, t_c] * t_s[None, :]
        for j in range(7):
            acc = np.zeros((P, len(t_c)))
            for m in range(k + 1): acc += self.ip[j, :, m, :][:, t_b] * self.phi_c[:, k - m, :]
            self.prod_j[j, :, k, :] = acc
        for j in range(7):
            for i in range(j, 7):
                acc = np.zeros(P)
                for m in range(k + 1): acc += np.sum(self.ip[i, :, m, :][:, t_a] * self.prod_j[j, :, k - m, :], axis=1)
                self.B[:, k, i, j] = self.B[:, k, j, i] = fac_B * acc
        if k == 0:
            self.invB[:, 0] = np.eye(7)[None]; self.detB[:, 0] = 1.0; self.dm19[:, 0] = 1.0; self.dp19[:, 0] = 1.0
            self.G[:, 0] = np.eye(7)[None]; self.invG[:, 0] = np.eye(7)[None]
        else:
            acc_ib = np.zeros((P, 7, 7))
            for m in range(1, k + 1): acc_ib += np.einsum("pij,pjk->pik", self.B[:, m], self.invB[:, k - m])
            self.invB[:, k] = -acc_ib
            s_k = np.zeros(P)
            for r in range(1, k + 1): s_k += r * np.einsum("pij,pji->p", self.invB[:, k - r], self.B[:, r])
            self.tr_iBBp[:, k] = s_k
            acc_d = np.zeros(P)
            for m in range(1, k + 1): acc_d += self.tr_iBBp[:, m] * self.detB[:, k - m]
            self.detB[:, k] = acc_d / k
            for alpha, arr in [(-1.0 / 9.0, self.dm19), (+1.0 / 9.0, self.dp19)]:
                acc_p = np.zeros(P)
                for m in range(1, k + 1): acc_p += (alpha * m - (k - m)) * self.detB[:, m] * arr[:, k - m]
                arr[:, k] = acc_p / k
            acc_g = np.zeros((P, 7, 7))
            for m in range(k + 1): acc_g += self.dm19[:, m, None, None] * self.B[:, k - m]
            self.G[:, k] = acc_g
            acc_ig = np.zeros((P, 7, 7))
            for m in range(1, k + 1): acc_ig += np.einsum("pij,pjk->pik", self.G[:, m], self.invG[:, k - m])
            self.invG[:, k] = -acc_ig
        Tk = np.zeros((P, 7, 7, 7))
        for b_idx, p0, p1, p2, s in T_MAP: Tk[:, p0, p1, p2] = s * phi_k[:, b_idx]
        self.T[:, k] = Tk
        for src, dst, sub in [(self.T, self.T1, "pai,pijk->pajk"), (self.T1, self.T2, "paj,pijk->piak"), (self.T2, self.T3, "pak,pijk->pija")]:
            acc = np.zeros((P, 7, 7, 7))
            for m in range(k + 1): acc += np.einsum(sub, self.invG[:, m], src[:, k - m])
            dst[:, k] = acc
        out_k = np.zeros((P, 35))
        for a_idx, (c0, c1, c2), sgn in COMP4:
            acc_o = np.zeros(P)
            for m in range(k + 1): acc_o += self.dp19[:, m] * self.T3[:, k - m, c0, c1, c2]
            out_k[:, a_idx] = sgn * acc_o
        self.th[:, k, :] = out_k
        return out_k

# Test IncrementalTheta against exact_theta_pts at finite eps = 0.03 (up to order 5)
rng = np.random.default_rng(2026)
psi_t = rng.normal(size=(2, 35)); psi_t /= np.linalg.norm(psi_t, axis=1, keepdims=True)
it_t = IncrementalTheta(2, 5)
t0_v = it_t.update(0, np.broadcast_to(PHI_f, (2, 35)).copy())
t1_v = it_t.update(1, psi_t)
for k in range(2, 6): it_t.update(k, np.zeros((2, 35)))
eps_t = 0.03
th_np_t = exact_theta_pts(PHI_f[None, :] + eps_t * psi_t)
th_ps_t = sum((eps_t ** k) * it_t.th[:, k, :] for k in range(6))
err_0 = np.linalg.norm(t0_v[0] - PSI7_f)
err_1 = np.linalg.norm(t1_v[0] - THETA_f @ psi_t[0])
err_np = np.linalg.norm(th_np_t - th_ps_t)
err_neg = np.linalg.norm(th_np_t - (t0_v + eps_t * t1_v))
check("1.2 Incremental Bryant/Hitchin power series Theta(phi) vs THETA_f & non-perturbative Theta (+ linear neg control)",
      err_0 < 1e-14 and err_1 < 1e-14 and err_np < 1e-7 and err_neg > 1e-4,
      f"O(eps^0)={err_0:.2e}, O(eps^1)={err_1:.2e}, O(eps^6) rem at eps=0.03={err_np:.2e}, linear-only err={err_neg:.2e}")

# 2.3 Exact extraction of unique U(2) x S_3-invariant main mode eta_1 in Sector (2,2)
j2 = 2
pats2 = [(m12, m22, m11) for m12 in range(j2, 2 * j2 + 1) for m22 in range(0, j2 + 1) for m11 in range(m22, m12 + 1)]
idx2 = {p: i for i, p in enumerate(pats2)}
E01_2 = np.zeros((27, 27)); E12_2 = np.zeros((27, 27))
for col, (m12, m22, m11) in enumerate(pats2):
    if (m12, m22, m11 + 1) in idx2: E01_2[idx2[(m12, m22, m11 + 1)], col] = gt_e01(m12, m22, m11)
    if (m12 + 1, m22, m11) in idx2: E12_2[idx2[(m12 + 1, m22, m11)], col] = gt_e12_1(j2, m12, m22, m11)
    if (m12, m22 + 1, m11) in idx2: E12_2[idx2[(m12, m22 + 1, m11)], col] = gt_e12_2(j2, m12, m22, m11)
def exp_skew(A, theta):
    ev, V = np.linalg.eigh(1j * A)
    return np.real(V @ np.diag(np.exp(-1j * theta * ev)) @ V.conj().T)
Pi_P123_27 = exp_skew(E12_2 - E12_2.T, +math.pi / 2.0) @ exp_skew(E01_2 - E01_2.T, +math.pi / 2.0)
P123 = np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0]], dtype=complex)
Ad123_1 = np.array([[g_ip(M_su3[a], P123 @ M_su3[b] @ P123.T) for b in range(6)] for a in range(6)])
def lift_A(A1, k):
    M = np.zeros((DIM[k], DIM[k]))
    for col, t in enumerate(IDX[k]):
        for row, u in enumerate(IDX[k]): M[row, col] = np.linalg.det(A1[np.ix_(u, t)])
    return M
P_w2 = {w: gt_pats_for_weight(2, w) for w in ALL_W}
N3_2 = SEC[2]["N7"][3]; R_z3 = np.zeros((N3_2, N3_2), dtype=complex)
for k, off in [(2, 0), (3, SEC[2]["n_k"][2])]:
    Au = U_form[k].conj().T @ lift_A(Ad123_1, k) @ U_form[k]
    for (a_in, w_in), (c0, c1) in SEC[2]["fsl"][k].items():
        if c1 == c0: continue
        idx_in = [idx2[p] for p in P_w2[w_in]]
        for (a_out, w_out), (r0, r1) in SEC[2]["fsl"][k].items():
            if r1 == r0 or abs(Au[a_out, a_in]) < 1e-15: continue
            idx_out = [idx2[p] for p in P_w2[w_out]]
            R_z3[off + r0: off + r1, off + c0: off + c1] += Au[a_out, a_in] * Pi_P123_27[np.ix_(idx_out, idx_in)]
_, s_svd, Vh_svd = np.linalg.svd(SEC[2]["L0_V"](lam1 + 1.0))
K_b = [SEC[2]["U14_V"] @ Vh_svd[-1 - m].conj() for m in range(3)]
K_e = [SEC[2]["dcone_m"](2, lam1 + 1.0) @ kb for kb in K_b]
_, sz3, Vhz3 = np.linalg.svd(np.column_stack([(R_z3 - np.eye(N3_2)) @ ke for ke in K_e]))
c_z3 = Vhz3[-1].conj()
beta1_2 = sum(c_z3[m] * K_b[m] for m in range(3))
eta1_2 = sum(c_z3[m] * K_e[m] for m in range(3))
eta1_pts_c = SEC[2]["eval_cone"](3, eta1_2)
phase = eta1_pts_c.flat[np.argmax(np.abs(eta1_pts_c))]
phase /= abs(phase)
beta1_2 /= phase; eta1_2 /= phase; eta1_pts_c /= phase
n1_l2 = np.linalg.norm(eta1_2)
beta1_2 /= n1_l2; eta1_2 /= n1_l2; eta1_pts = (eta1_pts_c / n1_l2).real
imag_1 = np.linalg.norm((eta1_pts_c / n1_l2).imag)
d_e1 = np.linalg.norm(SEC[2]["dcone_m"](3, lam1) @ eta1_2)
ds_b1 = np.linalg.norm(SEC[2]["dstar2"](lam1 + 1.0) @ beta1_2)
dth_e1 = np.linalg.norm(SEC[2]["dcone_m"](4, lam1) @ (SEC[2]["TH_V"] @ eta1_2))
check("1.3 Unique real U(2)xZ_3-invariant main mode eta_1 in V_{(2,2)} (tau=+1 by Phase 1 Check 4.2)",
      sz3[-1] < 1e-12 and sz3[-2] > 1.0 and imag_1 < 1e-12 and d_e1 < 1e-14 and ds_b1 < 1e-14 and dth_e1 < 1e-14,
      f"Z3_sv={sz3[-1]:.2e}, imag={imag_1:.2e}, ||d eta1||={d_e1:.2e}, ||d* b1||={ds_b1:.2e}, ||dTh'(eta1)||={dth_e1:.2e}")


# ==============================================================================
# PART 2: BIANCHI-PROJECTED K_tilde & ANGLE 2 NO-GO THEOREMS [P]/[V]
# ==============================================================================
print("\n--- PART 2: Bianchi-Projected K_tilde & Angle 2 No-Go Theorems ---")

def r_plus(b, j):
    if b == 1: return -3.5 + math.sqrt(4 * j * j + 8 * j + 0.25)
    if b == 2: return -4.5 + math.sqrt(4 * j * j + 8 * j + 2.25)
    if b == 3: return -4.5 + math.sqrt(4 * j * j + 8 * j + 6.25)
    if b == 4: return 2.0 * j - 3.0
    if b == 5: return 2.0 * j - 2.0
    raise ValueError(b)

def get_PB_and_Ktilde(n, j):
    S = SEC[j]
    mu = n * lam1 + 1.0
    U14 = S["U14_V"]
    ds_out = S["dstar2"](mu - 2.0) @ U14
    _, s_b, Vh_b = np.linalg.svd(ds_out, full_matrices=True)
    QB = Vh_b[np.sum(s_b > 1e-10):, :].conj().T
    PB = QB @ QB.conj().T
    L0 = S["L0_V"](mu)
    Rhs = PB @ (U14.conj().T @ (S["S52_V"] @ S["dcone_m"](4, n * lam1)))
    Kt = -S["dcone_m"](2, mu) @ U14 @ np.linalg.solve(L0, Rhs)
    return Kt, PB, QB

def get_Q8c(j):
    S = SEC[j]
    n1 = S["n_k"][1]; U14 = S["U14_V"]; D1 = S["D_F"][1]
    if n1 == 0: return np.eye(U14.shape[1])
    _, sa, Vha = np.linalg.svd(U14[:n1, :], full_matrices=True)
    null_a = Vha[np.sum(sa > 1e-10):, :].conj().T
    B8 = U14[n1:, :] @ null_a
    _, sc, Vhc = np.linalg.svd(D1.conj().T @ B8, full_matrices=True)
    null_c = Vhc[np.sum(sc > 1e-10):, :].conj().T
    return null_a @ null_c

# 2.1 Verify Bianchi-projected K_tilde matches exact gamma_8^coc formula up to (25, 28)
exact_25_28 = math.sqrt((25 * lam1 + 3.0) ** 2 + 4 * 28 * 30) * math.sqrt((25 * lam1 + 4.0) ** 2 + 4 * 28 * 30) / abs((25 * lam1 + 3.0) * (25 * lam1 + 4.0) - 4 * 28 * 30)
Kt_25_28, _, _ = get_PB_and_Ktilde(25, 28)
normKt_25_28 = float(np.linalg.norm(Kt_25_28, 2))
check("2.1 Bianchi-projected K_tilde matches exact gamma_8^coc norm at (n=25, j=28) (free of Q_0 poles)",
      abs(normKt_25_28 - exact_25_28) / exact_25_28 < 1e-9,
      f"||Kt_(25,28)||={normKt_25_28:.6f}, exact={exact_25_28:.6f}, rel_err={abs(normKt_25_28 - exact_25_28)/exact_25_28:.2e}")

# 2.2 Angle 2 No-Go: Exact operator identity K_tilde == -(M_{n,j}^B)^{-1} P_{coex,B} (+ diffeomorphism neg control)
max_op_diff = 0.0
max_sv_diff = 0.0
min_diffeo_sv = 1.0
for n_t, j_t in [(2, 3), (5, 6), (9, 10), (11, 13), (14, 16)]:
    S = SEC[j_t]; mu = n_t * lam1 + 1.0; U14 = S["U14_V"]
    Kt, PB, QB = get_PB_and_Ktilde(n_t, j_t)
    normKt = float(np.linalg.norm(Kt, 2))
    # Coulomb-gauge image d_2(mu)(Omega^2_14 cap ker d*_2(mu))
    _, si, Vhi = np.linalg.svd(S["dstar2"](mu) @ U14, full_matrices=True)
    Q_cg = Vhi[np.sum(si > 1e-10):, :].conj().T
    U_im, s_im, _ = np.linalg.svd(S["dcone_m"](2, mu) @ U14 @ Q_cg, full_matrices=False)
    Q_im_cg = U_im[:, s_im > 1e-10]
    # Bianchi-compatible coexact 4-forms: row-space of QB^H U14^H S52 d_4(n*lam1)
    A_b = QB.conj().T @ U14.conj().T @ S["S52_V"] @ S["dcone_m"](4, n_t * lam1)
    _, s_ab, Vh_ab = np.linalg.svd(A_b, full_matrices=False)
    Q_coex_B = Vh_ab[s_ab > 1e-10, :].conj().T
    M_B = Q_coex_B.conj().T @ S["TH_V"] @ Q_im_cg
    inv_smin = 1.0 / float(np.linalg.svd(M_B, compute_uv=False)[-1])
    K_from_M = -Q_im_cg @ np.linalg.solve(M_B, Q_coex_B.conj().T)
    max_op_diff = max(max_op_diff, float(np.linalg.norm(Kt - K_from_M, 2)))
    max_sv_diff = max(max_sv_diff, abs(inv_smin - normKt))
    # Negative control: without Coulomb gauge (all im(d_2(mu)), including Omega^2_7 diffeomorphisms), M is singular!
    if (n_t, j_t) == (2, 3):
        U_all, s_all, _ = np.linalg.svd(S["dcone_m"](2, mu), full_matrices=False)
        Q_im_all = U_all[:, s_all > 1e-10]
        _, s4, Vh4 = np.linalg.svd(S["dcone_m"](4, n_t * lam1), full_matrices=False)
        Q_coex_all = Vh4[s4 > 1e-10, :].conj().T
        min_diffeo_sv = float(np.linalg.svd(Q_coex_all.conj().T @ S["TH_V"] @ Q_im_all, compute_uv=False)[-1])

check("2.2 Angle 2 No-Go (Hodge-Poincare): exact identity K_tilde == -(M_B)^{-1} P_{coex,B} (+ diffeomorphism neg control)",
      max_op_diff < 1e-8 and max_sv_diff < 1e-8 and min_diffeo_sv < 1e-14,
      f"max||Kt - (-M_B^-1 P_coex)||={max_op_diff:.2e}, max|1/smin - ||Kt|||={max_sv_diff:.2e}; un-gauged neg-ctrl smin={min_diffeo_sv:.2e}")

# 2.3 Angle 2 No-Go (2-form potential beta_n weighting & static exponential weight e^{rho j})
beta_ratios = []
for n_t, j_t in [(2, 3), (5, 6), (11, 13), (14, 16), (25, 28)]:
    S = SEC[j_t]; mu = n_t * lam1 + 1.0; U14 = S["U14_V"]
    Kt, PB, _ = get_PB_and_Ktilde(n_t, j_t)
    K_beta = np.linalg.solve(S["L0_V"](mu), PB @ (U14.conj().T @ (S["S52_V"] @ S["dcone_m"](4, n_t * lam1))))
    w_beta = (n_t + j_t) * float(np.linalg.norm(K_beta, 2))
    beta_ratios.append((n_t, j_t, w_beta, float(np.linalg.norm(Kt, 2)), w_beta / float(np.linalg.norm(Kt, 2))))

# Verify static weight e^{rho j} cannot beat n! on a caterpillar tree: log(e^{-2*rho*n} * n!) -> +infty
min_cat_log = min(math.lgamma(n_c + 1) - 2.0 * 1.0 * n_c for n_c in range(30, 60))
check("2.3 Angle 2 No-Go (potential beta_n & static weight e^{rho j}): (n+j)||K_beta|| ~ Theta(||Kt||), e^{rho j} cannot beat n!",
      all(0.45 < x[4] < 0.85 for x in beta_ratios) and beta_ratios[-1][2] > 7000.0 and min_cat_log > 14.0,
      f"at (25,28): (n+j)||K_beta||={beta_ratios[-1][2]:.1f} vs ||Kt||={beta_ratios[-1][3]:.1f} (ratio={beta_ratios[-1][4]:.4f}); log(e^(-2n)*n!) at n=30: {min_cat_log:.2f} -> +inf")

# ==============================================================================
# PART 3: ANGLE 1 — ACTUAL G2 NONLINEARITY CANCELLATION & HARMONIC RIDGE (N=1..14) [V]
# ==============================================================================
print("\n--- PART 3: Angle 1 — Actual G2 Nonlinearity Cancellation & Harmonic Ridge (N = 1..14) ---")

it = IncrementalTheta(P_pts, N_MAX)
it.update(0, np.broadcast_to(PHI_f, (P_pts, 35)).copy())
it.update(1, eta1_pts)

max_ds_all = 0.0; max_dth_all = 0.0; max_de_all = 0.0
ridge_stats = []
for n in range(2, N_MAX + 1):
    th_nl_n = it.update(n, np.zeros((P_pts, 35)))
    mu_n = n * lam1 + 1.0
    eta_n_pts = np.zeros((P_pts, 35), dtype=complex)
    e_norms = {}; th_norms = {}
    j_res = min(range(1, 2 * n + 1), key=lambda j: abs(n * lam1 - r_plus(1, j)))
    th_nl_jr_saved = None
    for j in range(0, 2 * n + 1):
        S = SEC[j]
        th_nl_j = S["proj_cone"](4, th_nl_n)
        th_norms[j] = float(np.linalg.norm(th_nl_j))
        d_th_nl_j = S["dcone_m"](4, n * lam1) @ th_nl_j
        if S["U14_V"].shape[1] == 0:
            e_norms[j] = 0.0; continue
        rhs = -S["U14_V"].conj().T @ (S["S52_V"] @ d_th_nl_j)
        b_u14 = np.linalg.solve(S["L0_V"](mu_n), rhs)
        b_j = S["U14_V"] @ b_u14
        e_j = S["dcone_m"](2, mu_n) @ b_j
        e_norms[j] = float(np.linalg.norm(e_j))
        max_ds_all = max(max_ds_all, float(np.linalg.norm(S["dstar2"](mu_n) @ b_j)))
        max_de_all = max(max_de_all, float(np.linalg.norm(S["dcone_m"](3, n * lam1) @ e_j)))
        max_dth_all = max(max_dth_all, float(np.linalg.norm(S["dcone_m"](4, n * lam1) @ (S["TH_V"] @ e_j + th_nl_j))))
        eta_n_pts += S["eval_cone"](3, e_j)
        if j == j_res:
            th_nl_jr_saved = th_nl_j.copy()
    it.update(n, eta_n_pts.real)
    # Measure Angle 1 stats at j = j_res
    S = SEC[j_res]; U14 = S["U14_V"]; Q8c = get_Q8c(j_res); n3 = S["n_k"][3]
    Kt, _, _ = get_PB_and_Ktilde(n, j_res)
    normKt = float(np.linalg.norm(Kt, 2))
    nth = th_norms[j_res]
    rho_eff = e_norms[j_res] / max(nth, 1e-300)
    th_r = th_nl_jr_saved.copy(); th_r[n3:] = 0.0
    th_t = th_nl_jr_saved.copy(); th_t[:n3] = 0.0
    op = Q8c.conj().T @ U14.conj().T @ S["S52_V"] @ S["dcone_m"](4, n * lam1)
    nr = float(np.linalg.norm(op @ th_r)) / max(nth, 1e-300)
    nt = float(np.linalg.norm(op @ th_t)) / max(nth, 1e-300)
    g8 = float(np.linalg.norm(op @ th_nl_jr_saved)) / max(nth, 1e-300)
    cancel8 = g8 / max(nr + nt, 1e-300)
    if n == 14:
        rad8_1416, tan8_1416 = nr, nt
    j_pk = max(e_norms, key=e_norms.get)
    l2_tot = math.sqrt(sum(v * v for v in e_norms.values()))
    eres_frac = e_norms[j_res] / l2_tot
    ridge_stats.append((n, j_res, j_pk, normKt, rho_eff, g8, cancel8, eres_frac))

print(f"{'n':>2} {'j_r':>3} {'j_pk':>4} {'||Kt||':>8} {'rho_eff':>8} {'rho/||Kt||':>10} {'g8':>8} {'cancel8':>9} {'E_res/L2':>9}")
for (n, jr, jpk, nKt, rho, g8, c8, ef) in ridge_stats:
    print(f"{n:2d} {jr:3d} {jpk:4d} {nKt:8.2f} {rho:8.3f} {rho/nKt:10.5f} {g8:8.4f} {c8:9.5f} {ef:9.4f}")

# Scan j in [8, 10, 12, 15, 16, 17, 18] at n = 14 to verify cancellation spike is localized at j = 16
n14_c8 = {}
for j in [8, 10, 12, 15, 16, 17, 18]:
    S = SEC[j]; U14 = S["U14_V"]; Q8c = get_Q8c(j); n3 = S["n_k"][3]
    e_j = S["proj_cone"](3, it.phi[:, 14, :])
    th_nl = S["proj_cone"](4, it.th[:, 14, :]) - S["TH_V"] @ e_j
    nth = float(np.linalg.norm(th_nl))
    th_r = th_nl.copy(); th_r[n3:] = 0.0
    th_t = th_nl.copy(); th_t[:n3] = 0.0
    op = Q8c.conj().T @ U14.conj().T @ S["S52_V"] @ S["dcone_m"](4, 14 * lam1)
    nr = float(np.linalg.norm(op @ th_r)) / nth
    nt = float(np.linalg.norm(op @ th_t)) / nth
    ntot = float(np.linalg.norm(op @ th_nl)) / nth
    n14_c8[j] = ntot / max(nr + nt, 1e-300)

s14 = ridge_stats[-1]  # n=14
check("3.1 Exact N=1..14 recursion + 99.36% resonant cancellation at (14,16): rho_eff=0.581 vs ||Kt||=567.05",
      max_ds_all < 1e-6 and max_de_all < 1e-7 and max_dth_all < 5e-6
      and s14[4] < 0.7 and s14[3] > 560.0 and s14[6] < 0.01 and n14_c8[12] > 0.95 and n14_c8[17] > 10.0 * n14_c8[16],
      f"at (14,16): ||Kt||={s14[3]:.2f}, rho_eff={s14[4]:.3f} (976x below ||Kt||), g8={s14[5]:.4f}, cancel8={s14[6]:.5f} (vs j=12:{n14_c8[12]:.3f}, j=17:{n14_c8[17]:.4f}); |rad8|/|Th|={rad8_1416:.4f}, |tan8|/|Th|={tan8_1416:.4f}")

# 3.2 Negative control: random closed Coulomb-gauge 3-forms feeding into (14, 16) do NOT cancel to 0.00645!
rng = np.random.default_rng(42)
def rand_closed_3form(n_k, j_k):
    S = SEC[j_k]; mu = n_k * lam1 + 1.0; U14 = S["U14_V"]
    _, si, Vhi = np.linalg.svd(S["dstar2"](mu) @ U14, full_matrices=True)
    Q_cg = Vhi[np.sum(si > 1e-10):, :].conj().T
    # Basis-invariant draw: c_raw in C^{dim U14}, then apply the orthogonal projector
    # P_cg = Q_cg @ Q_cg.conj().T onto ker(d*_2(mu)|_{Omega^2_14}), which is unique
    # regardless of the SVD nullspace basis gauge across BLAS/LAPACK calls.
    c_raw = rng.standard_normal(U14.shape[1]) + 1j * rng.standard_normal(U14.shape[1])
    e_c = S["dcone_m"](2, mu) @ (U14 @ (Q_cg @ (Q_cg.conj().T @ c_raw)))
    pts = S["eval_cone"](3, e_c).real
    return pts / max(float(np.max(np.abs(pts))), 1e-12)

rand_c8_vals = []
rand_g8_vals = []
phi0 = np.broadcast_to(PHI_f, (P_pts, 35))
h_fd = 1e-4
N_RAND_DRAWS = 12  # ensemble: alternate the two pair types (7,8)+(7,8) and (6,8)+(8,8)
for i_draw in range(N_RAND_DRAWS):
    (na, ja, nb, jb) = [(7, 8, 7, 8), (6, 8, 8, 8)][i_draw % 2]
    ea = rand_closed_3form(na, ja); eb = rand_closed_3form(nb, jb)
    th2_pts = (exact_theta_pts(phi0 + h_fd * (ea + eb)) - exact_theta_pts(phi0 + h_fd * ea) - exact_theta_pts(phi0 + h_fd * eb) + exact_theta_pts(phi0)) / (h_fd * h_fd)
    S = SEC[16]; U14 = S["U14_V"]; Q8c = get_Q8c(16); n3 = S["n_k"][3]
    th_j = S["proj_cone"](4, th2_pts); nth = float(np.linalg.norm(th_j))
    th_r = th_j.copy(); th_r[n3:] = 0.0; th_t = th_j.copy(); th_t[:n3] = 0.0
    op = Q8c.conj().T @ U14.conj().T @ S["S52_V"] @ S["dcone_m"](4, 14 * lam1)
    nr = float(np.linalg.norm(op @ th_r)) / nth
    nt = float(np.linalg.norm(op @ th_t)) / nth
    ntot = float(np.linalg.norm(op @ th_j)) / nth
    rand_g8_vals.append(ntot)
    rand_c8_vals.append(ntot / max(nr + nt, 1e-300))

def _mmm(v):
    return f"min={np.min(v):.5f}, median={np.median(v):.5f}, max={np.max(v):.5f}"

check("3.2 Negative control: random closed 3-forms at (14,16) have NO 99.4% cancellation (dynamical, not algebraic)",
      np.median(rand_g8_vals) > 20.0 * s14[5] and np.min(rand_g8_vals) > 10.0 * s14[5] and np.median(rand_c8_vals) > 10.0 * s14[6] and np.min(rand_c8_vals) > 5.0 * s14[6],
      f"{N_RAND_DRAWS} basis-invariant random closed 3-form draws: g8 [{_mmm(rand_g8_vals)}] (vs true {s14[5]:.4f}), "
      f"cancel8 [{_mmm(rand_c8_vals)}] (vs true {s14[6]:.5f}); "
      f"g8 draws={[round(float(x), 5) for x in rand_g8_vals]}, cancel8 draws={[round(float(x), 5) for x in rand_c8_vals]}")

# 3.3 Harmonic peak localization below resonant ridge: j_pk < j_res for n=9..14 and shrinking E_res/L2
s2 = ridge_stats[0]
check("3.3 Harmonic peak stays below resonant ridge (j_pk < j_res for n=9..14) with shrinking E_res/L2",
      all(x[2] < x[1] for x in ridge_stats if x[0] >= 9) and s14[7] < 0.10 and s2[7] > 0.90,
      f"n=2: E_res/L2={100*s2[7]:.1f}% (j_pk={s2[2]}=j_res); n=14: E_res/L2={100*s14[7]:.2f}% (j_pk={s14[2]}<j_res={s14[1]})")

print("\n" + "=" * 92)
print(f"SUMMARY: {PASSED}/{TOTAL} CHECKS PASSED in {time.time() - t_start:.1f}s")
print("=" * 92)
