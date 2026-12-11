"""SAM-3: G2 flag-cone deformations. Friday (Dec 11, 2026) finite checks at lambda = k*lambda1, k >= 2, on the G2 cone over
the nearly Kahler flag SU(3)/T^2, in sectors (j,j), j = 0..2k:
  (1) non-resonance: Q_k(mu) does not divide P_j(mu), the char poly of the link operator (coclosed-2-form Laplacian, doc 145 stage A);
      cross-checked by the kernel of the full pencil M(lambda) = [D3; D4 Theta'] (doc 146);
  (2) family (c) (G2 / Bryant-identity rows) keeps full rank at k*lambda1 (doc 168 addenda 1-2);
  (3) the gauge operator X -> pi7 d* d iota_X phi_C is invertible at k*lambda1 (doc 168 addendum 4).
Reuses the code of docs 145/146 (vendored unchanged in vendor/). Originator: Shawn Dykes. Free, local."""
import sys, os, json, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ.setdefault(_v, "4")
import numpy as np, scipy.linalg as sl, sympy as sp
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for d in ("doc145", "doc137c", "doc137b", "doc137", "doc136", "doc137e", "doc146"): sys.path.insert(0, os.path.join(ROOT, "vendor", d))
import flag145 as F, stageA145 as SA, g2alg as A7
import core137e as C, alllevels146 as L
import irrbig145 as IB
PHI0 = A7.emb(3, False) @ SA.REO - A7.emb(2, True) @ SA.OMEGA2
g, Bm = A7.metric(PHI0); assert g is not None and np.allclose(g, np.eye(7), atol=1e-10), "phi_C not positive with identity metric"
C.PHI0 = PHI0; C.S2.PHI0 = PHI0; C.S2._cache.clear()
f0, D1, Hh, errs = C.S2.theta_derivs(); L._D1 = D1
s129 = sp.sqrt(129); LAM1 = (-7 + s129) / 2; lam1 = float(LAM1); x = sp.Symbol("mu")

def Qk(k):
    mu = sp.expand((k * LAM1 + 3) * (k * LAM1 + 4))
    Q = sp.Poly(sp.minimal_polynomial(mu, x), x)
    S = 89 * k * k - 49 * k + 24
    N = sp.Rational((2 * (20 * k * k + 12) + 49 * k * (k - 1)), 2) ** 2 - 129 * sp.Rational(7 * k * (k - 1), 2) ** 2
    assert Q == sp.Poly(x ** 2 - S * x + N, x), (Q, S, N)
    assert sp.discriminant(Q.as_expr(), x) == 129 * (7 * k * (k - 1)) ** 2
    return mu, Q, S, int(N)

def svd_rank(Mx, tol=1e-9):
    if Mx.size == 0: return 0, np.zeros(0)
    s = np.linalg.svd(Mx, compute_uv=False); r = int((s > tol * s.max()).sum()) if s.max() > 0 else 0
    return r, s

def identify(e, tol=1e-8):
    """exact identification of a link eigenvalue: rational (den<=1000) or quadratic surd with small integer coefficients"""
    from fractions import Fraction
    fr = Fraction(e).limit_denominator(1000)
    if abs(float(fr) - e) < tol: return sp.Poly(x - sp.Rational(fr.numerator, fr.denominator), x)
    import mpmath
    p = mpmath.findpoly(mpmath.mpf(e), 2, maxcoeff=10 ** 6, tol=1e-9)
    if p: return sp.Poly(sum(int(c) * x ** (len(p) - 1 - i) for i, c in enumerate(p)), x)
    return None

def check1(b, d, mu_k, Q, k):
    n1, n2 = len(b[1]), len(b[2])
    if n2 == 0: return dict(n_coclosed=0, P_degree=0, divides=False, min_sep=None, note="no equivariant 2-forms: P_j = 1")
    K = SA.null(d[1].conj().T) if n1 else np.eye(n2)
    L2 = K.conj().T @ (d[2].conj().T @ d[2]) @ K; L2 = (L2 + L2.conj().T) / 2
    ev = np.linalg.eigvalsh(L2); muk = float(mu_k); muk2 = float(Q.all_coeffs()[1] * -1) - muk
    sep = float(min(np.min(np.abs(ev - muk)), np.min(np.abs(ev - muk2))))
    err_bound = 1e-10 * max(1.0, float(np.abs(ev).max()))
    # exact factorisation of P_j from identified distinct eigenvalues
    groups = []
    for e in sorted(ev):
        if groups and abs(e - groups[-1][0]) < 1e-7: groups[-1][1] += 1
        else: groups.append([e, 1])
    P = sp.Poly(1, x); exact = True; facs = []
    vals = [e for e, _ in groups]
    for i, (e, m) in enumerate(groups):
        f = None
        from fractions import Fraction
        fr = Fraction(e).limit_denominator(1000)
        if abs(float(fr) - e) < 1e-8: f = sp.Poly(x - sp.Rational(fr.numerator, fr.denominator), x)
        else:
            # pair with a conjugate eigenvalue: e + e2 and e * e2 integers, discriminant not a square
            for e2 in vals:
                if e2 == e: continue
                s_, p_ = e + e2, e * e2
                if abs(s_ - round(s_)) < 1e-8 and abs(p_ - round(p_)) < 1e-7:
                    cand = sp.Poly(x ** 2 - int(round(s_)) * x + int(round(p_)), x)
                    if not sp.sqrt(sp.discriminant(cand.as_expr(), x)).is_rational: f = cand; break
        if f is None: exact = False; facs.append((float(e), m, None)); continue
        facs.append((float(e), m, str(f.as_expr())))
        P *= sp.Poly(x - sp.Rational(fr.numerator, fr.denominator), x) ** m if f.degree() == 1 else sp.Poly(1, x)
    # quadratic factors: each conjugate pair contributes f^m (multiplicities must agree)
    from collections import defaultdict
    qd = defaultdict(list)
    for e, m, f in facs:
        if f is not None and sp.Poly(sp.sympify(f), x).degree() == 2: qd[f].append(m)
    for f, ms in qd.items():
        if len(ms) != 2 or ms[0] != ms[1]: exact = False; continue
        P *= sp.Poly(sp.sympify(f), x) ** ms[0]
    if exact: assert P.degree() == L2.shape[0], (P.degree(), L2.shape)
    divides = (sp.rem(P, Q).is_zero) if exact else None
    Pmuk = sp.simplify(P.as_expr().subs(x, mu_k)) if exact else None
    return dict(n_coclosed=int(L2.shape[0]), distinct_eigs=[[round(e, 10), m] for e, m in groups], factors=facs,
                exact_factorisation=exact, P_degree=int(P.degree()) if exact else None, divides=divides,
                P_at_mu_k_is_zero=(Pmuk == 0) if exact else None, min_sep_from_roots_of_Qk=sep, eig_error_bound=err_bound,
                certified_nonroot=bool(sep > 1e3 * err_bound))

def check23(op, lamk):
    b, d = op["b"], op["d"]; n = [len(b[i]) for i in range(6)]
    out = {"hom_dims": n}
    D3, D4, Tp, M = L.pencil(op)
    gens = [lamk + 0.137, lamk - 0.211]
    rM, sM = svd_rank(M(lamk)); rMg = [svd_rank(M(l))[0] for l in gens]
    out["pencil"] = dict(shape=list(M(lamk).shape), rank_at=rM, rank_generic=rMg, kernel_at=M(lamk).shape[1] - rM,
                         kernel_generic=[M(lamk).shape[1] - r for r in rMg], smallest_kept_sv_rel=float(sM[rM - 1] / sM[0]) if rM else None,
                         no_jump=bool(rM == max(rMg)))
    # family (c) with (a),(b)
    try:
        T, tres = L.T_matrix(op)
        lam_fit = (1.0, 2.37, 5.0, 7.61)
        Lhs = np.hstack([D3(l) for l in lam_fit]); Rhs = -np.hstack([T @ D4(l) @ Tp for l in lam_fit])
        aT, *_ = np.linalg.lstsq(Lhs.T, Rhs.T, rcond=None); a = aT.T
        n2res = float(np.linalg.norm(a @ Lhs - Rhs) / max(np.linalg.norm(Rhs), 1e-300))
        nt = D3(1.0).shape[0]; nb = D4(1.0).shape[0]
        def Y(l):
            Zt = L.leftnull(D3(l)); Zb = L.leftnull(D4(l))
            return np.vstack([np.hstack([Zt, np.zeros((Zt.shape[0], nb))]), np.hstack([np.zeros((Zb.shape[0], nt)), Zb]), np.hstack([a, T])])
        fam = np.hstack([a, T])
        rY, sY = svd_rank(Y(lamk)); rYg = [svd_rank(Y(l))[0] for l in gens]
        rc, sc = svd_rank(fam)
        dimL = M(lamk).shape[0] - rM
        LN = L.leftnull(M(lamk)); rJ = svd_rank(np.vstack([LN, Y(lamk)]))[0]
        inside = float(np.linalg.norm(Y(lamk) @ M(lamk)) / max(np.linalg.norm(Y(lamk)) * np.linalg.norm(M(lamk)), 1e-300))
        out["family_c"] = dict(T_proj_residual=tres, N2_residual=n2res, rows_c=int(fam.shape[0]), rank_c=rc, expected_c=n[0] + n[1],
                               smallest_sv_rel_c=float(sc[rc - 1] / sc[0]) if rc else None,
                               rankY_at=rY, rankY_generic=rYg, dim_leftnull_at=dimL, rank_joint=rJ, Y_in_leftnull=inside,
                               smallest_kept_sv_rel_Y=float(sY[rY - 1] / sY[0]) if rY else None,
                               full_rank=bool(rc == n[0] + n[1] and rY == max(rYg)), H_at=bool(dimL == rY == rJ))
    except Exception as ex:
        out["family_c"] = dict(error=repr(ex), full_rank=(n[0] + n[1] == 0), H_at=None)
    # gauge operator
    n0, n1, n2 = n[0], n[1], n[2]
    if n0 + n1 == 0:
        out["gauge"] = dict(size=0, invertible=True, note="no equivariant vector fields")
        return out
    Z = lambda r, c: np.zeros((r, c))
    Wom = SA.coords(b[0], b[2], lambda Am: SA.W_OM @ Am) if n0 and n2 else Z(n2, n0)
    Ire = SA.coords(b[1], b[2], lambda Am: SA.I_RE @ Am) if n1 and n2 else Z(n2, n1)
    Iom = SA.coords(b[1], b[1], lambda Am: SA.I_OM @ Am) if n1 else Z(n1, n1)
    zeta = np.hstack([-Wom, Ire]); tau = np.hstack([Z(n1, n0), Iom]); A2 = np.vstack([tau, zeta])
    rA2 = svd_rank(A2)[0]; A2p = np.linalg.pinv(A2)
    def Gop(l):
        Lx = SA.gauge_image(b, d, l)
        dstar = np.vstack([np.hstack([-d[1].conj().T, Z(n1, n[3])]), np.hstack([-(l + 4) * np.eye(n2), d[2].conj().T])])
        return A2p @ dstar @ Lx
    # quadratic in lambda: fit G0 + l G1 + l^2 G2 and verify
    ls = [0.3, 1.7, 3.1]; Gs = [Gop(l) for l in ls]
    V3 = np.array([[1, l, l * l] for l in ls]); Ci = np.linalg.inv(V3)
    G0, G1, G2 = [sum(Ci[i, j] * Gs[j] for j in range(3)) for i in range(3)]
    fit_err = float(np.abs(G0 + 5.3 * G1 + 5.3 ** 2 * G2 - Gop(5.3)).max() / max(np.abs(Gop(5.3)).max(), 1e-300))
    Gk = Gop(lamk); rG, sG = svd_rank(Gk)
    m = Gk.shape[0]
    Aa = np.block([[np.zeros((m, m)), np.eye(m)], [-G0, -G1]]); Bb = np.block([[np.eye(m), np.zeros((m, m))], [np.zeros((m, m)), G2]])
    roots = sl.eigvals(Aa, Bb); fr = roots[np.isfinite(roots)]
    dist = float(np.min(np.abs(fr - lamk))) if fr.size else None
    sign, logdet = np.linalg.slogdet(Gk)
    out["gauge"] = dict(size=m, A2_rank=rA2, A2_injective=bool(rA2 == m), quadratic_fit_err=fit_err, rank_at=rG,
                        smallest_sv_rel=float(sG[-1] / sG[0]), log10_abs_det=float(logdet / math.log(10)),
                        finite_roots_of_det=sorted([[round(z.real, 6), round(z.imag, 6)] for z in fr]), dist_lamk_to_nearest_root=dist,
                        invertible=bool(rG == m and (dist is None or dist > 1e-6)))
    return out

def build_sector(p, q):
    if p == q and p >= 5:
        V, cas, cerr = IB.irrep_jj(p); assert cerr < 1e-8
        b = {kk: F.homH(V, kk) for kk in range(6)}; d = {kk: IB.dmat_lean(V, kk, b[kk], b[kk + 1]) for kk in range(5)}
        return V, b, d, cas
    V, lab, cas = F.irrep(p, q); b, d = SA.link_ops(V); return V, b, d, cas

def indicial_roots(op):
    """all finite indicial roots of the pencil M(lambda) in this sector (doc 146 finite_eigs) and which, if any, is an integer multiple k*lambda1"""
    try: ev = L.finite_eigs(op)
    except Exception as ex: return dict(error=repr(ex))
    mult = []
    for re_, im_ in ev:
        if abs(im_) < 1e-8:
            q_ = re_ / lam1
            if abs(q_ - round(q_)) < 1e-7 and round(q_) >= 1: mult.append(int(round(q_)))
    return dict(roots=ev, integer_multiples_of_lambda1=mult)

def run(k, jmax=None, control=True, save=True):
    jmax = 2 * k if jmax is None else jmax
    mu_k, Q, S, N = Qk(k); lamk = k * lam1
    res = dict(originator="Shawn Dykes", k=k, lambda_k=lamk, mu_k=str(mu_k), Q_k=str(Q.as_expr()), sum_coeff=S, N_k=N,
               disc=str(129 * (7 * k * (k - 1)) ** 2), C1=dict(Theta_derivative_step_differences=[float(e) for e in errs]), sectors={})
    t0 = time.time()
    for j in range(0, jmax + 1):
        V, b, d, cas = build_sector(j, j); op = dict(pq=(j, j), b=b, d=d, cas=cas, dim=V["dim"], swap=None)
        r = dict(dim=V["dim"], casimir=cas, indicial=indicial_roots(op))
        r["check1"] = check1(b, d, mu_k, Q, k); r.update(check23(op, lamk))
        r["pass"] = dict(nonresonance=bool((r["check1"]["divides"] is False or (r["check1"]["divides"] is None and r["check1"]["certified_nonroot"])) and r["pencil"]["no_jump"]),
                         family_c=r["family_c"].get("full_rank"), gauge=r["gauge"]["invertible"])
        res["sectors"][f"({j},{j})"] = r
        print(f"k={k} sector ({j},{j}) dim {V['dim']}: pass {r['pass']} | P: deg {r['check1'].get('P_degree')} exact {r['check1'].get('exact_factorisation')} sep {r['check1'].get('min_sep_from_roots_of_Qk')} | pencil ker {r['pencil']['kernel_at']} vs {r['pencil']['kernel_generic']} | famc rank {r['family_c'].get('rank_c')}/{r['family_c'].get('expected_c')} rankY {r['family_c'].get('rankY_at')} vs {r['family_c'].get('rankY_generic')} | gauge {r['gauge'].get('size')} minsv {r['gauge'].get('smallest_sv_rel')} dist {r['gauge'].get('dist_lamk_to_nearest_root')} [{time.time()-t0:.0f}s]", flush=True)
    if control:
        V, lab, cas = F.irrep(2, 2); b, d = SA.link_ops(V); op = dict(pq=(2, 2), b=b, d=d, cas=cas, dim=V["dim"], swap=None)
        D3, D4, Tp, M = L.pencil(op)
        r1 = svd_rank(M(lam1))[0]; rg = svd_rank(M(lam1 + 0.137))[0]
        c1 = check1(b, d, sp.Integer(32), sp.Poly((x - 32) ** 2, x), 1)
        res["control_k1"] = dict(pencil_kernel_at_lambda1=M(lam1).shape[1] - r1, pencil_kernel_generic=M(lam1).shape[1] - rg,
                                 mu32_is_link_eigenvalue=bool(c1["min_sep_from_roots_of_Qk"] < 1e-8), detects_known_mode=bool(r1 < rg))
        print("control k=1 (known main mode in (2,2)):", res["control_k1"], flush=True)
    res["all_pass"] = all(all(v["pass"].values()) for v in res["sectors"].values())
    res["all_pass"] = all(all(v["pass"].values()) for v in res["sectors"].values())
    res["secs"] = round(time.time() - t0, 1)
    if not save: return res
    os.makedirs(os.path.join(ROOT, "results"), exist_ok=True)
    json.dump(res, open(os.path.join(ROOT, "results", f"k{k}.json"), "w"), indent=1, default=str)
    print("ALL PASS" if res["all_pass"] else "NOT ALL PASS", flush=True)
    return res

if __name__ == "__main__":
    run(int(sys.argv[1]), int(sys.argv[2]) if len(sys.argv) > 2 else None)
