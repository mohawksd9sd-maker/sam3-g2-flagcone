"""Validated interval-arithmetic invertibility bound for the gauge operator at lambda_k = k*lambda_1 in a sector (j,j).

The gauge operator G(lambda) of checks/kcheck.py is quadratic in lambda: G = G0 + lambda*G1 + lambda^2*G2. The three
coefficient matrices are obtained in floating point from three sample values of lambda. Their entries are then taken as
exact (complex) balls, lambda_k = k*(-7+sqrt(129))/2 is enclosed as a 200-bit ball, and G(lambda_k) is inverted in ball
arithmetic (python-flint / Arb). A successful ball inverse proves that this computed matrix is invertible, and
||G^-1||_F <= U gives the validated bound sigma_min(G(lambda_k)) >= 1/U.

Scope: the bound is rigorous for the computed matrices G0, G1, G2 (built in ordinary floating point), so the result is
"numerically checked with a validated interval-arithmetic bound", not a proof of invertibility of the exact operator.

Usage:  python checks/certify_gauge.py [k j ...]      default: 7 8  8 9  8 10   (the tightest gauge sectors at k = 7, 8)
Writes results/certify_gauge.json. Requires the optional dependency python-flint. Originator: Shawn Dykes."""
import sys, os, json, time
os.environ.setdefault("OMP_NUM_THREADS", "2")
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import kcheck as K
from kcheck import SA
from flint import ctx, arb, acb, acb_mat


def gauge_coefficients(j):
    V, b, d, cas = K.build_sector(j, j); n = [len(b[i]) for i in range(6)]
    n0, n1, n2 = n[0], n[1], n[2]
    Z = lambda r, c: np.zeros((r, c))
    Wom = SA.coords(b[0], b[2], lambda Am: SA.W_OM @ Am) if n0 and n2 else Z(n2, n0)
    Ire = SA.coords(b[1], b[2], lambda Am: SA.I_RE @ Am) if n1 and n2 else Z(n2, n1)
    Iom = SA.coords(b[1], b[1], lambda Am: SA.I_OM @ Am) if n1 else Z(n1, n1)
    A2 = np.vstack([np.hstack([Z(n1, n0), Iom]), np.hstack([-Wom, Ire])])
    A2p = np.linalg.pinv(A2)

    def Gop(l):
        Lx = SA.gauge_image(b, d, l)
        dstar = np.vstack([np.hstack([-d[1].conj().T, Z(n1, n[3])]), np.hstack([-(l + 4) * np.eye(n2), d[2].conj().T])])
        return A2p @ dstar @ Lx

    ls = [0.3, 1.7, 3.1]; Gs = [Gop(l) for l in ls]
    Ci = np.linalg.inv(np.array([[1, l, l * l] for l in ls]))
    G0, G1, G2 = [sum(Ci[i, jj] * Gs[jj] for jj in range(3)) for i in range(3)]
    return G0, G1, G2, Gop


def _acb(M):
    return acb_mat(M.shape[0], M.shape[1], [acb(arb(float(x.real)), arb(float(x.imag))) for x in M.ravel()])


def _fro_upper(M):
    s = arb(0)
    for x in M.entries():
        s += x.real ** 2 + x.imag ** 2
    return float(s.sqrt().upper()) * (1 + 1e-12)


def certify(k, j, prec=200):
    ctx.prec = prec
    t = time.time()
    lamk = k * K.lam1
    G0, G1, G2, Gop = gauge_coefficients(j)
    Gd = Gop(lamk)
    quad_fit_resid = float(np.abs(G0 + lamk * G1 + lamk ** 2 * G2 - Gd).max() / np.abs(Gd).max())
    sv = np.linalg.svd(Gd, compute_uv=False)
    lam = arb(k) * (arb(-7) + arb(129).sqrt()) / 2
    G = _acb(G0) + acb(lam) * _acb(G1) + acb(lam * lam) * _acb(G2)
    out = dict(k=k, sector=f"({j},{j})", size=int(G0.shape[0]), float_sigma_min=float(sv[-1]), float_sigma_max=float(sv[0]),
               float_rel_sigma_min=float(sv[-1] / sv[0]), quadratic_fit_residual=quad_fit_resid, prec_bits=prec)
    try:
        Inv = G.inv()
        inv_fro, g_fro = _fro_upper(Inv), _fro_upper(G)
        out.update(ball_inverse_ok=True, inv_fro_upper=inv_fro, certified_sigma_min_lower=1.0 / inv_fro, G_fro_upper=g_fro)
    except Exception as ex:
        out.update(ball_inverse_ok=False, error=repr(ex))
    out["seconds"] = round(time.time() - t, 1)
    return out


if __name__ == "__main__":
    a = [int(x) for x in sys.argv[1:]] or [7, 8, 8, 9, 8, 10]
    pairs = list(zip(a[0::2], a[1::2]))
    res = []
    for k, j in pairs:
        r = certify(k, j); res.append(r)
        print(f"k={k} ({j},{j}) size {r['size']}: ball inverse ok={r['ball_inverse_ok']}, certified sigma_min >= "
              f"{r.get('certified_sigma_min_lower', float('nan')):.6g} (float sigma_min {r['float_sigma_min']:.6g}) [{r['seconds']}s]", flush=True)
    if not sys.argv[1:]:
        json.dump(dict(scope="validated interval-arithmetic bound for the computed gauge matrices (not a proof for the exact operator)",
                       results=res), open(os.path.join(K.ROOT, "results", "certify_gauge.json"), "w"), indent=1)
