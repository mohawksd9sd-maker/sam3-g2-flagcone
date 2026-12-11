"""Note 170: closed-form link spectra in every SU(3) sector, tested against the universal (Casimir-only) formulas.
For a sector V with Casimir c (normalised so the (1,1) functions have eigenvalue 12):
  functions:            Delta = c                                     (Moroianu-Semmelmann Lemma 5.2)
  coclosed 1-forms:     Delta in {c+4 (on J df)} U {c+2 +- sqrt(c+4)}  (Y-branch identity, checked here)
  coclosed 2-forms:     Delta in {c} U {c+7 +- sqrt(4c+25)} U {nu+2 : nu a coclosed 1-form eigenvalue}
Originator: Shawn Dykes. Free, local."""
import sys, os, json, math
os.environ.setdefault("OMP_NUM_THREADS", "2")
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import kcheck as K
SA = K.SA

def groups(ev, tol=1e-7):
    g = []
    for e in sorted(ev):
        if g and abs(e - g[-1][0]) < tol: g[-1][1] += 1
        else: g.append([float(e), 1])
    return g

def spectra(p, q):
    V, b, d, cas = K.build_sector(p, q)
    n0, n1, n2 = len(b[0]), len(b[1]), len(b[2])
    c = float(np.real(cas)) if not (p == q) else 4 * p * p + 8 * p
    out = dict(p=p, q=q, c=c, n0=n0, n1=n1, n2=n2)
    if n0:
        L0 = d[0].conj().T @ d[0]; out["fun"] = groups(np.linalg.eigvalsh((L0 + L0.conj().T) / 2))
    if n1:
        K1 = SA.null(d[0].conj().T) if n0 else np.eye(n1)
        L1 = K1.conj().T @ (d[1].conj().T @ d[1]) @ K1; out["co1"] = groups(np.linalg.eigvalsh((L1 + L1.conj().T) / 2))
    if n2:
        K2 = SA.null(d[1].conj().T) if n1 else np.eye(n2)
        L2 = K2.conj().T @ (d[2].conj().T @ d[2]) @ K2; out["co2"] = groups(np.linalg.eigvalsh((L2 + L2.conj().T) / 2))
    return out

def predict(c, n0, n1):
    """predicted multisets from the universal formulas (generic sector, c>0)"""
    m = (n1 - 2 * n0) // 2
    co1 = {c + 4: n0}
    s = math.sqrt(c + 4)
    for v in (c + 2 - s, c + 2 + s): co1[v] = co1.get(v, 0) + m
    co2 = {}
    r = math.sqrt(4 * c + 25)
    for v in (c + 7 - r, c + 7 + r): co2[v] = co2.get(v, 0) + n0
    for v, mm in co1.items(): co2[v + 2] = co2.get(v + 2, 0) + mm
    return co1, co2

def compare(found, pred, tol=1e-7):
    """found: list [val, mult]; pred: dict val->mult (values may coincide). Returns (all found values predicted, residual multiplicity of gamma-branch at c)"""
    pm = {}
    for v, m in pred.items():
        k = next((kk for kk in pm if abs(kk - v) < tol), v); pm[k] = pm.get(k, 0) + m
    extra = []
    for v, m in found:
        k = next((kk for kk in pm if abs(kk - v) < tol), None)
        if k is None: extra.append([v, m]); continue
        pm[k] -= m
    return extra, {k: v for k, v in pm.items() if v != 0}

if __name__ == "__main__":
    J = int(sys.argv[1]) if len(sys.argv) > 1 else 12
    P = int(sys.argv[2]) if len(sys.argv) > 2 else 7
    res = {}
    secs = [(j, j) for j in range(1, J + 1)] + [(p, q) for p in range(0, P + 1) for q in range(0, P + 1) if p != q]
    for (p, q) in secs:
        try: o = spectra(p, q)
        except Exception as ex: res[f"({p},{q})"] = dict(error=repr(ex)); continue
        if not o["n1"]: res[f"({p},{q})"] = o; print((p, q), "no 1-forms", flush=True); continue
        c = o["c"]
        if "fun" in o: assert all(abs(v - c) < 1e-7 for v, _ in o["fun"]), (p, q, o["fun"], c)
        co1p, co2p = predict(c, o["n0"], o["n1"])
        e1, r1 = compare(o.get("co1", []), co1p)
        e2, r2 = compare(o.get("co2", []), co2p)
        # leftover in 2-forms must be only the gamma-branch value c (positive leftover = extra found at c, encoded negative here)
        gamma_mult = -sum(v for k, v in r2.items() if abs(k - c) < 1e-7)
        o.update(co1_extra=e1, co1_residual={str(k): v for k, v in r1.items()}, co2_extra=[x for x in e2 if abs(x[0] - c) > 1e-7],
                 co2_residual={str(k): v for k, v in r2.items() if abs(k - c) > 1e-7}, gamma_mult_at_c=gamma_mult + sum(m for v, m in e2 if abs(v - c) < 1e-7))
        o["ok"] = (not e1 and not r1 and not o["co2_extra"] and not o["co2_residual"])
        res[f"({p},{q})"] = o
        print((p, q), f"c={c:.4f} n0={o['n0']} n1={o['n1']} n2={o['n2']} ok={o['ok']} gamma@c={o['gamma_mult_at_c']}",
              "" if o["ok"] else f"co1 extra {e1} resid {r1} co2 extra {o['co2_extra']} resid {o['co2_residual']}", flush=True)
    json.dump(res, open(os.path.join(K.ROOT, "results", "closed170.json"), "w"), indent=1)
