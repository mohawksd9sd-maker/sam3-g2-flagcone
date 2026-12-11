"""Same checks as kcheck.run(k), but (a) memory-lean SU(3) irreps (j,j) for large j (sparse generators, the projector S
freed early, Casimir verified on random vectors instead of a dense product) and (b) per-sector incremental saving to
results/k{k}_partial.json, assembled into results/k{k}.json at the end. Needed because k=8, sector (16,16) was OOM-killed
(13 GB) in the dense builder. Mathematics unchanged. Originator: Shawn Dykes."""
import sys, os, json, time, gc
import numpy as np, scipy.sparse as sps
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import kcheck as K
IB, F, SA, G = K.IB, K.F, K.SA, K.F.G

def irrep_jj_lean(j):
    bA, _ = IB.fock_basis(j); n = len(bA)
    Cn = sum(sps.kron(IB.annihilator(j, i), IB.annihilator(j, i), format="csr") for i in range(3)).tocsc()
    wts = [tuple(np.array(a) - np.array(c)) for a in bA for c in bA]
    groups = {}
    for k, w in enumerate(wts): groups.setdefault(w, []).append(k)
    rows_, cols_, vals_ = [], [], []; col = 0
    for w, ks in groups.items():
        sub = Cn[:, ks].toarray(); r = np.nonzero(np.abs(sub).sum(axis=1))[0]
        sub = sub[r] if r.size else np.zeros((0, len(ks)))
        N = SA.null(sub) if sub.shape[0] else np.eye(len(ks))
        for c in range(N.shape[1]):
            nz = np.nonzero(np.abs(N[:, c]) > 0)[0]
            rows_ += [ks[t] for t in nz]; cols_ += [col] * len(nz); vals_ += list(N[nz, c]); col += 1
    S = sps.csc_matrix((vals_, (rows_, cols_)), shape=(n * n, col), dtype=complex)
    assert col == F.dim_formula(j, j)
    gen = lambda X: sps.kron(IB.fock_sparse(j, X), sps.identity(n), format="csr") + sps.kron(sps.identity(n), IB.fock_sparse(j, X.conj()), format="csr")
    SH = S.conj().T.tocsr()
    f = lambda X: (SH @ (gen(X) @ S)).toarray()
    V = {"m": [f(X) for X in G.m], "h": [f(X) for X in G.h], "dim": col}
    del S, SH; gc.collect()
    rng = np.random.default_rng(0); v = rng.standard_normal(col) + 1j * rng.standard_normal(col)
    Cv = -sum(M @ (M @ v) for M in V["m"] + V["h"]); cas = float(np.real(np.vdot(v, Cv) / np.vdot(v, v)))
    return V, cas, float(np.abs(Cv - cas * v).max() / np.abs(v).max())

def main(k, jlean=15):
    IB_orig = IB.irrep_jj
    IB.irrep_jj = lambda j: irrep_jj_lean(j) if j >= jlean else IB_orig(j)
    mu_k, Q, S_, N = K.Qk(k); lamk = k * K.lam1
    part = os.path.join(K.ROOT, "results", f"k{k}_partial.json")
    res = json.load(open(part)) if os.path.exists(part) else dict(originator="Shawn Dykes", k=k, lambda_k=lamk, mu_k=str(mu_k),
              Q_k=str(Q.as_expr()), sum_coeff=S_, N_k=N, sectors={}, sector_secs={})
    t0 = time.time()
    for j in range(0, 2 * k + 1):
        key = f"({j},{j})"
        if key in res["sectors"]: continue
        ts = time.time()
        V, b, d, cas = K.build_sector(j, j); op = dict(pq=(j, j), b=b, d=d, cas=cas, dim=V["dim"], swap=None)
        del V; gc.collect()
        r = dict(dim=op["dim"], casimir=cas, indicial=K.indicial_roots(op))
        r["check1"] = K.check1(b, d, mu_k, Q, k); r.update(K.check23(op, lamk))
        r["pass"] = dict(nonresonance=bool((r["check1"]["divides"] is False or (r["check1"]["divides"] is None and r["check1"]["certified_nonroot"])) and r["pencil"]["no_jump"]),
                         family_c=r["family_c"].get("full_rank"), gauge=r["gauge"]["invertible"])
        res["sectors"][key] = r; res["sector_secs"][key] = round(time.time() - ts, 1)
        json.dump(res, open(part, "w"), indent=1, default=str)
        print(f"k={k} {key} dim {op['dim']} pass {r['pass']} sep {r['check1'].get('min_sep_from_roots_of_Qk')} famc {r['family_c'].get('rank_c')}/{r['family_c'].get('expected_c')} sv {r['family_c'].get('smallest_sv_rel_c')} gauge minsv {r['gauge'].get('smallest_sv_rel')} dist {r['gauge'].get('dist_lamk_to_nearest_root')} [{time.time()-ts:.0f}s]", flush=True)
        del op, b, d; gc.collect()
    res["all_pass"] = all(all(v["pass"].values()) for v in res["sectors"].values())
    res["secs"] = round(sum(res["sector_secs"].values()), 1)
    json.dump(res, open(os.path.join(K.ROOT, "results", f"k{k}.json"), "w"), indent=1, default=str)
    print("ALL PASS" if res["all_pass"] else "NOT ALL PASS", "total sector secs", res["secs"], flush=True)

if __name__ == "__main__":
    main(int(sys.argv[1]), int(sys.argv[2]) if len(sys.argv) > 2 else 15)
