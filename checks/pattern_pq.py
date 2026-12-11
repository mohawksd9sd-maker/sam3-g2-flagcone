"""(a) Which SU(3) sectors (p,q) carry U(2)-invariant vectors (the level-k source is U(2)-invariant)?
(b) Closed form of the link-operator spectrum in sectors (j,j). Originator: Shawn Dykes."""
import sys, os, json, math
os.environ.setdefault("OMP_NUM_THREADS", "2")
import numpy as np, sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import kcheck as K
F, SA, G = K.F, K.SA, K.F.G
out = {"u2_invariants": {}, "spectrum": {}}
for p in range(0, 7):
    for q in range(0, 7):
        if (p, q) == (0, 0): out["u2_invariants"]["(0,0)"] = 1; continue
        V, lab, cas = F.irrep(p, q)
        N = SA.null(np.vstack([V["f"](X) for X in SA.U2]))
        out["u2_invariants"][f"({p},{q})"] = int(N.shape[1])
print("U(2)-invariant dims:", {k: v for k, v in out["u2_invariants"].items() if v}, flush=True)
print("nonzero off-diagonal:", [k for k, v in out["u2_invariants"].items() if v and k.split(',')[0][1:] != k.split(',')[1][:-1]], flush=True)
J = int(sys.argv[1]) if len(sys.argv) > 1 else 8
for j in range(0, J + 1):
    V, b, d, cas = K.build_sector(j, j)
    n1, n2 = len(b[1]), len(b[2])
    Kn = SA.null(d[1].conj().T) if n1 else np.eye(n2)
    L2 = Kn.conj().T @ (d[2].conj().T @ d[2]) @ Kn; ev = np.linalg.eigvalsh((L2 + L2.conj().T) / 2)
    C = 4 * j * j + 8 * j
    groups = []
    for e in sorted(ev):
        if groups and abs(e - groups[-1][0]) < 1e-7: groups[-1][1] += 1
        else: groups.append([e, 1])
    pred_irr = [C + 7 - math.sqrt(16 * (j + 1) ** 2 + 9), C + 7 + math.sqrt(16 * (j + 1) ** 2 + 9)]
    pred_rat = sorted(set([C - 2 * (j - 1), C, C + 6, C + 2 * j + 6])) if j >= 1 else []
    rec = dict(cas=C, n_coclosed=len(ev), eigs=[[round(e, 9), m] for e, m in groups])
    irr = [(e, m) for e, m in groups if abs(e - round(e)) > 1e-6]
    rat = [(int(round(e)), m) for e, m in groups if abs(e - round(e)) <= 1e-6]
    rec["irrational_match_formula"] = bool(len(irr) == (2 if j >= 1 else 0) and all(min(abs(e - x) for x in pred_irr) < 1e-8 for e, _ in irr))
    rec["irrational_multiplicities"] = [m for _, m in irr]
    rec["rational"] = rat
    D = 16 * (j + 1) ** 2 + 9; sf = sp.factorint(D); sqf = 1
    for pr, ex in sf.items():
        if ex % 2: sqf *= pr
    rec["disc_over_4"] = D; rec["squarefree_part"] = sqf
    out["spectrum"][str(j)] = rec
    print(f"j={j} cas {C} n={len(ev)} rational {rat} irrational {[(round(e,6),m) for e,m in irr]} formula_ok {rec['irrational_match_formula']} D/4={D} sqfree={sqf}", flush=True)
json.dump(out, open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results", "pattern_pq.json"), "w"), indent=1)
