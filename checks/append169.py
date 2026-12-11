"""Append the k-section to notes/169 from results/k{k}.json. Originator: Shawn Dykes."""
import json, sys, os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
k = int(sys.argv[1]); r = json.load(open(os.path.join(ROOT, "results", f"k{k}.json")))
L = [f"\n## k = {k}: {'all three checks pass in every sector' if r['all_pass'] else 'NOT all checks pass (see table)'} (appended automatically from `results/k{k}.json`)",
     f"λ_{k} = {k}λ₁ ≈ {r['lambda_k']:.6f}, μ_{k} = {r['mu_k']}. **Q_{k}(μ) = {r['Q_k'].replace('**','^')}, N_{k} = {r['N_k']}**, discriminant {r['disc']} = 129·{7*k*(k-1)}².", "",
     "| sector | dim | irrational factors of P_j (each to power j+1 if the pattern holds) | Q_k ∣ P_j | min sep | pencil ker at / generic | indicial roots that are mλ₁ | (c) rank | rank Y | gauge size | gauge min s.v. | dist to det root | pass |",
     "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
for s, v in r["sectors"].items():
    c = v["check1"]; quad = sorted({(f[2], f[1]) for f in c.get("factors", []) if f[2] and "**2" in f[2]})
    qs = ", ".join(f"({q.replace('**','^')})^{m}" for q, m in quad) or "none"
    fc = v["family_c"]; g = v["gauge"]; p = v["pencil"]; ind = v.get("indicial", {})
    L.append(f"| {s} | {v['dim']} | {qs} | {'no' if c['divides'] is False else c['divides']} | {c.get('min_sep_from_roots_of_Qk') and round(c['min_sep_from_roots_of_Qk'],3)} | {p['kernel_at']} / {p['kernel_generic'][0]} | {ind.get('integer_multiples_of_lambda1')} | {fc.get('rank_c')}/{fc.get('expected_c')} | {fc.get('rankY_at')} (generic {max(fc.get('rankY_generic') or [0])}) | {g.get('size')} | {g.get('smallest_sv_rel') and round(g['smallest_sv_rel'],4)} | {g.get('dist_lamk_to_nearest_root') and round(g['dist_lamk_to_nearest_root'],4)} | {'yes' if all(v['pass'].values()) else 'NO ' + str(v['pass'])} |")
L.append(f"\nControl at k = 1 in (2,2): {r.get('control_k1')}. Run time {r.get('secs','?')} s.")
open(os.path.join(ROOT, "notes", "169_Flag_Cone_Checks_At_k_lambda1.md"), "a").write("\n".join(L) + "\n")
