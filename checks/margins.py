"""margins per k from results/k*.json (originator: Shawn Dykes)"""
import json, sys
for k in sys.argv[1:]:
    r = json.load(open(f"results/k{k}.json")); S = r["sectors"]
    mn = lambda key, sub: min((v[sub].get(key), s) for s, v in S.items() if v[sub].get(key) is not None)
    print(f"k={k} all_pass={r['all_pass']} secs={r.get('secs')} minsep={mn('min_sep_from_roots_of_Qk','check1')} "
          f"famc_minsv={mn('smallest_sv_rel_c','family_c')} gauge_minsv={mn('smallest_sv_rel','gauge')} gauge_dist={mn('dist_lamk_to_nearest_root','gauge')}")
