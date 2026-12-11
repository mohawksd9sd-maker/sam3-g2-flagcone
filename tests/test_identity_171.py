"""Note 171 (originator: Shawn Dykes): exact normal-form proof of the Y-branch identity on SU(3)/T^2."""
import json, os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "checks"))

def test_identities_exact():
    import identity171 as T
    r = T.report()
    for key in ("I0_dd0", "I1_hodge_eq_cas_minus_S", "I2_S_minus_JSJ_eq_-4", "I3_Sminus_sq",
                "control_wrong_constant_fails", "control_without_JddJ_fails"):
        assert r[key] is True, key

def test_sector_realisation_matches():
    v = json.load(open(os.path.join(ROOT, "results", "validate171.json")))
    assert all(s["match"] for s in v["sectors"]) and len(v["sectors"]) >= 6
    assert all(s["hodge_plus_S_minus_c"] < 1e-10 for s in v["sectors"])
    assert all(v["controls"].values())
