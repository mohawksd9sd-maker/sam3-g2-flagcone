"""Note 171 §5 (originator: Shawn Dykes): validated interval-arithmetic invertibility bound for the gauge operator in the
tightest sectors. Skipped if the optional dependency python-flint is not installed."""
import json, os, sys
import pytest
pytest.importorskip("flint")
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "checks"))

def test_stored_bounds():
    r = {(x["k"], x["sector"]): x for x in json.load(open(os.path.join(ROOT, "results", "certify_gauge.json")))["results"]}
    assert all(x["ball_inverse_ok"] for x in r.values())
    assert r[(7, "(8,8)")]["certified_sigma_min_lower"] >= 0.627
    assert r[(8, "(9,9)")]["certified_sigma_min_lower"] >= 0.289
    assert r[(8, "(10,10)")]["certified_sigma_min_lower"] >= 0.297

def test_recompute_k7_sector_8():
    import certify_gauge as C
    x = C.certify(7, 8)
    assert x["ball_inverse_ok"] and x["certified_sigma_min_lower"] >= 0.627 and x["quadratic_fit_residual"] < 1e-8
