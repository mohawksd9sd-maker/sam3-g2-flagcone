# 05 — Order-by-order expansion of the main mode through fifth order

*Shawn Dykes. License: CC-BY-4.0. Code: `code/flag_tip_mode/` — `stageB145.py` (levels 2–4, way 2, third route), `assemble145.py`; level 5: `irrbig145.py`, `validate5_145.py`, `build5_145.py`, `level5_145.py`, `level5c_145.py`, `level5d_145.py`, `assemble5_145.py`, `assemble5d_145.py`. Results: `results145_stageB.json`, `results145_level5.json`, `results145_level5d.json`, `level5_runs/`. Tests: `tests/test_flag_tip_mode_orders2to4.py`, `tests/test_flag_tip_mode_order5.py`, `tests/test_flag_tip_mode_order5_rerun.py`. Pass rules for each stage were written down and committed before the corresponding code was run (files `criteria145*.json`).*

## 1. The expansion
Seek a one-parameter family of torsion-free G₂ structures near the vertex of the cone,

  φ_t = φ_C + Σ_{k≥1} t^k η_k,  η₁ = the main mode (doc 03),

with η_k homogeneous of rate kλ₁. At level k the equations are

  dη_k = 0,  d(Θ′(φ_C) η_k) = −d S_k,

where S_k is the order-t^k part of Θ(φ_C + Σ_{m<k} t^m η_m) not involving η_k. "Level k solvable" means a solution exists **with pure powers of r** (no log r terms), in every SU(3)-sector the source reaches. By doc 02 P5 these sectors are (j,j), j ≤ k·2.

Assumptions [A]: local formal expansion at the vertex only; only η₁ switched on; U(2)-invariance and S₃-evenness kept; free kernel components chosen minimum-norm.

## 2. Methods
- **Way 1.** Sections are sampled at points of SU(3), Θ is expanded as an exact power series along the polynomial path, and the source is projected onto sectors by a least-squares fit; solvability is decided by SVD (residual ≤ 1e-8 means solvable).
- **Way 2.** A separately coded Hitchin map (B from wedge products, an explicit metric and Hodge star), Cauchy contour coefficients instead of power-series algebra, a different sample set, and a QR range test. It reuses η₁…η_{k−1} from way 1 and the same cone-operator matrices, so it is not fully independent.
- **Level-2 third route (no sampling).** The exact Hessian of Θ contracted with η₁⊗η₁, with V⊗V split by Casimir.
- **Controls.** K1 random sources must fail; K2 the S₃-even pure-gauge (2,2) mode at rate 1.685 must be solvable; K3 the rate-0 nearly Kähler mode must be found obstructed (doc 04 §6); K4 the exact scaling must be solvable.

## 3. Levels 2–4 [C]
| level | rate | way 1 worst residual | way 2 (QR) | source way 1 vs way 2 | contour N vs 2N | sectors reached | random sources (min) |
|---|---|---|---|---|---|---|---|
| 2 | 4.358 | 1.8e-13 | all solvable | 4.1e-14 | 7.7e-15 | (0,0)…(4,4) | 0.22 |
| 3 | 6.537 | 1.5e-12 | all solvable | 3.5e-12 | 2.4e-14 | (0,0)…(6,6) | 0.14 |
| 4 | 8.716 | 1.6e-10 | all solvable | 2.0e-10 | 1.0e-13 | (0,0)…(8,8) | 0.21 |

- No log terms. Every reached sector is homogeneous-solvable both ways.
- Third route at level 2: source norms agree with way 1 to ≤ 1.5e-14; verdicts agree in every sector.
- Fit quality: relative fit residual ≤ 1.5e-13; fit condition number ≤ 8.9e3.
- Controls K1–K4 all pass (K2 worst 2.6e-11).

## 4. Level 5 [C]
Rate 5λ₁ = 10.894542. Sectors (0,0)…(10,10); the irreps (9,9) and (10,10) (dimensions 1000 and 1331) were built with the memory-lean builder of doc 01 §3 (Casimir exact to 5e-13, d∘d = 0 to 3e-13).

Four runs were needed. All are kept and reported.

| run | what changed (each change registered before its run) | outcome by its rules |
|---|---|---|
| L5a | 60 sample points (as first registered) | UNDETERMINED: the fit had 1860 unknowns and rank 1830 (condition 5e16), so the gauge control failed (0.53) — a sampling limit |
| L5b | 120 points (way 1), 140 (way 2); contour N = 64/128 | way 1: main mode solvable in every sector (worst 6.4e-10), gauge and scaling controls solvable, random sources fail (min 0.085). Way 2: main verdicts agree; gauge control contour 1.6e-10 > 1e-10 |
| L5c | way 2 only, N = 128/256, tolerances unchanged | main passes (coefficient agreement 1.46e-9, a pre-registered "reported deviation" band); gauge control fails in 3 of 11 sectors at 1.2–3.8e-8 against a 1e-8 line. Overall UNDETERMINED |
| L5d | way 2 for the gauge control with 250 points (fresh seed), with an extended-precision copy of the way-2 Hitchin map (X, 64-bit mantissa) designated in advance as the registered way 2 if a feasibility test passed; D (double) reported alongside | X feasible; **gauge X passes every unchanged tolerance** (coefficient agreement 2.77e-10, contour 3.5e-12, fit residual 9.7e-14, fit condition 174, all 11 verdicts agree). Gauge D misses the contour rule (1.8e-10) and, by the rule fixed in advance, does not override. Optional main D and main X both pass. **Outcome: SURVIVES_ORDER_5** |

**Diagnosis of the L5b/L5c shortfall (our reading).** Not contour convergence (doubling N did not move the numbers); consistent with round-off growth (the contour divides by ρ⁵ with ρ = 0.07–0.14) amplified by the fit condition number. The extended-precision rerun confirms this reading: the contour error dropped from 1.3e-10 to 3.5e-12.

## 5. Result
**Within the local formal-expansion framework at the vertex, with the symmetry assumptions of §1, the main mode η₁ extends through fifth order with pure powers of r (rates 2λ₁, …, 5λ₁), confirmed two ways at every level, with controls that detect a known obstruction and reject random sources.**

What this does not say: nothing about convergence of the series, about several modes switched on together, about orders ≥ 6 (but see docs 06–08 and the non-resonance checks in `notes/`), or about any complete G₂ manifold.

## 6. Disclosures
1. **The trivial-sector source is closed.** In (0,0), d of the projected source vanishes to round-off at every level (|D₄s|/(‖D₄‖|s|) ≤ 5e-12, against ≥ 0.035 in every other sector). A rule for this case ("source already closed") was added after the first level-2 control runs; an initial absolute threshold was replaced by a relative one and everything was rerun from level 2. The vanishing is now **proven** (doc 07), so the rule is justified.
2. Way-2 contour settings were changed twice before the final level-2–4 runs (radius rule and N); all first-pass numbers are recorded.
3. Way 2 reuses η₁…η_{k−1} from way 1.
4. At level 5, the first feasibility check of X failed on a test-setup error (it compared X at N = 16 with D at N = 32); the file is kept (`results145_level5d_validation_attempt1.json`) and the corrected comparison (same N) passed.
5. No tolerance was loosened at any stage.
