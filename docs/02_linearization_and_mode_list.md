# 02 — The linearised problem and the mode list of C(F) below rate 4.33

*Shawn Dykes. License: CC-BY-4.0. Code: `code/flag_tip_mode/stageA145.py` (with `flag145.py`); `code/flag_spectrum_and_symmetries/obstr115.py`. Results: `results145_stageA.json`, `results_obstr115.json`. Tests: `tests/test_flag_tip_mode_orders2to4.py`, `tests/test_flag_spectrum_and_symmetries.py`.*

## 1. The equations
A G₂ structure φ is torsion-free iff dφ = 0 and dΘ(φ) = 0, where Θ(φ) = ∗_φ φ is Hitchin's (nonlinear) map [R: Hitchin 2000; Bryant 2005]. Θ is extended holomorphically to complex 3-forms near φ_C so that complex sections can be used in the computations [A].

Linearising at φ_C, a 3-form η is an infinitesimal torsion-free deformation iff

  dη = 0 and d(Θ′(φ_C) η) = 0.

The pure-gauge solutions are η = L_X φ_C = d(ι_X φ_C) for vector fields X.

**Matrix pencil.** On homogeneous forms of rate λ in a fixed SU(3)-isotypic sector W, the cone exterior derivative is a matrix D_m(λ), affine in λ (Karigiannis–Lotay Lemma 4.38 conventions). The linearised system is the pencil

  M(λ) = [ D₃(λ) ; D₄(λ) Θ′ ] : Ω³_W(λ) → Ω⁴_W(λ) ⊕ Ω⁵_W(λ).

A **genuine mode** at rate λ is a kernel vector of M(λ) that is not pure gauge.

**Caution [C].** Closed-and-coclosed 3-forms agree with kernel vectors of M(λ) only on the Λ³₂₇ part. Several closed-and-coclosed candidates on the CP³ cone fail d(Θ′x) = 0 by O(1) (doc 11 §5). Every mode used below was tested against the exact linearisation M(λ), not only against the closed-and-coclosed system.

## 2. The scan
- All irreps (k,l), k ≥ l (conjugates give the same rates), with function-Laplacian eigenvalue ≤ 100: 22 irreps.
- **Completeness.** The list is complete below rate 4.33. This follows from a Weitzenböck bound μ ≥ Cas − 4√Cas (constant t = 4.000, min P₀ = 0) **[C; the bound's formula was checked against the direct Laplacian to 7e-12]**.
- d∘d = 0 to 1e-13. Mode counts and gauge parts agree two ways in every irrep **[C]**.

## 3. Mode list of C(F), rates in (−3, 4.33)
| rate λ | irrep | genuine | pure gauge | U(2)-invariant? | S₃ behaviour of the U(2)-invariant part (doc 03) |
|---|---|---|---|---|---|
| −0.228 | (1,1) | 0 | 2 | yes | gauge |
| 0 | (0,0) | 0 | 1 | yes | the dilation r∂_r (counted as gauge: L_{r∂_r}φ_C = 3φ_C) |
| 0 | (1,1) | 1 | 0 | yes | S₃-even: the 8 infinitesimal nearly Kähler deformations of the link (doc 04) |
| 0.772 | (1,1) | 0 | 2 | yes | gauge |
| 1 | (1,1) | 1 | 0 | yes | Z₃-even, odd under the transposition τ |
| 1, 1.292, 2 | (3,0) | 0 | 1, 2, 1 | no | — |
| 1.685, 2, 2.685 | (2,2) | 0 | 3 each | yes | gauge |
| 1.772 | (1,1) | 2 | 0 | yes | 2-dimensional standard representation of S₃ (no even vector) |
| **2.179 = λ₁** | **(2,2)** | **3** | 0 | yes | **exactly one S₃-even direction: the main mode** |
| 2.292, 3 | (3,0) | 2, 1 | 0 | no | — |
| 2.865, 3.211, 3.865 | (4,1) | 0 | 2, 4, 2 | no | — |
| 3 | (2,2) | 3 | 0 | yes | Z₃-even, τ-odd |
| 3.446 | (4,1) | 3 | 0 | no | — |
| 3.639, 4 | (3,3) | 0 | 4, 5 | yes | gauge |
| 3.685 | (2,2) | 3 | 0 | yes | one S₃-even direction |

"Genuine" and "pure gauge" are multiplicities (in units of the irrep). "U(2)-invariant" refers to the centraliser U(2) of the circle in doc 03.

## 4. Checks made in advance
- P1: function Laplacian = (4/3)(k²+kl+l²+3k+3l) on all 8 irreps that carry functions — passes.
- P2: no genuine mode in (−3, 0) — passes.
- P3: at rate 0 the genuine modes are exactly one copy of su(3) = (1,1), plus the scaling — passes. This agrees with Karigiannis–Lotay Prop. 6.3 and with Moroianu–Semmelmann [R].
- P5: U(2)-invariant vectors occur only in the sectors (k,k), one in each — passes. (This is the Cartan–Helgason statement for the symmetric pair (SU(3), S(U(1)×U(2))): the spherical representations of CP² = SU(3)/U(2) are the V(p,p), each with a one-dimensional fixed space [R].)
- P4 **failed**, and the failure is a correction to earlier wording: an earlier note called the rate-1.772 (1,1) mode pure gauge. The exact linearisation finds it genuine (2 copies). The pure-gauge (1,1) modes sit at rate 0.772 (μ = 18): they are d of the harmonic functions r^{1.772}, whose rate as functions is one higher than the rate of the resulting 3-forms. Nothing in the rate window (−3, 0] used in doc 04 is affected.

## 5. Window (−3, 0] and the rate −0.228
- In (−3, 0]: the scaling, two copies of su(3) at −0.228 (pure gauge, 16 directions), and the nearly Kähler modes at 0 (8 directions) **[C]**.
- The rate −0.228 equals (−9 + √73)/2, the root of (λ+2)(λ+7) = 12, which is the Karigiannis–Lotay "function mode" rate; it contributes nothing to their obstruction count [R: KL 2020; C: match to 1e-6].
- For μ > 0, λ₋ < −4 < −3 < λ₊, so no non-trivial sector contributes a mode in (−4, −3) **[P]**. In the trivial sector, μ = 0 gives H²(F) (dimension 2) at rates −3 and −4.

## 6. Spectrum by sector (lowest coexact 2-form eigenvalues)
| V | function Laplacian ν | lowest μ (rate λ₊) | notes |
|---|---|---|---|
| (0,0) | 0 | 0 (−3/−4), 12 (0) | μ = 0: H²(F), dim 2; μ = 12: ω itself (the scaling) |
| (1,1) | 12 | 10.456 (−0.228), 12 (0) | μ = 12, primitive (1,1), multiplicity 1: the 8 nearly Kähler deformations; μ = 27.544 gives λ = 1.772 |
| (3,0)+(0,3) | 24 | 20 (1.000) | μ = 42 gives λ = 3 |
| (2,2) | 32 | 26.63 (1.685) | μ = 32 gives λ₁ |
| (4,1)+(1,4) | 48 | 40.27 (2.866) | — |
| (3,3) | 60 | 50.72 (3.639) | — |
