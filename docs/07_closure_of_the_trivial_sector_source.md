# 07 — The SU(3)-invariant part of the source is exactly closed at every order

*Shawn Dykes. License: CC-BY-4.0. Pure argument; the ingredients on the homogeneous flag are checked in `tests/test_exact_identities.py`.*

**Statement.** In the expansion of doc 05, with the seed η₁ invariant under the 3-cycle R_c of the Weyl group and every level solved R_c-invariantly, the projection s_k of the source S_k onto the trivial sector (0,0) satisfies d s_k = 0 for every k ≥ 2. This explains the observation in doc 05, Disclosure 1 (closure to ≤ 5e-12 at levels 2–5).

Conventions as in doc 01: dω = 3 Re Ω, d Im Ω = −2ω², φ_C = r² dr∧ω + r³ Re Ω, so ι_{r∂_r}φ_C = r³ω. Write a = kλ₁ + 4.

## 1. The form of s_k [P]
SU(3)-invariant 4-forms on C(F) of rate kλ₁ are spanned by r^a ωᵢ∧ωⱼ (i < j) and r^{a−1} dr∧Re Ω, r^{a−1} dr∧Im Ω. (On the homogeneous flag the invariant 2-forms are spanned by ω₁, ω₂, ω₃ and the invariant 3-forms by Re Ω, Im Ω.) So

  s_k = r^a (x₁ ω₂∧ω₃ + x₂ ω₃∧ω₁ + x₃ ω₁∧ω₂) + r^{a−1} dr∧(y Re Ω + z Im Ω).

## 2. Its exterior derivative [P]
- dωᵢ = Re Ω for each i and ωᵢ∧Re Ω = 0, so d(ωⱼ∧ωₖ) = 0 and d(r^a ωⱼ∧ωₖ) = a r^{a−1} dr∧ωⱼ∧ωₖ.
- d(r^{a−1} dr∧Re Ω) = −r^{a−1} dr∧d Re Ω = 0.
- d(r^{a−1} dr∧Im Ω) = −r^{a−1} dr∧d Im Ω = 2 r^{a−1} dr∧ω², and ω² = 2(ω₂∧ω₃ + ω₃∧ω₁ + ω₁∧ω₂) since ωᵢ∧ωᵢ = 0.

Hence

  d s_k = r^{a−1} dr ∧ (c₁ ω₂∧ω₃ + c₂ ω₃∧ω₁ + c₃ ω₁∧ω₂),  cᵢ = a xᵢ + 4z.

## 3. The G₂ identity at order k [P]
By doc 06 Lemma B applied to the closed structure φ_{<k}: (ι_X φ_C) ∧ dS_k = 0 for every vector field X. Take X = r∂_r, which is SU(3)-invariant, so wedging with ι_X φ_C = r³ω commutes with projection onto the (0,0) sector:

  0 = r³ ω ∧ d s_k = r^{a+2} (c₁ + c₂ + c₃) dr ∧ ω₁∧ω₂∧ω₃.

Since ω₁∧ω₂∧ω₃ = ω³/6 is a volume form on F, **c₁ + c₂ + c₃ = 0**.

Up to scale, X = r∂_r is the only SU(3)-invariant vector field: m has no T-fixed vectors, so there are no invariant vector fields tangent to F. So the identity gives exactly one scalar condition in the (0,0) sector.

## 4. Where the symmetry enters [P]
- R_c acts on F from the right, commutes with the left SU(3), preserves J, ω, Ω, and r; so R_c*φ_C = φ_C. Since Θ is natural under orientation-preserving diffeomorphisms and d commutes with pull-back, if η₁ is R_c-invariant then each η_m can be chosen R_c-invariant (average a solution over Z₃), and each S_k is R_c-invariant.
- R_c commutes with projection to (0,0) and permutes (ω₂∧ω₃, ω₃∧ω₁, ω₁∧ω₂) cyclically, so R_c-invariance forces x₁ = x₂ = x₃, hence c₁ = c₂ = c₃.
- With §3, every cᵢ = 0, so **d s_k = 0**. The transposition τ is not needed; η₁ is S₃-even (doc 03), in particular R_c-invariant. ∎

## 5. Remarks
- Without the Z₃ symmetry, §3 alone leaves the two trace-free combinations of (c₁, c₂, c₃) undetermined, so the symmetry is genuinely used.
- In the fully symmetric form s_k = c r^a ω² + c̃ r^{a−1} dr∧Im Ω (+ e r^{a−1} dr∧Re Ω), the condition reads a c + 2c̃ = 0.
- An argument testing β∧φ_C = 0 on 5-forms β is vacuous (degree 8 in dimension 7); the correct test wedges with the 2-form ι_X φ_C, as above.
- Consistency: doc 05 measured |D₄s|/(‖D₄‖|s|) ≤ 5e-12 in (0,0) at levels 2–4 and 3.7e-12 at level 5.
