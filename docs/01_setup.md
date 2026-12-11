# 01 — Setup: the flag manifold, its nearly Kähler structure, and the G₂ cone

*Shawn Dykes. Part of "SAM-3: G₂ Flag-Cone Deformations". License: CC-BY-4.0.*

Labels used throughout: **[P]** proven here (argument written out), **[C]** computed (numerical, with the stated accuracy and, where stated, two independent ways), **[R]** taken from the literature, **[A]** working assumption of the framework, **[O]** open.

## 1. The link
- F = SU(3)/T², the manifold of full flags in C³, real dimension 6. Write su(3) = t ⊕ m, with m = m₁ ⊕ m₂ ⊕ m₃ the sum of the three real root spaces (each of real dimension 2).
- **Metric.** The normal homogeneous metric g = −B/12 (B the Killing form), i.e. the 3-symmetric metric [R: Wolf–Gray; Butruille 2005]. It is the unique homogeneous strict nearly Kähler metric on F up to scale [R: Butruille 2005].
- **Almost complex structure.** J is induced by the order-3 automorphism s = diag(1, ω, ω²), ω = e^{2πi/3}, of the 3-symmetric space (code: `code/flag_tip_mode/flag145.py`, `nk_structure`).
- **Nearly Kähler equations.** In the normalisation of Moroianu–Nagy–Semmelmann and Foscolo,

  dω = 3 Re Ω,  d Im Ω = −2 ω∧ω,  ω∧Re Ω = ω∧Im Ω = 0,

  with scalar curvature 30 and Ric = 5g [R: MNS 2008, eq. (24); Foscolo 2017].
- **Root-space splitting.** ω = ω₁ + ω₂ + ω₃ with ωᵢ the restriction of ω to mᵢ. On the homogeneous flag, dωᵢ = Re Ω for each i, ωᵢ∧ωᵢ = 0 and d(ωᵢ∧ωⱼ) = 0 **[C: exact to 1e-12, `tests/test_exact_identities.py`]**.

**Code convention.** The check code works with Ω_code = −Ω, so that φ_C = r³ Re Ω_code − r² dr∧ω, dω = −3 Re Ω_code and d Im Ω_code = 2ω². This is the overall sign change φ ↦ −φ (orientation reversal), under which the torsion-free equations dφ = 0, dΘ(φ) = 0 are invariant. Nothing below depends on the choice.

## 2. The cone
- C(F) = (0, ∞) × F with g_C = dr² + r² g.
- **G₂ structure.** φ_C = r² dr∧ω + r³ Re Ω. It is closed: d(r² dr∧ω) = −3 r² dr∧Re Ω and d(r³ Re Ω) = 3 r² dr∧Re Ω. Its dual 4-form ψ_C = Θ(φ_C) = ∗φ_C is also closed, so g_C has holonomy in G₂ [R: Bryant 1987; Bryant–Salamon 1989].
- C(F) is the asymptotic cone at infinity of the complete Bryant–Salamon metric on Λ²₋CP² [R: Bryant–Salamon 1989]. It is one of the three homogeneous G₂ cones over the homogeneous nearly Kähler 6-manifolds other than S⁶ (the others are over CP³ and S³×S³).

## 3. Harmonic analysis
- Every SU(3)-equivariant k-form on F in the V-isotypic part is A ∈ Hom_T(V, Λᵏm*) ⊗ V, by Frobenius reciprocity. The exterior derivative acts on Hom_T(V, Λ•m*) by an explicit finite matrix.
- Irreps V(p,q) of SU(3) are built as top Casimir eigenspaces of Symᵖ C³ ⊗ Sym^q (C³)* (`code/flag_spectrum_and_symmetries/harm115.py`, `code/flag_tip_mode/flag145.py`). For the large irreps (9,9) and (10,10) a memory-lean builder was used (`irrbig145.py`), validated against the original construction for (j,j), j = 1, …, 6.
- **Function Laplacian.** On V(k,l) the function Laplacian is (4/3)(k² + kl + l² + 3k + 3l) **[C: checked against the direct Laplacian to 7e-12]**. For (1,1), (3,0), (2,2), (4,1), (3,3) this gives 12, 24, 32, 48, 60.
- Hom_T was computed two ways (weight matching, and the null space of the Kronecker equivariance operator); they agree to 1e-15 **[C]**.

## 4. Rates
- A form η on the cone is **homogeneous of rate λ** if |η|_{g_C} = c·r^λ along rays (Karigiannis–Lotay convention; φ_C itself has rate 0). Positive rates are the ones relevant to conically singular (CS) G₂ structures converging to C(F) at the vertex r → 0 [R: Karigiannis–Lotay 2020, §3.3].
- **Indicial relation.** Homogeneous closed and coclosed 3-forms of rate λ built from a coexact 2-form on the link with d*d-eigenvalue μ satisfy

  (λ + 3)(λ + 4) = μ

  [R: Karigiannis–Lotay 2020, normalisation with Ric = 5g on the link].

## 5. The number at the centre of this repository
λ₁ = (−7 + √129)/2 ≈ 2.178908 is the positive root of (λ+3)(λ+4) = 32. **[P]** It is irrational, and no multiple kλ₁ (k ≥ 1) is an integer, since √129 is irrational. Its multiples 2λ₁, …, 5λ₁ are 4.357817, 6.536725, 8.715633, 10.894542.

## References
See `references.bib`: MNS2008, Foscolo2017, KarigiannisLotay2020, BryantSalamon1989, Bryant1987, Butruille2005, GrayWolf1968.
