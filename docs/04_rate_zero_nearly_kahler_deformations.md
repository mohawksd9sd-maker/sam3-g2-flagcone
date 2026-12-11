# 04 — The rate-0 modes: nearly Kähler deformations of the link and Foscolo's obstruction, reproduced

*Shawn Dykes. License: CC-BY-4.0. Code: `code/flag_nk_second_order/quad116.py` (uses `code/flag_spectrum_and_symmetries/harm115.py`), runtime about 14 s. Results: `results_quad116.json`, `log_quad116.txt`. Tests: `tests/test_flag_nk_second_order.py`, `tests/test_exact_identities.py`.*

This note is a control. Everything in it is known [R: MNS 2008; Moroianu–Semmelmann 2010; Foscolo 2017]. It is reproduced from first principles because the same code base is then used for the positive-rate mode (docs 05–06), and because it shows the method detects a genuine obstruction.

## 1. Known results
- **MNS 2008, Thm 4.1.** For a strict nearly Kähler 6-manifold other than the round S⁶, infinitesimal nearly Kähler deformations modulo diffeomorphisms ≅ primitive coclosed (1,1)-forms with Δ = 12 (= 2·scal/5).
- **Moroianu–Semmelmann 2010.** On the flag F this eigenspace is su(3), 8-dimensional; the explicit forms are σ̂_ξ = (i/2)(v₃ θ₁θ̄₁ + v₂ θ₂θ̄₂ + v₁ θ₃θ̄₃) (as quoted in Foscolo 2017, §5.2, citing MS 2010, Cor. 6.1).
- **Foscolo 2017, Thm 5.10.** Every infinitesimal nearly Kähler deformation of the flag is obstructed at second order.
- On the cone these are the rate-0 (1,1) modes of doc 02.

## 2. Validation of the set-up [C]
- In Foscolo's frame (e¹…e⁶ dual to E₁₂−E₂₁, …, metric −B/12; θ₁ = e²−ie¹, θ₂ = e⁴+ie³, θ₃ = e⁶−ie⁵; ω₀ = (i/2)Σθⱼθ̄ⱼ, Ω₀ = θ₁θ₂θ₃): dω₀ = 3 Re Ω₀ and d Im Ω₀ = −2ω₀², both with error 0; Re Ω₀ ∧ Im Ω₀ = 4 vol.
- σ̂_ξ is T-equivariant (error 0), coclosed (1e-15), primitive of type (1,1) (error 0), with Δσ̂ = 12σ̂ (residual 5e-15). It is exactly the rate-0 (1,1) mode of doc 02.

## 3. The quadratic terms [C]
- **Q₄ (algebraic).** From Foscolo eq. (5.8): ω₀ ∧ Q₄(σ) = σ̂ ∧ σ̂, inverted with the Lefschetz map.
- **Q₃ (numerical).** An independent Hitchin dual of stable 3-forms, K_ρ(v) = A(ι_vρ ∧ ρ), J = K/√(−λ). Checks: it returns Im Ω₀ from Re Ω₀; it is exact on rotated and randomly perturbed decomposable forms (1e-15); its linear term is −∗ρ (1e-9). Q₃ is the Richardson-extrapolated second derivative, polarised.
- **Pointwise integrand.** f_ξ([e]) = 12⟨Q₄(σ_ξ), σ̂_ξ⟩ − 3⟨Q₃(ρ_ξ), ∗dσ̂_ξ⟩ = −72 v₁v₂v₃ − 256 Re(z₁z₃z̄₂) (fit residual 2e-13).
  - The Q₄ coefficient −72 agrees with Foscolo.
  - For the second term Foscolo's paper prints −4. With the definitions as we read them, our derivatives of the vᵢ come out exactly 4 times the printed dvᵢ; the Q₃ term is cubic, and 4³ = 64 = 256/4. We read this as a normalisation difference (possibly on our side), not a difference in the geometry. **His proof is unaffected**: it uses only that both monomials have the same signs as in i·det ξ = v₁v₂v₃/8 − … + 2Re(z₁z₃z̄₂), which holds with either coefficient. *(Flagged for expert check.)*

## 4. Exact SU(3) average [C, P]
- The Ad-invariant trilinear forms on su(3) are spanned by the d-tensor and the f-tensor.
- ⟨f_ξ⟩ = κ·d(ξ, ξ, ξ′) with **κ = 19.2** in these units (9.6 from Q₄, 9.6 from Q₃); the f-component is 2e-16. Monte Carlo over 40 000 Haar points gives 1023.3 ± 7.2 against the exact 1023.63. Φ(ξ, ξ) = −115.2·i·det ξ, a nonzero multiple of the cubic invariant, as in Foscolo §5.4.
- **The obstruction map is Ob(ξ) = κ·i(ξ²)₀** (traceless part of ξ²). By SU(3)-equivariance Hom_{SU(3)}(Sym² su(3), su(3)) is one-dimensional, so this form is forced **[P]**.
- **[P]** For traceless Hermitian H with eigenvalues λᵢ, Σλᵢ⁴ = (Σλᵢ²)²/2, hence |(H²)₀|² = |H|⁴/6 for every H. So |Ob| is constant on spheres and vanishes only at ξ = 0. Numerically |Ob(ξ)| = 44.34050067 for every unit ξ (2000 samples, spread 1e-8). This reproduces Foscolo's Thm 5.10.

## 5. Restriction to symmetric subspaces [C, P]
- On W₅ = i·(real symmetric traceless) (the τ-even subspace of doc 03 §5): min = max |Ob| = 44.34050067 on the unit sphere (Nelder–Mead over 30 starts agrees); the component on the τ-odd so(3) is ≤ 1e-14; Ob(ξ) is aligned with i(ξ²)₀ to 1e-12.
- Under SO(3) (the centraliser of K), W₅ is spin 2; Sym²W₅ = spin 0 ⊕ 2 ⊕ 4; dim Hom_{SO(3)}(Sym²W₅, W₅) = 1 and dim Hom_{SO(3)}(Sym²W₅, so(3)) = 0. The rigidity comes from SU(3)-equivariance of the link problem; τ alone imposes no constraint (all 75 maps are τ-equivariant).
- **Consequence.** No nonzero rate-0 direction survives to second order, on the full su(3) or on any symmetric subspace. Since the quadratic map vanishes only at 0, no third-order question arises.

## 6. The same obstruction seen by the order-by-order solver (control K3 of doc 05)
The order-by-order code of doc 05, run on the rate-0 mode, finds level 2 **not** solvable, in the (1,1) sector only, with relative residual 0.6547 = √(3/7) (to 1e-12), the same two ways and by a third route with no sampling. The (1,1) sector would need an r⁰ log r term, i.e. a non-conical correction. This is the expected consequence of Foscolo's theorem, and it shows the solver is not blind to obstructions.

## 7. Relation to the main mode
The main mode η₁ (doc 03) differs from these in every respect: it lies in (2,2), not (1,1); it has rate λ₁ ≈ 2.18 > 0, not 0; and it does not change the link's nearly Kähler structure (it is a deformation of the cone near its vertex, not of the cross-section). See doc 10.
