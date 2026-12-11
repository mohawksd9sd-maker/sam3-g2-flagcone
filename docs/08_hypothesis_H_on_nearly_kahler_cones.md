# 08 — Hypothesis H_i holds at generic weight on any nearly Kähler cone; H_ii reduces to finite checks

*Shawn Dykes. License: CC-BY-4.0. Status: proof, with one input taken from the literature (§3) — expert review requested. Gaps in earlier drafts are repaired below (§4, §5).*

## 1. Set-up
L a 6-dimensional nearly Kähler link (not the round S⁶), C(L) its G₂ cone, W a finite-dimensional isotypic block for the isometry group, λ a weight. Let d_m be the dimension of W-equivariant m-forms on L at a point, so d_m = d_{6−m}. Weight-λ cone m-forms in W have dimension d_m + d_{m−1} (from Ω^m = Λ^m ⊕ dr∧Λ^{m−1}). M(λ) = [D₃(λ); D₄(λ)Θ′] maps Ω³_W → Ω⁴_W ⊕ Ω⁵_W (doc 02).

## 2. Step 1: exactness at generic weight [P]
By Cartan's formula L_{r∂_r} = d ι_{r∂_r} + ι_{r∂_r} d acts on weight-λ m-forms as a nonzero scalar for generic λ, so the cone de Rham complex on W is exact there. Hence rank D_m = d_m, the left null space of D₃ has dimension d₄, and that of D₄ has dimension d₅. Families (a) and (b) of doc 06 contribute d₄ + d₅ rows.

## 3. Step 2: total dimension of the left null space [P, given (K)]
**Input (K).** At generic λ, ker M(λ) consists exactly of the pure-gauge forms L_X φ_C, X a W-equivariant vector field of the matching weight. This follows from the cone deformation theory of Karigiannis–Lotay [R: KL 2020, §4 (Hodge theory on cones and discreteness of indicial roots)]; it is broken into three parts in §6.

Then dim ker M = d₁ + d₀ and

  dim ker M(λ)ᵀ = (d₅ + 2d₄ + d₃) − (d₃ + d₂ − d₁ − d₀) = d₅ + d₄ + d₁ + d₀,

using d₄ = d₂. So the G₂ rows (c) must supply exactly d₁ + d₀ = dim Ω⁶_W rows.

## 4. Step 3: the G₂ rows have the full count [P]
Family (c): y_ξ(u, v) = ⟨ξ, G(u, v)⟩ with G(u, v) = [X ↦ (ι_Xψ_C)∧u + (ι_Xφ_C)∧v] ∈ Ω⁶_W. These are left-null rows by the linearised identity of doc 06, Lemma B.

Let P(v) = [X ↦ (ι_Xφ_C)∧v]. Pointwise, Λ⁵ = Λ⁵₇ ⊕ Λ⁵₁₄; by Schur, P vanishes on Λ⁵₁₄ and is an isomorphism Λ⁵₇ → Λ⁶ (a test vector confirms P ≠ 0). In an orthonormal coframe φ_C has r⁰ components and a weight-λ 5-form has r^λ components, so P maps weight λ to weight λ with no mixing of powers of r and no derivatives. P is equivariant because g*φ_C = φ_C, and taking W-intertwiners for a compact group preserves surjectivity. **So P : Ω⁵_W(λ) → Ω⁶_W(λ) is onto for every λ, and family (c) has dimension exactly d₀ + d₁.**

## 5. Step 4: (c) is independent of (a) and (b) at generic λ [P]
- The rank of (a) ∪ (b) ∪ (c) is the rank of a matrix with entries polynomial in λ, so independence either fails for all λ or only at the finitely many roots of a nonzero minor. It therefore suffices to prove it at one λ.
- Suppose ⟨ξ, G(u, v)⟩ = w(du) + w′(dv) for all (u, v). Taking u = 0 and v = dβ (every closed v is exact at generic weight) gives ⟨ξ, G(0, dβ)⟩ = 0 for all β. Represent ξ by η_ξ ∈ Λ⁵₇ and write ∗η_ξ = ι_Yφ_C. The condition says that the transpose of d annihilates η_ξ.
- At fixed weight, the transpose of d : Ω⁴_W(λ) → Ω⁵_W(λ) is the codifferential plus an algebraic radial term proportional to (2λ + 9) ι_{∂_r}. **At λ = −9/2 this term vanishes**, the condition becomes d∗η_ξ = 0, i.e. d(ι_Yφ_C) = L_Yφ_C = 0 with Y of weight −7/2. Cartan exactness holds there (λ + 4 and λ + 5 are nonzero).
- A nonzero homogeneous Y with L_Yφ_C = 0 is a Killing field preserving φ_C. On C(L) with L ≠ S⁶ these come from automorphisms of the link and have a single integer weight; translations exist only for the flat cone over S⁶. Weight −7/2 is neither, so Y = 0 and ξ = 0.
- Hence independence holds at λ = −9/2 and so at generic λ. ∎

**Correction to an earlier draft.** An earlier version claimed that the finitely many exceptional weights of Step 4 are integers, so that the irrational target weights kλ₁ would avoid them automatically. That is not proven: the exceptional weights are roots of a minor and are algebraic numbers not known to be integers. The claim is withdrawn and replaced by a direct finite check (§7).

## 6. Input (K) in three parts
1. **Gauge injectivity [P].** L_Xφ_C = 0 forces X to be Killing for g_C. For CP³ and SU(3)/T² these are the link automorphisms of (ω, Ω), at a single integer weight. So X ↦ L_Xφ_C is injective away from a finite set of weights.
2. **Gauge fixing [P].** Impose π₇(d∗η̃) = 0; this is d₁ + d₀ equations for the d₁ + d₀ unknowns in X. The operator X ↦ π₇ d∗d(ι_Xφ_C) on weight-λ W-forms is a square matrix polynomial in λ. As λ → ∞ its λ² coefficient is the principal symbol at the radial covector ξ = dr: σ(ξ)X = π₇ ι_{ξ♯}(ξ ∧ ι_Xφ_C), up to sign, and ⟨σ(ξ)X, ι_Xφ_C⟩ = |ξ ∧ ι_Xφ_C|². For X ≠ 0, ι_Xφ_C is a 2-form of rank 6, so ξ ∧ ι_Xφ_C ≠ 0 for ξ ≠ 0. So σ(dr) is injective, hence invertible, and the determinant is a nonzero polynomial in λ: **the gauge-fixing equation is uniquely solvable except at finitely many λ in each W.** (A simplified closed form for this operator that appeared in a draft is not used.)
3. **Discreteness [R].** Gauge-fixed solutions are harmonic on the cone and reduce to (λ+3)(λ+4) = eigenvalue of a link operator on W, so indicial roots are finite in each W [R: KL 2020, §4]. *The exact proposition number for this statement has not been pinned down here.*

## 7. Result
- **H_i holds in every sector W at generic λ, on any 6-dimensional nearly Kähler link (other than S⁶).** Its only outside input is the discreteness of indicial roots (§6.3).
- **H_ii at λ = kλ₁ fails only if, in some sector W reached at level k,** (1) kλ₁ is an indicial root of M (resonance), or (2) family (c) drops rank at kλ₁, or (3) the gauge operator of §6.2 is singular at kλ₁. The exceptional roots in (3) solve 1-form-Laplacian-type equations on L such as (λ+1)(λ+5) = μ and can lie in quadratic fields, so they too must be checked.
- **Reduction.** For the flag-cone main mode, formal continuation to every order follows from: (K) + for every k ≥ 2 and every reached sector (j,j), j ≤ 2k, the three finite checks (1)–(3) at kλ₁. The trivial sector (0,0) is handled exactly by doc 07.
- **Status of the finite checks.** Results for k = 2–6, and an all-k non-resonance argument conditional on closed-form link spectra, are in doc 09. Non-resonance is unconditional for k ≤ 6; for k ≥ 7 it rests on one open identity (Y) (checked in 26 sectors), and checks (2)–(3) for k ≥ 7 have not been run.
- This is not a construction of a complete G₂ metric.

## 8. Requested expert checks
1. A precise reference for (K), in particular §6.3.
2. The reflected-weight bookkeeping in §5 (the (2λ+9) term).
3. The principal-symbol argument in §6.2.
