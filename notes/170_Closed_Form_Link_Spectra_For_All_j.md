# 170 — Closed-form link spectra in every sector (j,j), and what that does to the all-k claim

Originator: **Shawn Dykes**. Date: Friday, Dec 11, 2026. Builds on note 169 and on docs 145/146/168 (code in `vendor/`).
Nothing here claims a complete G₂ metric. Anything not settled here is "not found / not proven within the framework
tested", not ruled out.

## 0. One-sentence status

Two of the three branches of the link spectrum (γ and f) are now **proven for every j**, and μ_k misses both for every
k ≥ 2. The third branch (Y, vector fields) is **reduced to one explicit operator identity**. That identity is **checked numerically**
in 26 sectors (all (j,j) with j ≤ 12, plus 14 off-diagonal sectors), but it is **not proven**. So the all-k non-resonance is
unconditional for k ≤ 6, and for k ≥ 7 it is conditional on that one identity.

## 1. Setting and normalisation

- Link: the nearly Kähler flag Σ = SU(3)/T² with scal = 30. Sector V = V_(p,q) has Casimir c, normalised so that
  c(j,j) = C_j = 4j² + 8j. This agrees with KL Prop. 6.3 case 3, where Δ̄ = 2(k(k+2)+l(l+2)) on V_{k,l}.
- Main rate: λ₁ = (−7+√129)/2. The order-k value is μ_k = (kλ₁+3)(kλ₁+4) = (89k²−49k+24)/2 − (7k(k−1)/2)·√129.
- Link operator (note 169, check 1): Δ_Σ on coclosed 2-forms in V. Its characteristic polynomial is P_j.

## 2. Citations, verified this session against the source texts

| tag | statement used | source (verified) |
|---|---|---|
| [MS-5.2] | On a naturally reductive G/K, Δ̄ = ∇̄*∇̄ + q(R̄) acts on sections of G×_K E as −Cas^G (left-regular). So on the V-isotypic part it is the scalar c. | Moroianu–Semmelmann, *The Hermitian Laplace operator on nearly Kähler manifolds*, CMP 294 (2010) 251–272, arXiv:0810.0164, **Lemma 5.2** |
| [MS-5.3] | Δ = Δ̄ on coclosed primitive (1,1)-forms. This is the MNS result restated by MS. | same paper, **Theorem 5.3** (from Moroianu–Nagy–Semmelmann) |
| [MS-3.1] | On 1-forms, (Δ − Δ̄)θ = −Jα(dθ), where α(X⌟Ψ⁺) = 2X. | same paper, **Proposition 3.1** |
| [MS-3.2] | α(dθ) = 4Jθ + Jα(dJθ). | same paper, **Lemma 3.2** |
| [MS-3.3] | For closed θ: Δθ = Δ̄θ and (Δ − Δ̄)Jθ = 4Jθ. | same paper, **Corollary 3.3** |
| [KL-4.38] | Closed and coclosed homogeneous 3-forms of rate λ on the cone correspond to ξ: η = d(r^{λ+3}ξ), with d*ξ = 0 and Δ_Σξ = (λ+3)(λ+4)ξ. | Karigiannis–Lotay, arXiv:1212.6457, **Lemma 4.38**; applied in §6.1, eq. (195) |
| [KL-6.1] | Decomposition ξ = Y⌟ReΩ + fω + γ (eq. 196). π₇(r^{λ+3}ξ) = ∗(X∧ψ) with X = r^{λ+1}(−f dr + (2/3) rY) (eq. 201), independent of γ. dπ₇β = L_Xφ. | same paper, eqs. (196), (197), (201) and the **proof of Prop. 6.1** (the steps used are valid for every λ; the Prop. itself is stated for λ ∈ (−3,0]) |
| [KL-2.4] | On a torsion-free G₂ cone, Δ commutes with the type projections π₁, π₇, π₁₄, π₂₇. | same paper, Remark 2.4 |
| [KL-3.12] | Separation of variables for homogeneous harmonic 1-forms on the cone (the "two values of c" computation). Check: Killing fields (ν = 10) at rate 1. | same paper, proof of Prop. 3.12 and eq. (60) |
| [F17] | Background only, not used in any proof step: the flag's eigenvalue-12 forms are NK infinitesimal deformations and are obstructed. | Foscolo, J. London Math. Soc. 95 (2017) 586–612, arXiv:1601.04400 |

I did not use Foscolo–Haskins–Nordström in any proof step. Frobenius reciprocity is used only to count multiplicities:
dim Hom_T(V_(j,j), ℝ) = j+1, which equals the zero-weight multiplicity.

## 3. What is proven here (for every j, and every sector)

**(P1) γ-branch.** By [MS-5.2] and [MS-5.3], every coclosed primitive (1,1)-form in V has Δ_Σ = c. This gives the indicial
roots (λ+3)(λ+4) = c, i.e. λ = (−7 ± √(16(j+1)²−15))/2. These are exactly the true pencil roots observed in note 169
for j ≤ 12.

**(P2) Reduction of the rest of the spectrum to harmonic 1-forms.** Let ξ be a coclosed Δ_Σ-eigenform with eigenvalue μ,
and suppose (f,Y) ≠ 0. For either root λ of (λ+3)(λ+4) = μ, the 2-form β = r^{λ+3}ξ is harmonic ([KL-4.38]). Then by
[KL-2.4] and [KL-6.1], X = r^{λ+1}(−f dr + (2/3) rY) is a nonzero harmonic 1-form of rate a = λ+1.

Separation of variables ([KL-3.12]) says every homogeneous harmonic 1-form of rate a in V is a sum of three types:

- (A) d(r^{a+1}α) with Δα = (a+1)(a+6)α. Here Δα = cα, because Δ = Δ̄ = c on functions [MS-5.2].
- (B) the coclosed type, built from a link 1-form with d*θ = 0 and Δθ = νθ, where ν = (a+1)(a+4).
- (C) the non-coclosed type, where d*ω is a harmonic function of rate a−1, so (a−1)(a+4) = c.

Translating each type into μ = (λ+3)(λ+4) (sympy, `tests/test_closed_forms_170.py`):

- (A): (λ+2)(λ+7) = c gives μ = c+7 ∓ √(4c+25).
- (C): λ(λ+5) = c gives the same pair, μ = c+7 ± √(4c+25).
- (B): (λ+2)(λ+5) = ν gives **μ = ν + 2**.

Hence, in every sector:

  spec(Δ_Σ | coclosed Ω², V) ⊂ {c} ∪ {c+7 ± √(4c+25)} ∪ {ν+2 : ν ∈ spec(Δ_Σ | coclosed Ω¹, V)}.

For (j,j), 4c+25 = 16(j+1)²+9. This is exactly the irrational pair of note 169, now derived for all j.

**(P3) The f-branch is pure gauge.** Let Δf = cf and (λ+2)(λ+7) = c. Then h = r^{λ+2}f is harmonic on the cone. The form
η_f = d∗(dh∧ψ) = L_{∇h}φ is closed. It is also coclosed: d*η_f = ∗(Δdh∧ψ) = 0, by [KL-2.4]. By KL Prop. 3.3 it is nonzero
unless h is trivial. So the irrational pair is attained (multiplicity ≥ j+1), but only by diffeomorphism modes. This is why
the true pencil (doc 146) never showed roots there.

**(P4) Coclosed 1-forms.** By [MS-5.2] and [MS-3.1], Δ = c − S on 1-forms in V, with S = Jα∘d self-adjoint. Split S into a
J-commuting part S₊ and a J-anticommuting part S₋. Then [MS-3.2] gives S − JSJ = −4, i.e. **S₊ = −2** (proven here). So
Δ = c + 2 − S₋.

- On the exact forms df: S₋ = +2.
- On the coclosed forms Jdf: S₋ = −2. So Δ(Jdf) = (c+4)Jdf, which is [MS-3.3]. Through (B) this gives μ = c+6 with
  multiplicity j+1, exactly as observed.
- On the J-invariant complement E (dimension 4j−2 in (j,j)), S₋ anticommutes with J. So its spectrum is symmetric, ±s, and
  Δ = c + 2 ∓ s there.

**(P5) Arithmetic (all k ≥ 2, all j).**

- μ_k has √129-coefficient −7k(k−1)/2 ≠ 0. So μ_k is irrational and never equals c or any other rational eigenvalue.
- μ_k = c+7 ± √(16(j+1)²+9) would force 16(j+1)² + 9 = 129m² with m = 7k(k−1)/2. The mod-3 lemma excludes this:
  3|n and 3|m force 129m'² = 16n'² + 1, which is impossible mod 3.
- So **μ_k is not in the γ-branch and not in the f-branch, for every j and every k ≥ 2.**

## 4. What is not proven: the Y-branch identity

**(Y)** On E, S₋² = Δ̄ + 4 = c + 4. Equivalently, the coclosed 1-form spectrum in V is {c+4 on Jdf} ∪ {c + 2 ± √(c+4)}.

This is consistent with the J-symmetry in (P4). A plausible mechanism, not derived here: S₋ is a block of a cubic or
Kostant-type Dirac operator with a Parthasarathy formula. Given (Y), with c+4 = (2j+2)² on (j,j), the Y-branch values are
ν+2 ∈ {c+6, c ± (2j+2) + 4}. These are rational, so μ_k misses them.

**Checked:** `checks/closed170.py` (output in `results/closed170.json` and `results/log_closed170.txt`) builds Δ on functions,
coclosed 1-forms and coclosed 2-forms from the vendored doc-145 operators. In every sector tried, the formulas of
(P1)–(P4)+(Y) reproduce the full spectra with multiplicities:

- (j,j) for j = 1..12;
- (0,3), (3,0), (0,6), (6,0), (1,4), (4,1), (1,7), (7,1), (2,5), (5,2), (3,6), (6,3), (4,7), (7,4).

The off-diagonal sectors are where √(c+4) is **irrational** (e.g. c = 24, √28). They are not reached by the U(2)-invariant
expansion, but they test that (Y) is a universal Casimir identity and not a (j,j) accident. All other off-diagonal sectors
with p,q ≤ 7 carry no 1-forms.

## 5. The theorem, with its exact hypotheses

**Theorem (within the framework of notes 168–170).** Let k ≥ 2. Assume:

- (H1) the note-168 framework: the order-k equation for the U(2)-invariant mode lives in sectors (j,j), j ≤ 2k (note 169:
  (p,q) sectors with p ≠ q carry no U(2)-invariants), and it is solvable when kλ₁ is not an indicial root of the true
  pencil there;
- (H2) standard cone theory: a true indicial root at rate λ, put in Hodge gauge, gives a link eigenform with
  Δ_Σξ = (λ+3)(λ+4)ξ and d*ξ = 0 ([KL-4.38]);
- (H3) family (c) keeps full rank at kλ₁;
- (H4) the gauge operator X ↦ π₇ d* d ι_X φ_C is invertible at kλ₁.

Then kλ₁ is not an indicial root in any sector reached by the U(2)-invariant expansion, and the formal expansion of the
mode is unobstructed at order k.

**Status of each piece:**

- Non-resonance (check 1):
  - k ≤ 6: unconditional (exact P_j for j ≤ 12, note 169; also implied by §3–4 here).
  - k ≥ 7: γ- and f-branches proven for all j; the Y-branch needs (Y) for j ≥ 13.
- Checks 2 and 3 (H3, H4): these do **not** follow from this note.
  - They remain checked numerically only for k ≤ 6 (family (c) singular values ≥ 0.845; smallest gauge singular value
    0.009 at k=6, sector (7,7)).
  - For k ≥ 7 they have not been tested.

So "unobstructed at every order" is established within the framework for k ≤ 6. For all k it is conditional on (Y), (H3)
and (H4). It is not ruled in or out beyond that.

## 6. Files

- `checks/closed170.py`: universal-formula comparison in all sectors.
- `results/closed170.json`, `results/log_closed170.txt`
- `tests/test_closed_forms_170.py`: symbolic branch algebra, mod-3 lemma, μ_k vs proven branches for k = 2..39, and
  agreement with the stored numerics.
- References used: `../sam3-g2-flagcone-refs/kl.txt` (arXiv:1212.6457) and `ms.txt` (arXiv:0810.0164). These are local
  copies and are not committed.

## 7. Next step (open)

Prove (Y) as a local Weitzenböck-type identity on Ω¹: S₋² = Δ̄ + 4 − dd* − J dd* J⁻¹. This form is consistent with
S₋ = ±2 on df and Jdf. The likely route is the spinor identification Σ ≅ Λ⁰ ⊕ Λ⁰ ⊕ Λ¹ on a nearly Kähler 6-manifold,
plus a Parthasarathy-type formula for the canonical-connection Dirac operator. Then extend checks 2 and 3 to k ≥ 7.
