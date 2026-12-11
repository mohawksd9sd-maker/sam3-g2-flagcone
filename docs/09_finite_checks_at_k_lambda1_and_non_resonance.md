# 09 — The finite checks at λ = kλ₁ (k = 2…6) and non-resonance for all k

*Shawn Dykes. License: CC-BY-4.0. This is a summary of the working notes `notes/169_Flag_Cone_Checks_At_k_lambda1.md` (full tables) and `notes/170_Closed_Form_Link_Spectra_For_All_j.md` (derivation of the closed forms). Identity (Y) of §4 is proven in `notes/171_Proof_Of_The_Y_Branch_Identity.md`, which also reports checks (2)–(3) at k = 7, 8. Code: `checks/kcheck.py`, `checks/pattern_pq.py`, `checks/closed170.py` (they use the verbatim code copies in `vendor/`). Results: `results/k2.json` … `results/k6.json`, `results/pattern_pq.json`, `results/closed170.json`. Tests: `tests/test_k2.py`, `tests/test_closed_forms_170.py`, `tests/test_exact_identities.py`.*

Doc 08 reduces formal continuation of the main mode at order k to three finite checks at λ = kλ₁ in every sector reached at level k: (1) kλ₁ is not an indicial root (non-resonance), (2) the G₂ rows (family (c)) keep full rank, (3) the gauge operator X ↦ π₇ d∗d(ι_Xφ_C) is invertible.

## 1. Which sectors are reached [P + C]
Every source term is built from U(2)-invariant data, so its projection onto an isotypic block (p,q) is a U(2)-invariant vector there. U(2)-invariant vectors exist only in the class-one representations of CP² = SU(3)/U(2), the (p,p) (doc 02, P5). Computed directly for all p, q ≤ 6: the invariant space has dimension 1 in (p,p) and 0 in every (p,q) with p ≠ q. So at level k only the sectors (j,j), j = 0, …, 2k, need checking.

## 2. Results for k = 2…6 [C]
| k | minimal polynomial Q_k of μ_k = (kλ₁+3)(kλ₁+4) | sectors | (1) non-resonance | (2) family (c) | (3) gauge |
|---|---|---|---|---|---|
| 2 | μ² − 282μ + 13560 | (0,0)–(4,4) | pass | pass | pass |
| 3 | μ² − 678μ + 58032 | (0,0)–(6,6) | pass | pass | pass |
| 4 | μ² − 1252μ + 164320 | (0,0)–(8,8) | pass | pass | pass |
| 5 | μ² − 2004μ + 371904 | (0,0)–(10,10) | pass | pass | pass |
| 6 | μ² − 2934μ + 729864 | (0,0)–(12,12) | pass | pass | pass |

- Q_k(μ) = μ² − (89k² − 49k + 24)μ + N_k, with discriminant 129·[7k(k−1)]² (checked symbolically for k = 2…8).
- (1) is decided exactly: the characteristic polynomial P_j of the link operator is reconstructed with rational coefficients from identified eigenvalues (degree verified), and Q_k ∤ P_j. Cross-check: the kernel of the full pencil M(kλ₁) equals its generic dimension in every sector.
- (2) and (3) are numerical rank / invertibility statements: smallest relative singular value of family (c) ≥ 0.845; smallest relative singular value of the gauge operator 0.0090 (k = 6, sector (7,7)).
- Control: at k = 1 in (2,2) the same code finds μ = 32 among the link eigenvalues and a pencil kernel jump from 15 to 18, i.e. it detects the known mode.
- With doc 08 and doc 07, **the formal expansion of the main mode therefore continues through order 6** (one order beyond the direct computation of doc 05), within the framework tested.

## 3. Closed forms in the sectors (j,j) and an arithmetic lemma
**Observed closed forms [C: exact matches, all multiplicities, j = 0…12].** With C_j = 4j² + 8j:
- link operator (coclosed 2-form Laplacian) on (j,j): an irrational pair μ = C_j + 7 ± √(16(j+1)² + 9), each with multiplicity j + 1, and rational eigenvalues C_j − 2(j−1), C_j, C_j + 6, C_j + 2j + 6;
- finite indicial roots of the pencil M(λ) on (j,j): exactly the two roots of (λ+3)(λ+4) = C_j.

**Lemma [P].** 16n² + 9 = 129m² has no integer solutions. *Proof.* Mod 3, n ≡ 0, so n = 3a and 43m² = 3(16a² + 1), so m = 3b and 129b² = 16a² + 1. Mod 3 this says a² ≡ −1, impossible. ∎
So the square-free part of 16(j+1)² + 9 is never 129: no irrational link eigenvalue in any (j,j) lies in Q(√129), and rational ones cannot equal the irrational μ_k.

**Pencil form [P].** kλ₁ = (−7 ± √(16(j+1)² − 15))/2 would force √(16(j+1)² − 15) = 7(1 − k) + k√129; squaring, the coefficient of √129 is 14k(1 − k) ≠ 0 for k ≥ 2. So no kλ₁ with k ≥ 2 is an indicial root; k = 1 occurs only for j = 2 (the main mode itself).

## 4. Derivation of the closed forms (note 170)
Normalise the Casimir c of a sector so that c(j,j) = C_j (this agrees with Karigiannis–Lotay Prop. 6.3). Using the Hermitian Laplacian Δ̄ of Moroianu–Semmelmann 2010 (Lemma 5.2: Δ̄ acts as the Casimir c on each isotypic part; Thm 5.3: Δ = Δ̄ on coclosed primitive (1,1)-forms; Prop. 3.1, Lemma 3.2, Cor. 3.3 on 1-forms) and the cone results of Karigiannis–Lotay (Lemma 4.38, eqs. (196)–(201), Remark 2.4, Prop. 3.12), note 170 shows, in every sector and for every j:
- **[P] γ-branch.** Coclosed primitive (1,1)-forms have Δ_Σ = c. This gives the indicial roots (λ+3)(λ+4) = c, the second closed form of §3.
- **[P] Reduction.** Every other coclosed 2-form eigenvalue μ comes from a harmonic 1-form on the cone, and lies in {c + 7 ± √(4c+25)} ∪ {ν + 2 : ν an eigenvalue of Δ_Σ on coclosed 1-forms}. For (j,j), 4c + 25 = 16(j+1)² + 9: the irrational pair of §3, now derived for all j.
- **[P] f-branch.** The irrational pair is realised only by diffeomorphism (pure-gauge) modes L_{∇h}φ_C, which is why the pencil never showed roots there.
- **[P] 1-forms.** On 1-forms in a sector, Δ = c + 2 − S₋ with S₋ anticommuting with J; S₋ = ±2 on the exact forms df and on Jdf, giving the eigenvalue c + 4 on Jdf (so μ = c + 6). On the J-invariant complement the spectrum of S₋ is symmetric, ±s.
- **[P] Arithmetic.** μ_k is irrational for k ≥ 2 and, by the Lemma of §3, never equals c + 7 ± √(4c+25) in any (j,j). So μ_k misses the γ- and f-branches for every j and every k ≥ 2.
- **Open: identity (Y).** On that complement S₋² = c + 4. Given (Y), with c + 4 = (2j+2)² on (j,j), the remaining eigenvalues are rational (c + 6 and c ± (2j+2) + 4, which are the four rational values of §3), so μ_k misses them as well. (Y) is **proven** in note 171, from the operator identity (S+2)² = Cas + 4 − dd* − J dd* J⁻¹ on 1-forms of SU(3)/T², verified exactly by symbolic normal ordering (`checks/identity171.py`). It was first **checked** (`checks/closed170.py`): with it, the formulas reproduce the full spectra with multiplicities in 26 sectors, all (j,j) with j ≤ 12 and 14 off-diagonal sectors where √(c+4) is irrational.

## 5. Status
- **Non-resonance at kλ₁ for k ≤ 6: unconditional** (exact characteristic polynomials in every reached sector, j ≤ 12, plus the Lemma; also implied by §4).
- **Non-resonance for every k ≥ 2: proven**, given the cited cone-theory steps of note 170 (the γ- and f-branches by note 170, the remaining branch by identity (Y), note 171).
- **Checks (2) and (3)** do not follow from §4. They are numerical for k ≤ 8 (family (c) relative singular values ≥ 0.845; smallest gauge relative singular value 0.0031 at k = 8, sector (10,10); note 171 §5). The tightest gauge sectors at k = 7, 8 were additionally numerically checked with a validated interval-arithmetic bound on the computed operator (σ_min ≥ 0.627 at k = 7, (8,8); σ_min ≥ 0.289 and ≥ 0.297 at k = 8, (9,9) and (10,10)). They **have not been tested for k ≥ 9**.
- So the formal expansion of the main mode is unobstructed through order 8 within the framework tested (orders 2–5 computed directly in doc 05; orders 6–8 from the checks with doc 08). Unobstructedness at every order is **conditional on checks (2)–(3) for every k ≥ 9**; beyond that it is neither established nor ruled out.
- Everything here is about the formal power series at the vertex of the cone. **No complete G₂ metric is constructed or claimed.**
