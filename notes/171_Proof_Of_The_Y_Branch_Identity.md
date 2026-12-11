# 171 — Proof of the Y-branch identity, and checks 2–3 at k = 7, 8

Originator: **Shawn Dykes**. Date: Friday, Dec 11, 2026. Continues note 170. Nothing here claims a complete G₂ metric.
Anything not settled here is "not found / not proven within the framework tested".

## 0. Status in one sentence

The open identity (Y) of note 170 is now **proven exactly** for the flag SU(3)/T², in every SU(3) sector. With it, the
whole link spectrum is in closed form, and μ_k = (kλ₁+3)(kλ₁+4) is **not a link eigenvalue in any sector (j,j), for every
k ≥ 2** (check 1 / non-resonance), given the cited cone-theory steps of note 170. Checks 2 and 3 (family (c) rank and gauge
invertibility) remain **numerical**, now for k ≤ 8.

## 1. Method: normal ordering of invariant operators (exact, `checks/identity171.py`)

**Set-up.**

- A section of the homogeneous bundle G×_T W is a T-equivariant function f: G → W.
- ∂_i is the derivative along the left-invariant field of an orthonormal basis vector m_i of m. The metric is g = −tr/2,
  the doc-145 normalisation with scal = 30 and c(1,1) = 12.
- Every G-invariant differential operator can be written as Σ_w C_w ∂_w, with constant matrices C_w and words w.

**Rewriting rules** (each is an exact identity):

- [∂_X, ∂_Y] = ∂_[X,Y] for left-invariant fields.
- On equivariant f, ∂_h f = −ρ_W(h) f for h ∈ t, and the matrix then commutes to the left past the remaining ∂'s.
- d on Ω^0 and Ω^1 is the left-invariant formula. On 1-forms it is (dθ)_ij = ∂_iθ_j − ∂_jθ_i − θ([m_i,m_j]_m).
- d* is the formal L²-adjoint, using ∂_i* = −∂_i on unimodular G.
- Cas = −Σ_{X ∈ ON basis of su(3)} ∂_X², which acts as the scalar c on the V-isotypic part (Peter–Weyl).

**What the computation does.** The NK structure is J (exact form of doc 145's `nk_structure`), ω = g(J·,·), Ψ⁺ := dω/3.
The code checks exactly that |Ψ⁺|² = 4 and that Ψ⁺ is of type (3,0)+(0,3). Then α is defined by α(X⌟Ψ⁺) = 2X and
α|_(1,1) = 0, and S := Jα∘d. Every operator below is rewritten into sorted m-words using only the rules above. If the
result is the empty operator, the identity holds on all sections, hence in every sector. No uniqueness of normal forms is
needed for this direction.

**Results.** All exact, in sympy, run time under 1 s:

| identity (as operators on all 1-forms of SU(3)/T²) | result |
|---|---|
| (I0) d∘d = 0 on functions | holds |
| (I1) Δ_Hodge = Cas − S. This is MS Prop. 3.1 + Lemma 5.2, re-derived here independently. | holds |
| (I2) S − JSJ = −4, i.e. S₊ = −2. This is MS Lemma 3.2 as used in note 170. | holds |
| **(I3) (S+2)² = Cas + 4 − dd* − J dd* J⁻¹** | **holds** |
| control: (I3) with the constant 4 changed to 5 | fails, as it should |
| control: (I3) without the J dd* J⁻¹ term | fails, as it should |
| control: (S+2)² = Cas + 4 | fails, as it should |
| control: Δ_Hodge = Cas | fails, as it should |
| control: S ≠ 0 | confirmed |

## 2. Spectral consequence (proven, every sector V with c > 0)

Write S₋ = S + 2 and use (I1): on 1-forms in V, Δ = c + 2 − S₋. Restrict to coclosed 1-forms. There dd* = 0, and
J dd* J⁻¹ = c·P, where P is the orthogonal projector onto J(dΩ⁰_V). So (I3) becomes

  S₋² = (c+4)(1−P) + 4P.

S₋ maps coclosed 1-forms in V to coclosed 1-forms: by (I1), S = Cas − Δ, where Δ commutes with d* and Cas acts as the
scalar c on the V-isotypic part, so S, and hence S₋ = S + 2, commutes with d* there. S₋ also commutes with S₋², so it
preserves both eigenspaces:

- On J(df), S₋ = ±2. In fact −2 by MS Cor. 3.3, but only rationality matters.
- On E = (coclosed) ∩ (J df)^⊥, S₋ = ±√(c+4).

Hence

  spec(Δ | coclosed Ω¹, V) ⊂ {c, c+4} ∪ {c + 2 ± √(c+4)}.

Combined with note 170 §3 (P2), the coclosed 2-form spectrum in V is contained in

  {c} ∪ {c+7 ± √(4c+25)} ∪ {c+2, c+6} ∪ {c + 4 ± √(c+4)}.

For (j,j), c = 4j²+8j, so c+4 = (2j+2)² and 4c+25 = 16(j+1)²+9. Then:

- Every value except the pair c+7 ± √(16(j+1)²+9) is rational, and μ_k is irrational for k ≥ 2.
- The mod-3 lemma excludes that pair.
- So **μ_k is not in the link spectrum of any (j,j), for every j ≥ 0 and every k ≥ 2.**

## 3. Cross-validation

`checks/validate171.py` realises the same normal-ordered operators in explicit sectors, via ∂_i ↦ (A ↦ −A ρ_V(m_i)) on
Hom_T(V,W). This uses its own Hom_T bases, independent of doc 145's d-matrices. Sectors: (1,1), (2,2), (3,3), (0,3),
(3,0), (1,4).

- The coclosed 1-form spectra equal {c+4} ∪ {c+2 ± √(c+4)} with the predicted multiplicities.
- |Δ + S − c| is below 2·10⁻¹³.

These agree with the doc-145-based results of note 170 (26 sectors).

## 4. What is cited and what is proven

**Cited (unchanged from note 170):**

- [KL-4.38]: closed and coclosed 3-forms on the cone ↔ coclosed link 2-form eigenforms.
- [KL-2.4] and the steps of the proof of KL Prop. 6.1 (eqs. 196 and 201) used for general λ.
- The separation of variables for harmonic 1-forms on the cone ([KL-3.12]).

**Re-derived here:** the MS facts used in note 170 (Prop. 3.1, Lemma 3.2, and Δ̄ = Cas) now follow from (I1), (I2) and
the definition of Cas.

**Proven exactly here:** (I3) and §2.

## 5. Checks 2 and 3 at k = 7, 8

k = 7 was run with `checks/drive_k.sh`, which calls `checks/kcheck.py` (unchanged except for an optional `KTIMEOUT`).
k = 8 was completed with `checks/run_k_lean.py`, which uses the same checks (see the run history below).
Sectors (0,0)…(2k,2k). Margins below are the minimum over all sectors (from `checks/margins.py`).

| k | sectors | runtime | all pass | min sep of μ_k from link spectrum | family (c) min rel. s.v. | gauge min rel. s.v. | gauge: dist of kλ₁ to nearest gauge root |
|---|---|---|---|---|---|---|---|
| 6 (ref) | ≤ (12,12) | 228 s | yes | 2.43 (7,7) | 0.845 | 0.0090 (7,7) | 0.073 |
| 7 | ≤ (14,14) | 937 s (15.6 min) | yes | 9.40 (8,8) | 0.845 | 0.0090 (8,8) | 0.252 |
| 8 | ≤ (16,16) | 1467 s (24.5 min) of sector time, lean runner | yes | 5.03 (10,10) | 0.845 | **0.0031 (10,10)** | 0.120 (10,10) |

The k=1 control (the known main mode in (2,2), pencil kernel 15 → 18) was re-detected in the k=7 run.

**k=8 run history.** The first k=8 pass with drive_k.sh got through (15,15), with every sector passing. It was then
OOM-killed at about 13 GB while building the dense (16,16) irrep (dim 4913).

`checks/run_k_lean.py` re-ran all 17 sectors with exactly the same checks (`kcheck.check1`/`check23`/`indicial_roots`).
Its irrep construction for j ≥ 15 is memory-lean: a sparse projector, and the Casimir is verified on a random vector.
It saves after each sector. Sectors (0,0)…(15,15) agree with the first pass to printed precision, e.g. (14,14): sep 405.057,
gauge 0.3154.

The tightest gauge margin so far is k=8, (10,10): relative s.v. 0.0031, with kλ₁ at distance 0.12 from the nearest root of
the gauge determinant. The two tightest gauge sectors were additionally checked with a validated interval-arithmetic
invertibility bound on the computed operator (`checks/certify_gauge.py`, `results/certify_gauge.json`): σ_min ≥ 0.627 at
k=7, (8,8); σ_min ≥ 0.289 at k=8, (9,9) (relative s.v. 0.0032, the runner-up); and σ_min ≥ 0.297 at k=8, (10,10). (The
relative values 0.0090 and 0.0031 in the table are σ_min divided by σ_max.) The bound is rigorous for the matrices as computed in floating point, so this is numerically checked with a
validated interval-arithmetic bound, not proven.

## 6. The theorem, updated

**Theorem (within the framework of notes 168–171).** Let k ≥ 2. Assume (H1) the note-168 framework and (H2) standard cone
theory as in note 170. Then for every k, kλ₁ is not an indicial root in any sector reached by the U(2)-invariant expansion.
This is proven for all k.

If, in addition, (H3) family (c) keeps full rank and (H4) the gauge operator is invertible at kλ₁, then the formal
expansion of the mode is unobstructed at order k.

- (H3) and (H4) are checked numerically for k ≤ 8; the tightest gauge margin is 0.0031 relative (k=8, (10,10)), and the
  two tightest gauge sectors were additionally checked with a validated interval-arithmetic bound (§5).
- They are not proven for k ≥ 9.

So "unobstructed at every order" is established within the framework for k ≤ 8, and for all k conditional only on (H3)
and (H4).

## 7. Files

- `checks/identity171.py`: exact proof.
- `checks/validate171.py`: sector realisation.
- `checks/margins.py`
- `results/identity171.json`, `results/validate171.json`
- `checks/drive_k.sh` (k=7 run), `checks/run_k_lean.py` (k=8 run), `checks/certify_gauge.py` (validated bound, optional
  dependency python-flint)
- `results/k7.json`, `results/k8.json` and their logs, `results/certify_gauge.json`. Note 169 was appended by
  `checks/append169.py`.
- `tests/test_identity_171.py`

## 8. Next step (open)

Make (H3) and (H4) exact for all k. Family (c) is algebraic in λ, so its rank could follow from a determinant that is a
polynomial in λ with ℚ(√129) arithmetic. The gauge operator likewise has explicit roots in each sector, and showing they
avoid kλ₁ for all k is the same kind of question as check 1. In both cases the obstacle is a closed form in j, as in
notes 170–171.
