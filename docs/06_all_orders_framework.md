# 06 — An all-orders framework: the Kronecker log lemma, a G₂ identity, and Hypothesis H

*Shawn Dykes. License: CC-BY-4.0. Code: `code/all_orders/alllevels146.py`, `check137b_modes.py`. Results: `results146.json`, `sectors.json`, `eigs.json`, `n1.json`. Tests: `tests/test_all_orders.py`. The numerical parts of this note were run on the companion cone C(CP³) (doc 11); the lemmas are stated and proven for any cone over a 6-dimensional nearly Kähler link, so they apply to C(F).*

## 1. Set-up
Write δ = r d/dr. On E_k = span{r^{kλ} (log r)^j a}, the operator δ − kλ lowers the log degree. The cone operators are D(δ) with D(λ) affine in λ. Level k is the finite system M(δ)u = f in each sector, with M(λ) = [D₃(λ); D₄(λ)Θ′] (doc 02) and f = [0; −D₄(δ)S_k].

## 2. Lemma A (Kronecker log lemma) [P]
Let P(λ) = P₀ + λP₁ be any matrix pencil and f ∈ E_k of log degree d. Then P(δ)u = f is solvable in E_k iff y(δ)f = 0 for every polynomial left-null vector y of P, and a solution can be taken with log degree ≤ d + m(k), where m(k) is the largest Jordan block at eigenvalue k in the regular part of P.

*Proof.* Bring P to Kronecker canonical form by constant invertible matrices [R: Gantmacher, Ch. XII] and solve block by block on E_k:
- L_ε blocks have a polynomial right inverse (log degree stays ≤ d);
- L_ηᵀ blocks are solvable exactly when their left-null vector annihilates f, with no increase in log degree;
- infinite blocks I − δN are inverted by a finite Neumann series;
- a Jordan block λ − μ − N is invertible on E_k when μ ≠ k; when μ = k, δ − k is nilpotent on E_k and solving raises the log degree by at most the block size. ∎

Control C1: on a synthetic pencil with a size-2 Jordan block at the rate, the minimal log degree is exactly d + 2 for d = 0, 1, 2, and an incompatible source fails for every degree ≤ 6 **[C]**.

## 3. Lemma B (compatibility of the sources) [P]
Three families of identity rows annihilate the source:
- (a) left-null rows of D₃, from d∘d = 0 on the dη rows (they meet a zero right-hand side);
- (b) left-null rows of D₄, which annihilate D₄(δ)S automatically;
- (c) **the G₂ rows.** For every G₂ structure φ with ψ = Θ(φ) and every vector field X,

  (ι_X φ) ∧ dψ = −(ι_X ψ) ∧ dφ  (pointwise).

  This is the τ₁-component identity of Bryant's torsion decomposition [R: Bryant 2005], and it extends holomorphically to complex φ.

**Check N1 [C].** Over 24 random first-order jets at random non-torsion-free base points, real and complex, the constant is fitted as −1.0000000000000 with residual 1.1e-15. Teeth: the left side alone is not zero when dφ ≠ 0.

**Induction [P].** Let φ_{<k} = φ_C + Σ_{m<k} t^m η_m, closed, with levels < k solved. Then dΘ(φ_{<k}) = t^k dS_k + O(t^{k+1}), and the t^k coefficient of the identity gives

  (ι_X φ_C) ∧ dS_k = 0 for every X.

In sector terms, the G₂ row [a, T] annihilates f. Check N2 found the constant matrix a in every built sector with a·D₃(λ) + T·D₄(λ)Θ′ = 0 to ≤ 3.0e-15 **[C]**.

## 4. Hypothesis H and the theorem
In a sector W at rate k:
- **(H_i)** at generic λ, the identity rows (a), (b), (c) span the whole left null space of M(λ);
- **(H_ii)** their rank does not drop at λ = k.

**Theorem [P].** If H holds at rate kλ in every sector the level-k source reaches, then level k is solvable in the log-polynomial ansatz with log degree D_k ≤ d_S(k) + m(k). If H holds in every reached sector at every rate kλ, k ≥ 2, the formal expansion continues to every order.

*Proof.* Under H every polynomial left-null vector is a combination of identity rows with coefficients rational in λ and regular at the target rate; such coefficients act invertibly on E_k, so Lemma B supplies every compatibility condition, and Lemma A solves the level. ∎

## 5. What is proven, what is computed
| item | status |
|---|---|
| Lemma A | [P] Kronecker form; control C1 passes |
| Lemma B identity | [P] from Bryant's torsion decomposition; N1 residual 1.1e-15 |
| sources at every order satisfy the identity rows | [P] induction |
| H_i at generic λ in every sector, any NK link | [P] given discreteness of indicial roots — doc 08 |
| H_ii at λ = kλ₁ on C(F) | reduced to finite checks per sector (doc 08); k = 2 onwards in `notes/` |
| H on C(CP³) in 21 + 7 built sectors | [C] doc 11 |
| convergence of the formal series | [O] not addressed |

## 6. Root structure (observed on C(CP³), and satisfied by the flag main mode)
In all built CP³ sectors the regular part of M(λ) has exactly one pair of finite roots with λ₊ + λ₋ = −7 and λ₊λ₋ = 12 − Cas(W), i.e. (λ+3)(λ+4) = Cas(W) **[C]** (doc 11). On C(F) the main mode satisfies the same relation with Cas(2,2) = 32 (doc 01 §5). This root form is consistent with the gauge-fixed reduction in doc 08, Addendum 3, item 3.
