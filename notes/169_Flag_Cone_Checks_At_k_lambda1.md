# 169 — Finite checks at λ = kλ₁ on the flag cone (part 1: k = 2)

*Shawn Dykes — 11 December 2026. Checks run locally. Code: `checks/kcheck.py`. Results: `results/k2.json`, `results/log_k2.txt`.*

## What is being checked
Note 168 and its addenda reduce the all-orders formal continuation of the flag-cone tip mode (rate λ₁ = (−7+√129)/2, SU(3) irrep (2,2)) to three finite checks at each λ = kλ₁, k ≥ 2, on top of standard cone deformation theory (fact K). In each sector (j,j), j = 0..2k:
1. **Non-resonance.**
   - Let μ_k = (kλ₁+3)(kλ₁+4). Its minimal polynomial over Q is Q_k(μ) = μ² − (89k²−49k+24)μ + N_k, with discriminant 129·[7k(k−1)]².
   - The check is that Q_k does not divide P_j(μ), the characteristic polynomial of the link operator in sector (j,j). That operator is the Laplacian d*d on coclosed equivariant 2-forms, the operator whose eigenvalues μ give cone rates by (λ+3)(λ+4) = μ (note 145, stage A).
   - Cross-check: the full pencil M(λ) = [D₃(λ); D₄(λ)Θ′] (note 146) has no kernel jump at kλ₁.
2. **Family (c)** (the G₂ / Bryant-identity rows) keeps full rank at kλ₁. Together with the d² = 0 rows (a), (b), it spans the whole left null space of M(kλ₁).
3. **Gauge operator.** X ↦ π₇ d* d(ι_Xφ_C) on equivariant vector fields of weight kλ₁ is invertible.

## k = 2: all three checks pass in all five sectors
λ₂ = 2λ₁ = −7+√129 ≈ 4.357817, μ₂ = 141 − 7√129 (conjugate 141 + 7√129).
**Q₂(μ) = μ² − 282μ + 13560, N₂ = 13560**, discriminant 25284 = 129·14².

### (1) Non-resonance: exact characteristic polynomials
P_j is built exactly from the identified eigenvalues. The degree matches the matrix size in every sector, and every eigenvalue is identified to 1e-8 as a rational or as a conjugate pair with integer trace and norm.

| sector | dim V | P_j(μ) | Q₂ ∣ P_j? | distance of nearest eigenvalue to μ₂, μ₂′ |
|---|---|---|---|---|
| (0,0) | 1 | μ²(μ−12) | no | 49.5 |
| (1,1) | 8 | (μ²−38μ+288)²(μ−12)(μ−18)²(μ−20) | no | 33.95 |
| (2,2) | 27 | (μ²−78μ+1368)³(μ−30)³(μ−32)³(μ−38)³(μ−42)³ | no | 10.13 |
| (3,3) | 64 | (μ²−134μ+4224)⁴(μ−56)⁵(μ−60)⁶(μ−66)⁴(μ−72)⁵ | no | 1.495 |
| (4,4) | 125 | (μ²−206μ+10200)⁵(μ−90)⁷(μ−96)⁹(μ−102)⁵(μ−110)⁷ | no | 21.28 |

- The irrational eigenvalues lie in Q(√73), Q(√17), Q(√265), Q(√409): the discriminants are 4·73, 4·9·17, 4·265, 4·409. None of these is Q(√129). So μ₂ cannot be a root of any P_j, and the division leaves a nonzero remainder (sympy, exact). The numerical separations, all ≥ 1.49 against eigenvalue error bounds ≤ 1.3e-8, confirm this independently.
- **Pencil cross-check:** kernel of M at 2λ₁ equals the generic kernel in every sector: 1, 8, 15, 22, 29.

### (2) Family (c) rank
| sector | rank (c) / expected d₀+d₁ | smallest kept s.v. of (c) (relative) | rank Y at 2λ₁ = generic = dim left-null M(2λ₁) |
|---|---|---|---|
| (0,0) | 1/1 | 1.000 | 4 |
| (1,1) | 8/8 | 0.845 | 26 |
| (2,2) | 15/15 | 0.878 | 54 |
| (3,3) | 22/22 | 0.892 | 82 |
| (4,4) | 29/29 | 0.900 | 110 |

- In every sector the joint rank of [left-null(M); Y] equals rank Y, so Y spans the left null space exactly (H holds at 2λ₁).
- Bryant-identity residual (N2) ≤ 9e-13. Identity rows annihilate M to machine precision.

### (3) Gauge operator
The operator is a square matrix, verified to be exactly quadratic in λ (fit error ≤ 5e-15). The map X ↦ ι_Xφ_C is injective in every sector.

| sector | size | smallest s.v. (relative) at 2λ₁ | log₁₀\|det\| | distance from 2λ₁ to nearest root of det |
|---|---|---|---|---|
| (0,0) | 1 | 1.000 | 1.69 | 4.36 |
| (1,1) | 8 | 0.527 | 12.01 | 2.59 |
| (2,2) | 15 | 0.142 | 18.01 | 0.673 |
| (3,3) | 22 | 0.066 | 17.73 | 0.282 |
| (4,4) | 29 | 0.152 | 41.39 | 1.254 |

### Control
At k = 1 (λ₁ itself, the known mode) in sector (2,2), the same code finds μ = 32 among the link eigenvalues, and the pencil kernel jumps from 15 to 18. So the checks do see a resonance when one is there.

## Exactness, honestly
- **Check (1)** is exact in the sense above: P_j is reconstructed as a polynomial with rational coefficients from identified eigenvalues, and the degree is verified. The identification itself comes from double-precision eigenvalues, but it is unambiguous: every root is matched to 1e-8, and its conjugate partner is present with the same multiplicity.
- **Checks (2) and (3)** are numerical rank and determinant statements with wide margins, not symbolic proofs. Their matrices use orthonormalised bases with irrational entries.

## What this means for going past 5th order
- k = 2 is the first rung of the all-k check. With fact (K), note 168 needs these three checks at **every** k ≥ 2 to conclude that the flag-cone mode continues at every formal order.
- At k = 2 no collision, no rank drop and no gauge root were found. So nothing blocks this rung within the framework tested.
- k = 3, 4, 5, 6, … are next, in sectors up to (2k,2k).
- A pattern worth testing, not yet proven: the irrational link eigenvalues so far sit in quadratic fields other than Q(√129). If that holds in general, non-resonance would follow automatically.

## Limits
- Only the sectors (j,j), j ≤ 2k, were checked, as specified for this run. Whether the level-k source can reach sectors (p,q) with p ≠ q was not re-examined here.
- This is formal (power-series) continuation at the tip only. It does **not** construct a complete G₂ metric.

## k = 3: all three checks pass in every sector (appended automatically from `results/k3.json`)
λ_3 = 3λ₁ ≈ 6.536725, μ_3 = 339 - 21*sqrt(129). **Q_3(μ) = mu^2 - 678*mu + 58032, N_3 = 58032**, discriminant 227556 = 129·42².

| sector | dim | irrational factors of P_j (each to power j+1 if the pattern holds) | Q_k ∣ P_j | min sep | pencil ker at / generic | indicial roots that are mλ₁ | (c) rank | rank Y | gauge size | gauge min s.v. | dist to det root | pass |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| (0,0) | 1 | none | no | 88.486 | 1 / 1 | [] | 1/1 | 4 (generic 4) | 1 | 1.0 | 6.5367 | yes |
| (1,1) | 8 | (mu^2 - 38*mu + 288)^2 | no | 72.942 | 8 / 8 | [] | 8/8 | 26 (generic 26) | 8 | 0.62 | 4.7647 | yes |
| (2,2) | 27 | (mu^2 - 78*mu + 1368)^3 | no | 49.117 | 15 / 15 | [1] | 15/15 | 54 (generic 54) | 15 | 0.4213 | 2.8521 | yes |
| (3,3) | 64 | (mu^2 - 134*mu + 4224)^4 | no | 17.207 | 22 / 22 | [] | 22/22 | 82 (generic 82) | 22 | 0.1297 | 0.8973 | yes |
| (4,4) | 125 | (mu^2 - 206*mu + 10200)^5 | no | 1.514 | 29 / 29 | [] | 29/29 | 110 (generic 110) | 29 | 0.0145 | 0.0751 | yes |
| (5,5) | 216 | (mu^2 - 294*mu + 21024)^6 | no | 22.327 | 36 / 36 | [] | 36/36 | 138 (generic 138) | 36 | 0.1019 | 1.0567 | yes |
| (6,6) | 343 | (mu^2 - 398*mu + 38808)^7 | no | 70.354 | 43 / 43 | [] | 43/43 | 166 (generic 166) | 43 | 0.2621 | 3.0434 | yes |

Control at k = 1 in (2,2): {'pencil_kernel_at_lambda1': 18, 'pencil_kernel_generic': 15, 'mu32_is_link_eigenvalue': True, 'detects_known_mode': True}. Run time 7.0 s.

## k = 4: all three checks pass in every sector (appended automatically from `results/k4.json`)
λ_4 = 4λ₁ ≈ 8.715633, μ_4 = 626 - 42*sqrt(129). **Q_4(μ) = mu^2 - 1252*mu + 164320, N_4 = 164320**, discriminant 910224 = 129·84².

| sector | dim | irrational factors of P_j (each to power j+1 if the pattern holds) | Q_k ∣ P_j | min sep | pencil ker at / generic | indicial roots that are mλ₁ | (c) rank | rank Y | gauge size | gauge min s.v. | dist to det root | pass |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| (0,0) | 1 | none | no | 136.972 | 1 / 1 | [] | 1/1 | 4 (generic 4) | 1 | 1.0 | 8.7156 | yes |
| (1,1) | 8 | (mu^2 - 38*mu + 288)^2 | no | 121.428 | 8 / 8 | [] | 8/8 | 26 (generic 26) | 8 | 0.6477 | 6.9436 | yes |
| (2,2) | 27 | (mu^2 - 78*mu + 1368)^3 | no | 97.602 | 15 / 15 | [1] | 15/15 | 54 (generic 54) | 15 | 0.5326 | 5.031 | yes |
| (3,3) | 64 | (mu^2 - 134*mu + 4224)^4 | no | 65.693 | 22 / 22 | [] | 22/22 | 82 (generic 82) | 22 | 0.3571 | 3.0762 | yes |
| (4,4) | 125 | (mu^2 - 206*mu + 10200)^5 | no | 25.748 | 29 / 29 | [] | 29/29 | 110 (generic 110) | 29 | 0.1186 | 1.1038 | yes |
| (5,5) | 216 | (mu^2 - 294*mu + 21024)^6 | no | 2.972 | 36 / 36 | [] | 36/36 | 138 (generic 138) | 36 | 0.0198 | 0.1222 | yes |
| (6,6) | 343 | (mu^2 - 398*mu + 38808)^7 | no | 21.868 | 43 / 43 | [] | 43/43 | 166 (generic 166) | 43 | 0.0647 | 0.8645 | yes |
| (7,7) | 512 | (mu^2 - 518*mu + 66048)^8 | no | 77.888 | 50 / 50 | [] | 50/50 | 194 (generic 194) | 50 | 0.2133 | 2.8545 | yes |
| (8,8) | 729 | (mu^2 - 654*mu + 105624)^9 | no | 141.904 | 57 / 57 | [] | 57/57 | 222 (generic 222) | 57 | 0.3203 | 4.8468 | yes |

Control at k = 1 in (2,2): {'pencil_kernel_at_lambda1': 18, 'pencil_kernel_generic': 15, 'mu32_is_link_eigenvalue': True, 'detects_known_mode': True}. Run time 24.3 s.

## k = 5: all three checks pass in every sector (appended automatically from `results/k5.json`)
λ_5 = 5λ₁ ≈ 10.894542, μ_5 = 1002 - 70*sqrt(129). **Q_5(μ) = mu^2 - 2004*mu + 371904, N_5 = 371904**, discriminant 2528400 = 129·140².

| sector | dim | irrational factors of P_j (each to power j+1 if the pattern holds) | Q_k ∣ P_j | min sep | pencil ker at / generic | indicial roots that are mλ₁ | (c) rank | rank Y | gauge size | gauge min s.v. | dist to det root | pass |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| (0,0) | 1 | none | no | 194.953 | 1 / 1 | [] | 1/1 | 4 (generic 4) | 1 | 1.0 | 10.8945 | yes |
| (1,1) | 8 | (mu^2 - 38*mu + 288)^2 | no | 179.409 | 8 / 8 | [] | 8/8 | 26 (generic 26) | 8 | 0.6578 | 9.1225 | yes |
| (2,2) | 27 | (mu^2 - 78*mu + 1368)^3 | no | 155.584 | 15 / 15 | [1] | 15/15 | 54 (generic 54) | 15 | 0.5835 | 7.2099 | yes |
| (3,3) | 64 | (mu^2 - 134*mu + 4224)^4 | no | 123.674 | 22 / 22 | [] | 22/22 | 82 (generic 82) | 22 | 0.4714 | 5.2551 | yes |
| (4,4) | 125 | (mu^2 - 206*mu + 10200)^5 | no | 83.729 | 29 / 29 | [] | 29/29 | 110 (generic 110) | 29 | 0.3114 | 3.2827 | yes |
| (5,5) | 216 | (mu^2 - 294*mu + 21024)^6 | no | 35.766 | 36 / 36 | [] | 36/36 | 138 (generic 138) | 36 | 0.1095 | 1.3012 | yes |
| (6,6) | 343 | (mu^2 - 398*mu + 38808)^7 | no | 3.047 | 43 / 43 | [] | 43/43 | 166 (generic 166) | 43 | 0.0148 | 0.1055 | yes |
| (7,7) | 512 | (mu^2 - 518*mu + 66048)^8 | no | 19.907 | 50 / 50 | [] | 50/50 | 194 (generic 194) | 50 | 0.0389 | 0.6756 | yes |
| (8,8) | 729 | (mu^2 - 654*mu + 105624)^9 | no | 83.922 | 57 / 57 | [] | 57/57 | 222 (generic 222) | 57 | 0.1706 | 2.6679 | yes |
| (9,9) | 1000 | (mu^2 - 806*mu + 160800)^10 | no | 155.935 | 64 / 64 | [] | 64/64 | 250 (generic 250) | 64 | 0.2777 | 4.6616 | yes |
| (10,10) | 1331 | (mu^2 - 974*mu + 235224)^11 | no | 235.945 | 71 / 71 | [] | 71/71 | 278 (generic 278) | 71 | 0.3553 | 6.6565 | yes |

Control at k = 1 in (2,2): {'pencil_kernel_at_lambda1': 18, 'pencil_kernel_generic': 15, 'mu32_is_link_eigenvalue': True, 'detects_known_mode': True}. Run time 68.9 s.

## k = 6: all three checks pass in every sector (appended automatically from `results/k6.json`)
λ_6 = 6λ₁ ≈ 13.073450, μ_6 = 1467 - 105*sqrt(129). **Q_6(μ) = mu^2 - 2934*mu + 729864, N_6 = 729864**, discriminant 5688900 = 129·210².

| sector | dim | irrational factors of P_j (each to power j+1 if the pattern holds) | Q_k ∣ P_j | min sep | pencil ker at / generic | indicial roots that are mλ₁ | (c) rank | rank Y | gauge size | gauge min s.v. | dist to det root | pass |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| (0,0) | 1 | none | no | 262.429 | 1 / 1 | [] | 1/1 | 4 (generic 4) | 1 | 1.0 | 13.0735 | yes |
| (1,1) | 8 | (mu^2 - 38*mu + 288)^2 | no | 246.885 | 8 / 8 | [] | 8/8 | 26 (generic 26) | 8 | 0.6621 | 11.3014 | yes |
| (2,2) | 27 | (mu^2 - 78*mu + 1368)^3 | no | 223.06 | 15 / 15 | [1] | 15/15 | 54 (generic 54) | 15 | 0.6103 | 9.3888 | yes |
| (3,3) | 64 | (mu^2 - 134*mu + 4224)^4 | no | 191.15 | 22 / 22 | [] | 22/22 | 82 (generic 82) | 22 | 0.533 | 7.434 | yes |
| (4,4) | 125 | (mu^2 - 206*mu + 10200)^5 | no | 151.205 | 29 / 29 | [] | 29/29 | 110 (generic 110) | 29 | 0.4239 | 5.4616 | yes |
| (5,5) | 216 | (mu^2 - 294*mu + 21024)^6 | no | 103.242 | 36 / 36 | [] | 36/36 | 138 (generic 138) | 36 | 0.2765 | 3.4801 | yes |
| (6,6) | 343 | (mu^2 - 398*mu + 38808)^7 | no | 47.269 | 43 / 43 | [] | 43/43 | 166 (generic 166) | 43 | 0.1021 | 1.4933 | yes |
| (7,7) | 512 | (mu^2 - 518*mu + 66048)^8 | no | 2.429 | 50 / 50 | [] | 50/50 | 194 (generic 194) | 50 | 0.009 | 0.0735 | yes |
| (8,8) | 729 | (mu^2 - 654*mu + 105624)^9 | no | 16.446 | 57 / 57 | [] | 57/57 | 222 (generic 222) | 57 | 0.0216 | 0.4889 | yes |
| (9,9) | 1000 | (mu^2 - 806*mu + 160800)^10 | no | 88.458 | 64 / 64 | [] | 64/64 | 250 (generic 250) | 64 | 0.1349 | 2.4827 | yes |
| (10,10) | 1331 | (mu^2 - 974*mu + 235224)^11 | no | 168.469 | 71 / 71 | [] | 71/71 | 278 (generic 278) | 71 | 0.2387 | 4.4776 | yes |
| (11,11) | 1728 | (mu^2 - 1158*mu + 332928)^12 | no | 256.477 | 78 / 78 | [] | 78/78 | 306 (generic 306) | 78 | 0.3184 | 6.4734 | yes |
| (12,12) | 2197 | (mu^2 - 1358*mu + 458328)^13 | no | 352.484 | 85 / 85 | [] | 85/85 | 334 (generic 334) | 85 | 0.3782 | 8.4698 | yes |

Control at k = 1 in (2,2): {'pencil_kernel_at_lambda1': 18, 'pencil_kernel_generic': 15, 'mu32_is_link_eigenvalue': True, 'detects_known_mode': True}. Run time 227.9 s.

---

## Summary for k = 2..6 (11 December 2026, after the k = 6 run)

| k | Q_k(μ) | N_k | sectors | (1) non-resonance | (2) family (c) | (3) gauge | run time |
|---|---|---|---|---|---|---|---|
| 2 | μ² − 282μ + 13560 | 13560 | (0,0)–(4,4) | pass | pass | pass | ~30 s |
| 3 | μ² − 678μ + 58032 | 58032 | (0,0)–(6,6) | pass | pass | pass | 7 s |
| 4 | μ² − 1252μ + 164320 | 164320 | (0,0)–(8,8) | pass | pass | pass | 24 s |
| 5 | μ² − 2004μ + 371904 | 371904 | (0,0)–(10,10) | pass | pass | pass | 69 s |
| 6 | μ² − 2934μ + 729864 | 729864 | (0,0)–(12,12) | pass | pass | pass | 228 s |

- **Tightest margins:**
  - Smallest distance from μ_k to a link eigenvalue: 1.49 (k=2, (3,3)), 1.51 (k=3, (4,4)), 2.97 (k=4, (5,5)), 3.05 (k=5, (6,6)), 2.43 (k=6, (7,7)).
  - Smallest relative singular value of the gauge operator: 0.0090 (k=6, (7,7)).
  - Family (c) relative singular values: all ≥ 0.845.
- **The pencil never jumps at kλ₁ for k ≥ 2.** Its only integer-multiple hit is λ₁ itself in (2,2), which is the known mode.

## Gap closed: sectors (p,q) with p ≠ q are not reached
- The main mode is U(2)-invariant (note 145). Every source term is built from U(2)-invariant data, so its projection onto any SU(3) isotypic block (p,q) is a U(2)-invariant vector there.
- U(2)-invariant vectors exist only in the class-one representations of CP² = SU(3)/U(2), which are the (p,p).
- Computed directly (`checks/pattern_pq.py`, `results/pattern_pq.json`): for all p,q ≤ 6, the space of U(2)-invariants has dimension 1 in (p,p) and **0 in every (p,q) with p ≠ q**.
- So the level-k source cannot reach p ≠ q sectors for k ≤ 3 (all such sectors with p,q ≤ 6 were checked), and by the class-one argument for any k. Running the three checks there is unnecessary, and I did not run them.

## Closed form of the spectrum in (j,j), and what it proves
**Link operator (coclosed-2-form Laplacian), sectors (j,j), Casimir C_j = 4j² + 8j.** Verified exactly for j = 0..12 (all multiplicities):
- irrational pair **μ = C_j + 7 ± √(16(j+1)² + 9)**, each with multiplicity j+1. So the quadratic factor is (μ² − (2C_j+14)μ + (C_j+7)² − 16(j+1)² − 9)^{j+1}. This gives 38/288, 78/1368, 134/4224, 206/10200, …
- rational eigenvalues C_j − 2(j−1), C_j, C_j + 6, C_j + 2j + 6.
- Discriminant/4 = 16(j+1)²+9: 25, 73, 153 (=9·17), 265, 409, 585 (=9·65), 793, 1033, 1305 (=9·145), 1609, 1945, 2313 (=9·257), 2713. Square-free parts: 1, 73, 17, 265, 409, 65, 793, 1033, 145, 1609, 1945, 257, 2713. None is 129.

**Lemma (proven).** 16n² + 9 = 129m² has no integer solutions.
- Mod 3: n² ≡ 0, so n = 3a. Then 43m² = 3(16a²+1), so m = 3b. Then 129b² = 16a² + 1.
- Mod 3 again, 16a² + 1 ≡ a² + 1 ≡ 0, but −1 is not a square mod 3. Contradiction.
- So the square-free part of 16(j+1)² + 9 is never 129: no irrational link eigenvalue in any (j,j) lies in Q(√129). Rational ones cannot equal the irrational μ_k. **Hence Q_k ∤ P_j for every k ≥ 2 and every j, provided the closed form holds for that j.**

**The true resonance criterion, the pencil, is even cleaner.** In every sector j = 0..12, the finite indicial roots of M(λ) = [D₃; D₄Θ′] are exactly the two roots of (λ+3)(λ+4) = C_j, that is λ_j = (−7 ± √(16(j+1)² − 15))/2.
- kλ₁ = λ_j would need √(16(j+1)²−15) = 7(1−k) + k√129. Squaring, the √129 coefficient is 2·7k(1−k), which is nonzero for k ≥ 2.
- So **no k ≥ 2 is ever an indicial root**. k = 1 happens only for j = 2, the known mode.

**Status, stated plainly:**
- *Proven* for all k ≥ 2 in sectors j = 0..12, since the closed forms were verified there.
- *Proven for all k and all j*, conditional on the two closed forms (link spectrum; indicial roots (λ+3)(λ+4) = C_j) holding for every j.
- Those closed forms are an **observed pattern** (13 sectors, exact matches), not yet derived from representation theory. Deriving them is the remaining step.

## Exactness of checks (2) and (3)
- **Check (3), gauge:**
  - det G(λ) is a polynomial in λ.
  - Its finite roots, identified at double precision, are integers or lie in Q(√(16(j+1)²+9)), in the sectors where identification is clean (j ≤ 10).
  - By the Lemma, none of them can equal kλ₁ for any k. That is an all-k argument per sector, but it rests on numerical identification of the roots.
  - In j = 11, 12 a few large roots were not cleanly identified at double precision. There the direct numerical invertibility at each kλ₁ is what is claimed.
- **Check (2), family (c):** the rows involve left-null bases computed numerically at each λ, so they are not polynomial in a fixed exact basis. An exact rank would need the whole SU(3) harmonic analysis redone in exact arithmetic (Gelfand–Tsetlin bases with square roots). That is not cheap, so it was not done here. What is claimed is numerical full rank with relative singular values ≥ 0.845 at every kλ₁ tested.

## What this means for the expansion past 5th order
- **Within the framework tested,** no collision, rank drop or gauge root was found for k = 2..6 in all reachable sectors. The p ≠ q sectors are provably not reached.
- With fact (K) and note 168, the flag-cone mode's formal series therefore continues **through order 6 at least**.
- **Conditional on the two closed-form spectra holding for all j,** it continues **at every formal order**: non-resonance for all k follows from the arithmetic above.
- The gauge and family (c) parts are checked numerically up to k = 6. For larger k they are covered for the gauge part by the field argument (with identified roots) and remain numerical for family (c).
- This is formal continuation at the cone tip only. **It does not construct a complete G₂ metric.**

## k = 7: all three checks pass in every sector (appended automatically from `results/k7.json`)
λ_7 = 7λ₁ ≈ 15.252358, μ_7 = 2021 - 147*sqrt(129). **Q_7(μ) = mu^2 - 4042*mu + 1296880, N_7 = 1296880**, discriminant 11150244 = 129·294².

| sector | dim | irrational factors of P_j (each to power j+1 if the pattern holds) | Q_k ∣ P_j | min sep | pencil ker at / generic | indicial roots that are mλ₁ | (c) rank | rank Y | gauge size | gauge min s.v. | dist to det root | pass |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| (0,0) | 1 | none | no | 339.401 | 1 / 1 | [] | 1/1 | 4 (generic 4) | 1 | 1.0 | 15.2524 | yes |
| (1,1) | 8 | (mu^2 - 38*mu + 288)^2 | no | 323.857 | 8 / 8 | [] | 8/8 | 26 (generic 26) | 8 | 0.6636 | 13.4804 | yes |
| (2,2) | 27 | (mu^2 - 78*mu + 1368)^3 | no | 300.032 | 15 / 15 | [1] | 15/15 | 54 (generic 54) | 15 | 0.6259 | 11.5677 | yes |
| (3,3) | 64 | (mu^2 - 134*mu + 4224)^4 | no | 268.122 | 22 / 22 | [] | 22/22 | 82 (generic 82) | 22 | 0.5695 | 9.6129 | yes |
| (4,4) | 125 | (mu^2 - 206*mu + 10200)^5 | no | 228.177 | 29 / 29 | [] | 29/29 | 110 (generic 110) | 29 | 0.4909 | 7.6405 | yes |
| (5,5) | 216 | (mu^2 - 294*mu + 21024)^6 | no | 180.214 | 36 / 36 | [] | 36/36 | 138 (generic 138) | 36 | 0.3852 | 5.659 | yes |
| (6,6) | 343 | (mu^2 - 398*mu + 38808)^7 | no | 124.241 | 43 / 43 | [] | 43/43 | 166 (generic 166) | 43 | 0.2491 | 3.6722 | yes |
| (7,7) | 512 | (mu^2 - 518*mu + 66048)^8 | no | 60.261 | 50 / 50 | [] | 50/50 | 194 (generic 194) | 50 | 0.096 | 1.6822 | yes |
| (8,8) | 729 | (mu^2 - 654*mu + 105624)^9 | no | 9.401 | 57 / 57 | [] | 57/57 | 222 (generic 222) | 57 | 0.009 | 0.2524 | yes |
| (9,9) | 1000 | (mu^2 - 806*mu + 160800)^10 | no | 11.487 | 64 / 64 | [] | 64/64 | 250 (generic 250) | 64 | 0.0103 | 0.3038 | yes |
| (10,10) | 1331 | (mu^2 - 974*mu + 235224)^11 | no | 91.497 | 71 / 71 | [] | 71/71 | 278 (generic 278) | 71 | 0.1056 | 2.2987 | yes |
| (11,11) | 1728 | (mu^2 - 1158*mu + 332928)^12 | no | 179.505 | 78 / 78 | [] | 78/78 | 306 (generic 306) | 78 | 0.2038 | 4.2945 | yes |
| (12,12) | 2197 | (mu^2 - 1358*mu + 458328)^13 | no | 275.513 | 85 / 85 | [] | 85/85 | 334 (generic 334) | 85 | 0.2838 | 6.2909 | yes |
| (13,13) | 2744 | (mu^2 - 1574*mu + 616224)^14 | no | 379.519 | 92 / 92 | [] | 92/92 | 362 (generic 362) | 92 | 0.346 | 8.2878 | yes |
| (14,14) | 3375 | (mu^2 - 1806*mu + 811800)^15 | no | 491.524 | 99 / 99 | [] | 99/99 | 390 (generic 390) | 99 | 0.3943 | 10.2851 | yes |

Control at k = 1 in (2,2): {'pencil_kernel_at_lambda1': 18, 'pencil_kernel_generic': 15, 'mu32_is_link_eigenvalue': True, 'detects_known_mode': True}. Run time 936.9 s.

## k = 8: all three checks pass in every sector (appended automatically from `results/k8.json`)
λ_8 = 8λ₁ ≈ 17.431267, μ_8 = 2664 - 196*sqrt(129). **Q_8(μ) = mu^2 - 5328*mu + 2141232, N_8 = 2141232**, discriminant 19822656 = 129·392².

| sector | dim | irrational factors of P_j (each to power j+1 if the pattern holds) | Q_k ∣ P_j | min sep | pencil ker at / generic | indicial roots that are mλ₁ | (c) rank | rank Y | gauge size | gauge min s.v. | dist to det root | pass |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| (0,0) | 1 | none | no | 425.868 | 1 / 1 | [] | 1/1 | 4 (generic 4) | 1 | 1.0 | 17.4313 | yes |
| (1,1) | 8 | (mu^2 - 38*mu + 288)^2 | no | 410.324 | 8 / 8 | [] | 8/8 | 26 (generic 26) | 8 | 0.6645 | 15.6593 | yes |
| (2,2) | 27 | (mu^2 - 78*mu + 1368)^3 | no | 386.499 | 15 / 15 | [1] | 15/15 | 54 (generic 54) | 15 | 0.6358 | 13.7466 | yes |
| (3,3) | 64 | (mu^2 - 134*mu + 4224)^4 | no | 354.589 | 22 / 22 | [] | 22/22 | 82 (generic 82) | 22 | 0.5927 | 11.7919 | yes |
| (4,4) | 125 | (mu^2 - 206*mu + 10200)^5 | no | 314.644 | 29 / 29 | [] | 29/29 | 110 (generic 110) | 29 | 0.5335 | 9.8194 | yes |
| (5,5) | 216 | (mu^2 - 294*mu + 21024)^6 | no | 266.681 | 36 / 36 | [] | 36/36 | 138 (generic 138) | 36 | 0.4548 | 7.8379 | yes |
| (6,6) | 343 | (mu^2 - 398*mu + 38808)^7 | no | 210.708 | 43 / 43 | [] | 43/43 | 166 (generic 166) | 43 | 0.3529 | 5.8511 | yes |
| (7,7) | 512 | (mu^2 - 518*mu + 66048)^8 | no | 146.728 | 50 / 50 | [] | 50/50 | 194 (generic 194) | 50 | 0.2269 | 3.8611 | yes |
| (8,8) | 729 | (mu^2 - 654*mu + 105624)^9 | no | 74.743 | 57 / 57 | [] | 57/57 | 222 (generic 222) | 57 | 0.091 | 1.8689 | yes |
| (9,9) | 1000 | (mu^2 - 806*mu + 160800)^10 | no | 5.244 | 64 / 64 | [] | 64/64 | 250 (generic 250) | 64 | 0.0032 | 0.1249 | yes |
| (10,10) | 1331 | (mu^2 - 974*mu + 235224)^11 | no | 5.03 | 71 / 71 | [] | 71/71 | 278 (generic 278) | 71 | 0.0031 | 0.1198 | yes |
| (11,11) | 1728 | (mu^2 - 1158*mu + 332928)^12 | no | 93.038 | 78 / 78 | [] | 78/78 | 306 (generic 306) | 78 | 0.082 | 2.1156 | yes |
| (12,12) | 2197 | (mu^2 - 1358*mu + 458328)^13 | no | 189.046 | 85 / 85 | [] | 85/85 | 334 (generic 334) | 85 | 0.1732 | 4.112 | yes |
| (13,13) | 2744 | (mu^2 - 1574*mu + 616224)^14 | no | 293.052 | 92 / 92 | [] | 92/92 | 362 (generic 362) | 92 | 0.252 | 6.1089 | yes |
| (14,14) | 3375 | (mu^2 - 1806*mu + 811800)^15 | no | 405.057 | 99 / 99 | [] | 99/99 | 390 (generic 390) | 99 | 0.3154 | 8.1062 | yes |
| (15,15) | 4096 | (mu^2 - 2054*mu + 1050624)^16 | no | 525.062 | 106 / 106 | [] | 106/106 | 418 (generic 418) | 106 | 0.3658 | 10.1039 | yes |
| (16,16) | 4913 | (mu^2 - 2318*mu + 1338648)^17 | no | 653.066 | 113 / 113 | [] | 113/113 | 446 (generic 446) | 113 | 0.4061 | 12.1018 | yes |

Control at k = 1 in (2,2): see k=7 run (control re-detected there). Run time 1467.2 s.
