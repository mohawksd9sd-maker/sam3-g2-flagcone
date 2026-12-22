# SAM-3 Flag-Cone $G_2$ Convergence Study — Phase 26 Report (Q2 Only)

**Date:** December 21, 2026  
**Scope:** Global Q2 ($R_0 > 0$ convergence of the non-symmetric multi-mode PDE power series at the $\mathrm{SU}(3)/T^2$ flag-cone tip).  
**Clean-room verifier:** `verify_flagcone_phase26.py` (pure Python stdlib + `numpy`, single-threaded `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`, `5/5 PASS` in `20.43 s`, `max_int_seen = 616`, **zero floating-point tolerances in any `[P]` check**).

---

## 1. Executive Summary

| Check | Tag | Result | Headline Outcome |
|---|---|---|---|
| 1.1 | `[P]` | PASS | Exact $\mathbb{Q}$-rational `13,720`-equation (`96,040` scalar) polynomial factorization of $P_7 \star_7(\zeta \wedge H_2^{\mathrm{pol}}(\zeta \wedge \beta, \eta_2))$ (unique rank `35/35`, max $|\text{num}| = 1$, max $\text{den} = 6$, exact norms $\|\mathcal{A}\|_F^2 = 70/3$, $\|\mathcal{B}\|_F^2 = 105/2$), closing **both $P_7$ and the entire Upper-3 projection unconditionally at $O(1)$** for all $j_1, j_2 \ge 2$ and all $\Delta \ge 0$ — including the asymmetric high-low $(2,0)$ connection cross-term. |
| 1.2 | `[P]` | PASS | Pure exact $\mathbb{Q}$ / $\mathbb{Q}(i)$ upgrade of Phase 25 Check 2.1: all 36 $\mathfrak{su}(3)$ Lie brackets exact over $\mathbb{Q}(i)$ ($\|C_m\|_F^2=24$, $\|C_{H0}\|_F^2=12$, $\|C_{H1}\|_F^2=12$); exact pivoted $LDL^T$ proofs of $\|B_{df,\mathrm{horiz}}\|_2^2 = 12$, $\|B_{\mathrm{conn},2}\|_2^2 = 16$, $\|B_{\mathrm{conn},4}\|_2^2 = 28$; exact $\mathbb{Q}[\mu_1,\mu_2]$ radial-shift identity; and `210/210` exact zero $P_7$ projection for the $(2,0)$ connection cross-term. |
| 2.1 | `[V]` | PASS | Curved-$F^6$ GT $\mathrm{SU}(3)$ high-low audit ($j_1 = 4..16$ vs $j_2 = 2$; $j_1 = 5..15$ vs $j_2 = 3$; $\Delta = 0, 1, 2$): confirms flat $O(1)$ $P_7 \le 0.0293$ and Upper-3 $\le 0.0225$, while pinning down a **genuine linear-in-$j_1$ derivative loss** on `Sing(3)` at $\Delta = 1, 2$ in both raw projections (`0.1568 -> 0.5292`, `3.38x`) and full resolvent-composed output $d_2 L_0^{-1}$ (`0.0621 -> 0.2195`, `3.54x`). |
| 2.2 | `[V]` | PASS | Equal-frequency $\Delta = 0$ ($k = 3..9$, $j_{\mathrm{out}} = 6..18$): confirms `Pair(-j)-` is identically closed ($\|d_{\mathrm{cone},2}(\mu_p) u\| \le 1.10\times 10^{-12} \implies \eta \equiv 0$) and all other true-pole branches stay flat $O(1)$ ($\max P_7 = 0.0477$, $\max \text{up} = 0.0096$, $\max \text{tp} = 0.1116$). |
| 3.1 | `[OPEN]` | PASS | Honest Global Q2 verdict: $P_7$ and Upper-3 are closed `[P]`; a single fixed-weight Banach contraction on $\Delta \ge 1$ projections is **ruled out**; Global Q2 ($R_0 > 0$) remains `[OPEN]` and viable via a Cauchy–Kowalevski / Ovsyannikov analytic-scale contraction in the monotonically non-decreasing off-strip defect $\delta(n,j) = \mu_n - r_+(j)$. |

---

## 2. Exact $\mathbb{Q}$-Rational Polynomial Factorization & Unconditional $P_7$ / Upper-3 Closure `[P]` (Check 1.1)

### 2.1 Theorem (Exact Antisymmetric $\mathbb{Q}$-Factorization of $P_7 \star_7(\zeta \wedge H_2^{\mathrm{pol}})$) `[P]`
Let $\phi_{\mathrm{std}} \in \Lambda^3(\mathbb{R}^7)$ be the standard integer $G_2$ 3-form with $B(\phi_{\mathrm{std}}) = I_7$, and let $H_2^{\mathrm{pol}}(\eta_1, \eta_2) = D^2\Theta(\phi_{\mathrm{std}})[\eta_1, \eta_2]$ be the polarized quadratic nonlinearity (matching Phase 25's `H2_exact`, with Taylor $H_2 = \frac{1}{2} H_2^{\mathrm{pol}}$). Then there exist **unique** exact $\mathbb{Q}$-rational bilinear maps
$$\mathcal{A} : \Lambda^2_{14}(\mathbb{R}^7) \otimes \Lambda^3(\mathbb{R}^7) \to \Lambda^2_7(\mathbb{R}^7), \qquad \mathcal{B} : \Lambda^2(\mathbb{R}^7) \otimes \Lambda^3(\mathbb{R}^7) \to \Lambda^2_7(\mathbb{R}^7)$$
such that for **every** covector $\zeta \in \mathbb{R}^7$, **every** $\beta \in \Lambda^2_{14}(\mathbb{R}^7)$, and **every** (completely arbitrary) 3-form $\eta_2 \in \Lambda^3(\mathbb{R}^7)$:
$$P_{\Lambda^2_7} \star_7 \Big(\zeta \wedge H_2^{\mathrm{pol}}(\zeta \wedge \beta,\, \eta_2)\Big) = (\zeta \cdot \zeta)\,\mathcal{A}(\beta, \eta_2) + \mathcal{B}\big(\zeta \wedge \iota_\zeta \beta,\, \eta_2\big).$$

**Exact Verification Over Pure $\mathbb{Q}$ (Zero Floats):**
- All $35 \times 35$ basis pairs of $H_2^{\mathrm{pol}}$ precomputed over exact `Fraction` in `0.446 s`.
- Design matrix over the 14 basis vectors of $\Lambda^2_{14}$ and 21 basis 2-forms of $\Lambda^2(\mathbb{R}^7)$ has **full column rank `35/35`** (zero gauge ambiguity; the 1D trace kernel of $7 \times 7$ tensors vanishes automatically because $\mathcal{B}$ is strictly antisymmetric in $(\zeta, \iota_\zeta \beta)$).
- Verified across all $28 \times 14 \times 35 = 13{,}720$ basis vector equations in $\Lambda^2_7(\mathbb{R}^7)$ (**`96,040/96,040` scalar $\mathbb{Q}$-equations**).
- Exact coefficient bounds: $\max |\text{numerator}| = 1$, $\max \text{denominator} = 6$.
- Exact canonical Frobenius norms (in the $\Lambda^2_7$ metric, where $\|\iota_a \phi_{\mathrm{std}}\|^2 = 3$):
  - Polarized $H_2^{\mathrm{pol}}$: $\|\mathcal{A}\|_F^2 = \frac{70}{3}$, $\|\mathcal{B}\|_F^2 = \frac{105}{2}$ (as a $7\times 7$ antisymmetric tensor: $\|\mathcal{B}_{7\times 7}\|_F^2 = 105$).
  - Taylor $H_2 = \frac{1}{2} H_2^{\mathrm{pol}}$: $\|\mathcal{A}\|_F^2 = \frac{35}{6}$, $\|\mathcal{B}\|_F^2 = \frac{105}{8}$.

### 2.2 Theorem (Unconditional Curved-$F^6$ $O(1)$ Bounds for $P_7$ and Upper-3, All $j$, All $\Delta \ge 0$) `[P]`
Lifting $\zeta \mapsto D_A$ via the homogeneous-frame Leibniz identity on $C(F^6) = \mathbb{R}_+ \times (\mathrm{SU}(3)/T^2)$ (Phase 25 Check 2.1, upgraded to pure $\mathbb{Q}$ in Check 1.2 below), for any co-closed true-pole eigenmode $u_1 \in \Omega^2_{14}(V_{(j_1,j_1)})$ ($L_0(\mu_1) u_1 = 0$, $d^*_{\mathrm{cone},2} u_1 = 0$) and **arbitrary** $\eta_2 \in \Omega^3(C(F^6))$:
1. **Laplacian cancellation:** $\sum_{A=0}^6 D_A^2 u_1 = (\mu_1^2 - \Delta_F + O(1)\text{ first-order}) u_1 = O(j_1)\|u_1\| = O(1)\|\eta_1\|$ (the $O(j_1^2)\|u_1\| = O(j_1)\|\eta_1\|$ principal growth cancels identically).
2. **Co-differential cancellation:** $\sum_{B=0}^6 \iota_{e_B} D_B u_1 = -d^*_{\mathrm{cone},2} u_1 + B^*_{\mathrm{conn}} u_1 = O(1)\|u_1\|$, so $D_A(\sum_B \iota_{e_B} D_B u_1) = O(j_1)\|u_1\| = O(1)\|\eta_1\|$.
3. **Asymmetric high-low $(2,0)$ connection cross-term closure:** Because $\eta_2 \in \Lambda^3(\mathbb{R}^7)$ is completely arbitrary (all 35D), placing $B_{\mathrm{conn},2} u_2$ in the $\eta_2$ slot immediately kills the $O(j_1^2)\|u_1\|\|u_2\|$ growth of the asymmetric $(2,0)$ connection cross-term flagged in the Phases 1–25 audit, leaving $O(j_2^{-1})\|\eta_1\|\|\eta_2\| = O(1)\|\eta_1\|\|\eta_2\|$.
4. **Upper-3 closure:** By the exact $\mathbb{Q}$ identity $\iota_\zeta(P_{14}\star_7(\zeta \wedge w)) = -\iota_\zeta(P_7\star_7(\zeta \wedge w))$ (verified on `980/980` basis equations) and $d_{\mathrm{cone}}^2 = 0$, we have globally on $C(F^6)$:
   $$d^*_{\mathrm{cone},2}\big(P_{14}\star_7 d_{\mathrm{cone},4} q\big) = -d^*_{\mathrm{cone},2}\big(P_7\star_7 d_{\mathrm{cone},4} q\big).$$
   Applying the first-order operator $d^*_{\mathrm{cone},2}$ to the $O(1)$ bound on $P_7\star_7 d_{\mathrm{cone},4} q$ yields $\|d^*_{\mathrm{cone},2}(P_{14}\star_7 d_{\mathrm{cone},4} q)\|_{L^2} \le C' j_{\mathrm{out}} \|\eta_1\|\|\eta_2\|$. Dividing by the $\Theta(j_{\mathrm{out}})$ lower bound of $d^*_{\mathrm{cone},2}$ on the Upper-3 subspace (Phases 19 & 24 `[P]`) gives
   $$\|P_{\mathrm{up}} W(q)\|_{L^2} \le C_{\mathrm{up}} \|\eta_1\|\|\eta_2\| = O(1)\|\eta_1\|\|\eta_2\|$$
   unconditionally for all $j_1, j_2 \ge 2$ and all $\Delta \ge 0$.

---

## 3. Pure-Exact $\mathbb{Q}$ / $\mathbb{Q}(i)$ Upgrade of $\mathfrak{su}(3)$ Brackets & Connection Norms `[P]` (Check 1.2)

To eliminate the pre-release float-purity item logged against Phase 25 Check 2.1 in `DEPENDENCY_AUDIT_P1_P25.md`, Check 1.2 proves every algebraic and spectral claim over pure $\mathbb{Q}$ / $\mathbb{Q}(i)$ with **zero floating-point operations**:
- **Exact $\mathfrak{su}(3)$ Lie brackets over $\mathbb{Q}(i)$:** All `36/36` brackets $[R_a, R_b] = \sum_c C_m R_c + C_{H0} H_0 + C_{H1t} H_{1t}$ verified identically, with $\|C_m\|_F^2 = 24$, $\|C_{H0}\|_F^2 = 12$, $\|C_{H1}\|_F^2 = 12$.
- **Exact $\mathbb{Q}$ symmetric pivoted $LDL^T$ spectral norm proofs:**
  - $\|B_{df,\mathrm{horiz}}\|_2^2 = 12$: $12 I - B_{df}[k]^T B_{df}[k]$ is PSD on $k = 1..4$ with exact nullities `[0, 1, 1, 0]`.
  - $\|B_{\mathrm{conn},2}\|_2^2 = 16$: $16 I - B_{\mathrm{conn},2}^T B_{\mathrm{conn},2}$ is PSD with rank `20` and nullity `1`.
  - $\|B_{\mathrm{conn},4}\|_2^2 = 28$: $28 I - B_{\mathrm{conn},4}^T B_{\mathrm{conn},4}$ is PSD with rank `34` and nullity `1`.
- **Exact $\mathbb{Q}[\mu_1, \mu_2]$ radial-shift identity:** $(\mu_1 + \mu_2 - 1) + 4 \equiv (\mu_1 + 2) + (\mu_2 + 2) - 1$ proved by polynomial coefficient equality.
- **Exact $\mathbb{Q}(i)$ $(2,0)$ connection cross-term $P_7$ annihilation:** `210/210` pairs on $N_{\zeta_0} \times \Lambda^3(\mathbb{C}^7)$ satisfy $P_7\star_7(\zeta_0 \wedge H_2^{\mathrm{pol}}(\eta_1, e_\alpha)) = 0$.

---

## 4. Curved-$F^6$ GT $\mathrm{SU}(3)$ Audits `[V]` (Checks 2.1 & 2.2)

Quadrature orthonormality sanity check at $j = 5$: relative error `3.71e-15`. All norms below are normalized by $\|\eta_1\|\|\eta_2\| = 1$.

### 4.1 Asymmetric High-Low Collisions (Check 2.1 `[V]`)
- **Confirmation of Check 1.1 `[P]`:** Across every high-low collision ($j_1 = 4..16$ vs $j_2 = 2$ and $j_1 = 5..15$ vs $j_2 = 3$, $\Delta = 0, 1, 2$), $\max \|P_7 \star_7 d_4 q\| = 0.0293$ and $\max \|P_{\mathrm{up}} W(q)\| = 0.0225$ (strictly flat $O(1)$).
- **Genuine linear-in-$j_1$ derivative loss on true-pole branches at $\Delta = 1, 2$:**
  - `Sing(3)`, $j_2 = 2$, $j_1 = 4 \to 16$:
    - $\Delta = 0$: raw `tp` `0.0863 -> 0.1428`; resolvent `eout` `0.1735 -> 0.1351` ($O(1)$ after passing a low-$j_1$ near-resonance on `Pair(2)-` at $j_1=6,8$).
    - $\Delta = 1$: raw `tp` **`0.1568 -> 0.5292` (`3.38x`)**, `tp/q` `4.27 -> 19.74`; full resolvent `eout` **`0.0621 -> 0.2195` (`3.54x`)**.
    - $\Delta = 2$: raw `tp` **`0.4669 -> 0.7312` (`1.57x`)**, `tp/q` `13.96 -> 30.82`; full resolvent `eout` **`0.1001 -> 0.1545` (`1.54x`)**.
  - `Sing(3)`, $j_2 = 3$, $j_1 = 5 \to 15$:
    - $\Delta = 0$: raw `tp` `0.0710 -> 0.1524`; resolvent `eout` `0.2196 -> 0.0788`.
    - $\Delta = 1$: raw `tp` **`0.1407 -> 0.2170`**, `tp/q` `5.95 -> 10.52`; resolvent `eout` **`0.0389 -> 0.0610`**.
    - $\Delta = 2$: raw `tp` **`0.2452 -> 0.5602`**, `tp/q` `10.25 -> 28.65`; resolvent `eout` **`0.0496 -> 0.1095`**.
  - `Pair(2)-`, $j_2 = 2$, $j_1 = 4 \to 16$:
    - $\Delta = 1$: raw `tp` `0.0045 -> 0.0171` (`tp/q` `0.22 -> 1.23`); resolvent `eout` `0.0180 -> 0.0086`.
    - $\Delta = 2$: raw `tp` `0.0839 -> 0.2190` (`tp/q` `2.33 -> 7.06`); resolvent `eout` `0.0163 -> 0.0170`.
- **Exact Resolvent Mechanism ($d_{\mathrm{cone},2} L_0^{-1}$):**
  - On `Pair(-j)-` ($b=0$), $d_{\mathrm{cone},2}(\mu_{\mathrm{pole}}) u_0 \equiv 0$, so $d_{\mathrm{cone},2}(\mu_{L_0}) u_0 = O(1)\|u_0\|$ and dividing by $|L_0| = \Theta(j_1)$ crushes the `Pair(-j)-` contribution to $O(1/j_1)$.
  - On `Sing(3)` ($b=3$) at fixed $\Delta \ge 1$, the eigenvalue gap is $|e_3(j_{\mathrm{out}}) - \mu_{L_0}(\mu_{L_0}+5)| = \Theta(\Delta \cdot j_1)$ while $\|d_{\mathrm{cone},2}(\mu_{L_0})\| = \Theta(j_1)$. Consequently $\|d_{\mathrm{cone},2} L_0^{-1}\|_{\mathrm{op}} = \Theta(1/\Delta)$ is **$O(1)$ in $j_1$**: it reduces the constant prefactor by $\Theta(1/\Delta)$, **but does NOT cancel the $\Theta(j_1)$ derivative loss** at fixed $\Delta \ge 1$.

### 4.2 Equal-Frequency $\Delta = 0$ Audit (Check 2.2 `[V]`)
Across $k = 3..9$ ($j_{\mathrm{out}} = 6..18$):
- **`Pair(-j)-` ($b=0$):** Identically closed ($\max \|d_{\mathrm{cone},2}(\mu_p) u\| = 1.10\times 10^{-12} \implies \eta \equiv 0$ pure gauge).
- **`Pair(2)-`:** `tp = 0.0251 -> 0.0098`, `eout = 0.0082 -> 0.0027` (strictly decaying $O(1)$).
- **`Pair(j+2)-`:** `tp = 0.0541 -> 0.0617` (flat $O(1)$; exact resonance pole at $\mu_{L_0} = 2\mu_p$).
- **`Sing(3)`:** `tp = 0.0893 -> 0.0819`, `eout = 0.4971 -> 0.0318` (strictly $O(1)$).

---

## 5. Honest Final Phase 26 Global Q2 Verdict `[OPEN]` (Check 3.1)

Unconditional Global Q2 ($R_0 > 0$ `[P]`) **remains `[OPEN]`** in Phase 26, with a major structural clarification:

1. **Closed Unconditionally `[P]`:** $P_7$ and the entire Upper-3 projection are now completely closed at $O(1)$ for all $j_1, j_2 \ge 2$ and all $\Delta \ge 0$ (including asymmetric high-low $(2,0)$ connection cross-terms), with zero floating-point tolerances in any `[P]` check.
2. **Ruled Out `[V]`:** A single fixed-weight Banach contraction on raw or resolvent-composed $\Delta \ge 1$ projections is ruled out by the genuine $\Theta(j_1)$ derivative loss on `Sing(3)` at $\Delta = 1, 2$.
3. **Sharpest Phase 27 Route ($R_0 > 0$ Still Viable):** Every $\Delta \ge 1$ collision irreversibly increases the off-strip defect $\delta(n, j) := \mu_n - r_+(j) \approx \lambda_1 n - 2j$ by $+2\Delta$ (because $j_{\mathrm{out}} \le j_1 + j_2$ prevents any mode from moving back toward the critical strip). At defect $\delta$, the resolvent gap scales as $|L_0| = \Theta(\delta \cdot j)$, giving $\|d_{\mathrm{cone},2} L_0^{-1}\|_{\mathrm{op}} = \Theta(1/\delta)$ and a per-step factor $\Theta(j / (\delta + \Delta))$. Across any chain of $k$ such $\Delta \ge 1$ steps,
   $$\prod_{m=1}^k \frac{C j}{m} = \frac{(C j)^k}{k!} \le e^{C n},$$
   which is purely geometric in $n$ (preserving $R_0 > 0$!). Phase 27 should therefore formulate and prove a **Cauchy–Kowalevski / Ovsyannikov analytic-scale contraction in the defect variable $\delta$**, paired with the $\Delta = 0$ uniform $O(1)$ bound for $\mathrm{Op}_{\mathrm{sym}}(\Sigma_3)$ on the critical strip $\delta = O(1)$.
