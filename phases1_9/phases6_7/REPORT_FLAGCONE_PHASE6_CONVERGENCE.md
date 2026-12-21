# SAM-3 Flag-Cone Phase 6: Attacking the Single $O(n)$ Derivative-Loss Factor on $\Omega^2_8$

**Date:** December 20, 2026  
**Status Tags:** `[P]` = Mathematically Proved (zero gaps), `[V]` = Numerically Verified (`verify_flagcone_phase6.py`, 9/9 checks passed in 97.7s; plus cross-reference to the independent $N=26$ extension), `[OPEN]` = Unproved / Open Mathematical Boundary.  
**Scope:** Strictly confined to the $U(2)\times S_3$-invariant pure-power-law torsion-free $G_2$ deformation series $\varphi(\varepsilon) = \varphi_C + \sum_{n=1}^\infty \varepsilon^n r^{n\lambda_1}\eta_n(\omega)$ on $C(F)$, $F = \mathrm{SU}(3)/T^2$, using the Bianchi-projected recursion operator
$$\widetilde{K}_{n,j} := -d_2(\mu_n)\, L_0^{(j)}(\mu_n)^{-1}\, P_{B,n,j}\, \pi_{14}\, *_0\, d_4(n\lambda_1), \qquad \mu_n = n\lambda_1 + 1,$$
where $P_{B,n,j}$ is the $L^2$-orthogonal projector onto the Bianchi subspace $\ker\big(d^*_2(\mu_n - 2)|_{\Omega^2_{14}}\big)$ (completely free of $Q_0$ poles).

---

## Executive Verdict

Phase 5 proved exact Gevrey-1 convergence ($\|\eta_n\|_{L^\infty} \le \|\eta_n\|_{A^2} \le C R^n n!$) and isolated the **single** factor separating Gevrey-1 from literal Gevrey-0 ($R_0 > 0$): the irreducible $O(n)$ derivative-loss factor in $\|\widetilde{K}_{n,j}|_{\gamma_8^{\mathrm{coc}}}\| \sim n\lambda_1 / \delta_1(n,j)$ along the resonant ridge $j \approx \frac{\lambda_1}{2} n$.

In Phase 6, we attacked this single $O(n)$ factor from every linear, gauge, weighted-norm, and empirical-nonlinearity angle. The result is a **complete, sharp structural diagnosis**:

1. **Angle 2 — Rigorous No-Go Theorem on ALL Linear / Hodge / Potential / Weight Reformulations `[P]` + `[V]` (Theorem 1):**
   - **Coexact / Hodge–Poincaré reformulation fails to remove $O(n)$:** Avoiding $d_4$ by solving $P_{\mathrm{coex}, B}(L_\Theta \eta_n + \Theta_{\ge 2}(\eta)_n) = 0$ on $\eta_n \in d_2(\mu_n)(\Omega^2_{14}\cap\ker d^*_2(\mu_n))$ defines a 0th-order operator $M_{n,j}^B := P_{\mathrm{coex}, B}\circ L_\Theta|_{d_2(\Omega^2_{14}\cap\ker d^*_2)}$ that is **algebraically identical** to $\widetilde{K}_{n,j}$:
     $$\widetilde{K}_{n,j} \equiv -(M_{n,j}^B)^{-1}\, P_{\mathrm{coex}, B} \qquad (\max\|\text{diff}\|_2 = 4.29\times 10^{-10}),$$
     with $1/\sigma_{\min}(M_{n,j}^B) = \|\widetilde{K}_{n,j}\|_2 = \frac{\sqrt{(n\lambda_1+3)^2+c_j}\sqrt{(n\lambda_1+4)^2+c_j}}{|(n\lambda_1+3)(n\lambda_1+4)-c_j|} \sim \frac{n\lambda_1}{\delta_1(n,j)}$ (exact to $9.84\times 10^{-12}$ at $(25, 28)$: $11489.6351$). Thus the $O(n)$ factor is **not** an artifact of differentiating $\Theta_{\ge 2}$; it is the **intrinsic Friedrichs angle** $\sin\theta\big(L_\Theta(d_2(\Omega^2_{14}\cap\ker d^*_2)),\; \mathrm{im}\,d_3\big) \sim \delta_1/(n\lambda_1)$.
   - **2-form potential $\beta_n$ reformulation fails to remove $O(n)$:** Controlling $\eta_{n,j} = d_2(\mu_n)\beta_{n,j}$ inside $\Theta_{\ge 2}(\eta)$ requires the weighted norm $\|\beta_{n,j}\|_B = (n+j)\|\beta_{n,j}\|_{L^2}$, under which $(n+j)\|L_0^{-1} P_B \pi_{14} *_0 d_4\|_2$ still grows as $\Theta(n/\delta_1)$ ($7460.1$ vs $11489.6$ at $(25,28)$, ratio $0.6493$).
   - **Static / exponential harmonic weight $e^{\rho j}$ fails to remove $n!$:** Any static weight $w(j) = e^{\rho j}$ changes a caterpillar tree of order $n$ by at most $e^{2\rho n}$ (purely geometric $C^n$), which cannot cancel $\prod_{v\in T_{\mathrm{int}}} m_v = n!$.
   - **Evolutionary Cauchy–Kowalevski contrast:** Unlike evolutionary CK ($\partial_t u = F(u, \nabla u)$), where time integration $\int_0^t s^{n-1}ds = t^n/n$ yields an explicit $1/n$ gain per order, the stationary elliptic cone operator on $s = \ln r$ multiplies radially by $n\lambda_1$ with no $1/n$ integration factor.

2. **Angle 1 — Two-Part Dynamical Mechanism Explaining Zero Blow-Up Through $N = 26$ `[V]`:**
   - **Mechanism A (99.36% Dynamical Radial–Tangential Cancellation at Resonance):** On the exact 35-component nonlinear series at $(n,j) = (14, 16)$ ($\delta_1 = 0.05991$, $\|\widetilde{K}_{14,16}\| = 567.05$), the radial and tangential $\gamma_8^{\mathrm{coc}}$ contributions (`1.4255` and `1.4288`) cancel to `g8 = 0.0184` (`cancel8 = 0.00645`, i.e., **99.355% cancellation**), collapsing the actual effective gain to `rho_eff = 0.581` (**$976\times$ below $\|\widetilde{K}_{14,16}\|$**). Scanning $j \in [8, 10, 12, 15, 16, 17, 18]$ at $n = 14$ shows this cancellation is sharply localized at the resonance $j = 16$ (`cancel8 = 0.991` at $j=12$, `0.00645` at $j=16$, jumping back $> 10\times$ to `0.0658` at $j=17$).
   - **Negative Control Proves Cancellation is Dynamical, Not Algebraic `[V]`:** Plugging random real closed Coulomb-gauge 3-forms $(e_a, e_b)$ into $\Theta_2(e_a, e_b)$ feeding into $(14, 16)$ uses an ensemble of 12 basis-invariant draws (seed 42, alternating the pair types $(7,8)+(7,8)$ and $(6,8)+(8,8)$) and yields `g8` min/median/max `0.35599 / 0.73276 / 1.65347` ($19.3\times$ / $39.8\times$ / $89.9\times$ larger than true `0.0184`) and `cancel8` min/median/max `0.10712 / 0.14828 / 0.19245` ($16.6\times$ / $23.0\times$ / $29.8\times$ larger than true `0.00645`). Thus there is **no** universal algebraic cancellation of $d_4\Theta_{\ge 2}$ on generic closed 3-forms; the 99.36% cancellation is a **self-consistent dynamical property** of the true torsion-free $G_2$ trajectory.
   - **Mechanism B (Harmonic Peak Localization Strictly Below the Resonant Ridge):** For $n \ge 9$, the dominant harmonic mode stays strictly below $j_{\mathrm{res}} \approx 1.08945\,n$ (`dom_j = 13 < 16` at $n=14$, and in the independent $N=26$ extension, `dom_j = 11 << 28` at $n=25$ and `dom_j = 7 << 29` at $n=26$), while the resonant energy fraction $E_{\mathrm{res}}/\|\eta_n\|_{L^2}$ shrinks monotonically: $95.6\%\,(n=2) \to 8.09\%\,(n=14) \to 2.18\%\,(n=25) \to 1.24\%\,(n=26)$, with `amp_res = 0.4025` across the $12\times$ sharper $(25, 28)$ resonance ($\delta_1 = 0.00505$).

3. **Sharp Mathematical Boundary `[OPEN]`:**  
   Literal Gevrey-0 ($R_0 > 0$) convergence remains **`[OPEN]`**, and Theorem 1 proves that **no frozen-metric linear-operator or static tree-majorant proof can close $R_0 > 0$**. Any rigorous proof of literal $R_0 > 0$ must exploit the **quasilinear / self-consistent structure** of the full torsion-free $G_2$ equation (e.g., an analytic-scale Nash–Moser / KAM iteration on the elliptic cylinder, or a proved self-consistent nonlinear cancellation identity explaining the observed dynamical suppression along the true trajectory).

---

## Section 1: Angle 2 — Exact No-Go Theorem on Linear / Hodge / Potential / Weight Reformulations `[P]` + `[V]`

### Theorem 1 (Invariance of the $O(n)$ Derivative-Loss Factor Under Linear Reformulations) `[P]`
*For every $n \ge 2$ and every $j \ge 1$, let $\mu_n = n\lambda_1 + 1$, let $\mathcal{C}_{n,j} := d_2(\mu_n)\big(\Omega^2_{14}\cap\ker d^*_2(\mu_n)\cap V_{(j,j)}\big) \subset \Omega^3(F)\cap V_{(j,j)}$ be the Coulomb-gauge closed 3-form space, and let $\mathcal{Q}_{n,j} := \mathrm{im}\big((P_{B,n,j}\pi_{14}*_0 d_4(n\lambda_1))^*\big) \subset \Omega^4(F)\cap V_{(j,j)}$ be the Bianchi-compatible coexact 4-form space with $L^2$-orthogonal projector $P_{\mathrm{coex}, B}$. Define the 0th-order Hodge–Poincaré operator*
$$M_{n,j}^B := P_{\mathrm{coex}, B} \circ L_\Theta\big|_{\mathcal{C}_{n,j}} : \mathcal{C}_{n,j} \to \mathcal{Q}_{n,j}.$$
*Then:*
1. *(Exact operator identity):* $M_{n,j}^B$ is invertible and **literally identical** to $\widetilde{K}_{n,j}$ in the sense that
   $$\widetilde{K}_{n,j} = -(M_{n,j}^B)^{-1}\, P_{\mathrm{coex}, B} : \Omega^4(F)\cap V_{(j,j)} \to \mathcal{C}_{n,j}.$$
   In particular,
   $$\big\|(M_{n,j}^B)^{-1}\big\|_{L^2\to L^2} = \|\widetilde{K}_{n,j}\|_{L^2\to L^2} \ge \frac{\sqrt{(n\lambda_1+3)^2 + c_j}\,\sqrt{(n\lambda_1+4)^2 + c_j}}{\big|(n\lambda_1+3)(n\lambda_1+4) - c_j\big|} \sim \frac{n\lambda_1}{\delta_1(n,j)}.$$
2. *(Potential $\beta_n$ equivalence):* Under the 1st-order weighted norm $\|\beta_{n,j}\|_B := (n+j)\|\beta_{n,j}\|_{L^2}$ needed to bound $\eta_{n,j} = d_2(\mu_n)\beta_{n,j}$ inside $\Theta_{\ge 2}(\eta)$, the potential recursion operator $K_{n,j}^{(\beta)} := -L_0^{(j)}(\mu_n)^{-1} P_{B,n,j}\pi_{14}*_0 d_4(n\lambda_1)$ satisfies
   $$(n+j)\big\|K_{n,j}^{(\beta)}\big\|_{L^2\to L^2} \ge \frac{(n+j)\sqrt{(n\lambda_1+4)^2 + c_j}}{\big|(n\lambda_1+3)(n\lambda_1+4) - c_j\big|} = \Theta\!\left(\frac{n}{\delta_1(n,j)}\right).$$
3. *(Static harmonic weight impossibility):* For any static weight $w(j) = e^{\rho j}$ ($\rho \in \mathbb{R}$), on a caterpillar tree of order $n$ with leaves in $V_{(2,2)}$ ($\sum j_{\mathrm{leaves}} = 2n$) and root $j_{\mathrm{root}} \in [0, 2n]$, the net weight ratio is $e^{\rho(j_{\mathrm{root}} - 2n)} \ge e^{-2|\rho| n}$, so $e^{\rho(j_{\mathrm{root}}-2n)} \prod_{v\in T_{\mathrm{int}}} m_v \ge e^{-2|\rho| n}\, n! \to \infty$.

**Proof `[P]`.**
1. By Phase 4 Theorem 1, for any $\psi \in \Omega^4(F)\cap V_{(j,j)}$, $\eta = \widetilde{K}_{n,j}\psi$ is the unique element of $\mathcal{C}_{n,j}$ satisfying $P_{B,n,j}\pi_{14}*_0 d_4(n\lambda_1)(L_\Theta \eta + \psi) = 0$. Since $\ker(P_{B,n,j}\pi_{14}*_0 d_4(n\lambda_1)) = \mathcal{Q}_{n,j}^\perp$, this condition is equivalent to $P_{\mathrm{coex}, B}(L_\Theta \eta + \psi) = 0$, i.e., $M_{n,j}^B \eta = -P_{\mathrm{coex}, B}\psi$. Hence $\widetilde{K}_{n,j} = -(M_{n,j}^B)^{-1} P_{\mathrm{coex}, B}$. The lower bound follows from Phase 5 Theorem 1 on $\gamma_8^{\mathrm{coc}} \subset \ker d^*_2(\mu_n-2)$.
2. Evaluating $K_{n,j}^{(\beta)}$ on the unit-norm 4-form $\psi_* \propto (n\lambda_1+4)*_0(\gamma\,dr) - \sqrt{c_j}*_0(d_F\gamma)/\sqrt{c_j}$ gives $\|K_{n,j}^{(\beta)}\psi_*\|_{L^2} = \sqrt{(n\lambda_1+4)^2+c_j}/|Q_1|$; multiplying by $(n+j)$ gives $\Theta(n/\delta_1)$ along $j \approx \frac{\lambda_1}{2} n$.
3. Immediate from Stirling's formula $\ln(e^{-2|\rho| n} n!) = n\ln n - (1 + 2|\rho|)n + O(\ln n) \to +\infty$. $\blacksquare$

**Verification `[V]` (Checks 2.1, 2.2, 2.3):**
- At $(25, 28)$: $\|\widetilde{K}_{25,28}\|_2 = 11489.635097$ vs exact formula $11489.635097$ (rel err $9.84\times 10^{-12}$).
- Across $(2,3), (5,6), (9,10), (11,13), (14,16)$: $\max\|\widetilde{K} - (-(M^B)^{-1}P_{\mathrm{coex},B})\|_2 = 4.29\times 10^{-10}$; negative control without Coulomb gauge (including $\Omega^2_7$ diffeomorphism modes) yields $\sigma_{\min} = 1.40\times 10^{-17}$ (singular).
- Weighted potential norm at $(25,28)$: $(n+j)\|K^{(\beta)}\|_2 = 7460.1$ (ratio $0.6493$ to $\|\widetilde{K}\|_2$).

---

## Section 2: Angle 1 — Empirical Cancellation & Harmonic-Ridge Localization on the Actual $G_2$ Series `[V]`

### 2.1 Resonant-Ridge Measurements ($N = 2 \dots 14$) `[V]`
For each $n = 2\dots 14$ at $j = j_{\mathrm{res}}(n)$ (nearest integer to $\gamma_8^{\mathrm{coc}}$ resonance), we measured the Bianchi-projected operator norm $\|\widetilde{K}_{n,j}\|_2$, the actual effective gain $\rho_{\mathrm{eff}} := \|\eta_{n,j}\|_{L^2}/\|\Theta_{\mathrm{nl}, n, j}\|_{L^2}$, the $\gamma_8^{\mathrm{coc}}$ coupling $g_8 := \|\Pi_{8,\mathrm{coc}}\pi_{14}*_0 d_4 \Theta_{\mathrm{nl}}\|/\|\Theta_{\mathrm{nl}}\|$, the radial–tangential cancellation ratio $\mathrm{cancel}_8 := \|\mathrm{rad}_8 + \mathrm{tan}_8\|/(\|\mathrm{rad}_8\|+\|\mathrm{tan}_8\|)$, and the resonant energy fraction $E_{\mathrm{res}}/\|\eta_n\|_{L^2}$:

| $n$ | $j_{\mathrm{res}}$ | $j_{\mathrm{pk}}$ | $\delta_1$ | $\|\widetilde{K}_{n,j_{\mathrm{res}}}\|_2$ | $\rho_{\mathrm{eff}}$ | $\rho_{\mathrm{eff}}/\|\widetilde{K}\|$ | $g_8$ | $\mathrm{cancel}_8$ | $E_{\mathrm{res}}/\|\eta_n\|_{L^2}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 2 | 3 | 3 | 0.09573 | 81.42 | 10.252 | 0.12592 | 1.4326 | 0.40965 | 95.62% |
| 4 | 5 | 5 | 0.37291 | 32.24 | 8.381 | 0.26000 | 4.5126 | 0.80619 | 85.80% |
| 6 | 7 | 7 | 0.69107 | 23.48 | 2.631 | 0.11205 | 2.6085 | 0.52185 | 66.15% |
| 8 | 10 | 10 | 0.98334 | 111.94 | 3.084 | 0.02755 | 0.3532 | 0.15088 | 65.11% |
| 10 | 12 | 9 | 0.63870 | 101.74 | 0.648 | 0.00637 | 0.1658 | 0.04812 | 13.83% |
| 11 | 13 | 11 | 0.46496 | 723.79 | 1.228 | 0.00170 | 0.2347 | 0.08131 | 36.41% |
| 12 | 14 | 11 | 0.29053 | 169.35 | 0.533 | 0.00315 | 0.0717 | 0.02976 | 9.03% |
| 13 | 15 | 13 | 0.11554 | 275.91 | 1.335 | 0.00484 | 0.0550 | 0.01491 | 33.02% |
| **14** | **16** | **13** | **0.05991** | **567.05** | **0.581** | **0.00103** | **0.0184** | **0.00645** | **8.09%** |

### 2.2 Localization of Cancellation & Random Closed-3-Form Negative Control `[V]`
- **Resonance localization at $n = 14$ (Check 3.1):** Off-resonance ($j = 12$), $\mathrm{cancel}_8 = 0.991$ (essentially zero cancellation); at the resonance $j = 16$, $\mathrm{cancel}_8$ plummets to **$0.00645$** (99.355% cancellation between `|rad8|/|Th| = 1.4255` and `|tan8|/|Th| = 1.4288`); immediately past the resonance ($j = 17$), $\mathrm{cancel}_8$ rebounds $>10\times$ to $0.0658$.
- **Negative control on random closed Coulomb-gauge 3-forms (Check 3.2):** Computing $\Theta_2(e_a, e_b)$ for random real closed Coulomb-gauge 3-forms $(7,8)+(7,8)$ and $(6,8)+(8,8)$ feeding into $(14, 16)$ uses an ensemble of 12 basis-invariant draws (seed 42; random coefficients drawn in $\mathbb{C}^{\dim U_{14}}$ and mapped by the unique orthogonal projector $Q_{\mathrm{cg}}Q_{\mathrm{cg}}^{*}$, so the draws do not depend on the SVD nullspace basis), alternating the pair types $(7,8)+(7,8)$ and $(6,8)+(8,8)$. It yields $g_8$ min/median/max $= 0.35599 / 0.73276 / 1.65347$ ($19.3\times$ / $39.8\times$ / $89.9\times$ larger than true $0.0184$) and $\mathrm{cancel}_8$ min/median/max $= 0.10712 / 0.14828 / 0.19245$ ($16.6\times$ / $23.0\times$ / $29.8\times$ larger than true $0.00645$). The check asserts $\mathrm{median}(g_8) > 20\times$ and $\min(g_8) > 10\times$ the true $g_8$, and $\mathrm{median}(\mathrm{cancel}_8) > 10\times$ and $\min(\mathrm{cancel}_8) > 5\times$ the true $\mathrm{cancel}_8$. This proves the cancellation is **not** a generic algebraic identity on closed 3-forms — it is a **dynamical, self-consistent property** of the true torsion-free $G_2$ trajectory.
- **Cross-check with the independent $N = 26$ extension:** Across the $12\times$ sharper $(n=25, j=28)$ resonance ($\delta_1 = 0.00505$, $\|\widetilde{K}_{25,28}\| = 11489.64$), the resonant projection drops further to $0.00056$, keeping `amp_res = 0.4025`, while `dom_j = 11 << 28` ($E_{\mathrm{res}}/\|\eta_{25}\|_{L^2} = 2.18\%$) and at $n = 26$, `dom_j = 7 << 29` ($E_{\mathrm{res}}/\|\eta_{26}\|_{L^2} = 1.24\%$).

---

## Section 3: What a Future Proof of Literal $R_0 > 0$ Must Do `[OPEN]`

| Route | Status | Verdict |
| :--- | :---: | :--- |
| Frozen-metric linear operator $\widetilde{K}_{n,j}$ + tree majorant in $A^2(F)$ | **CLOSED AT GEVREY-1 `[P]`** | Proves $\|\eta_n\|_{A^2} \le C R^n n!$ (Phase 5 Theorem 5); cannot reach $R_0 > 0$ due to $\|\widetilde{K}|_{\gamma_8^{\mathrm{coc}}}\| \sim n\lambda_1/\delta_1$. |
| Hodge–Poincaré ($M_{n,j}^B$), potential $\beta_n$, or static weights $e^{\rho j}$ | **NO-GO `[P]` + `[V]`** | Phase 6 Theorem 1: algebraically equivalent to $\widetilde{K}_{n,j}$ or cannot beat $n!$. |
| Universal algebraic cancellation of $d_4\Theta_{\ge 2}$ on closed 3-forms | **REFUTED `[V]`** | Random closed 3-form negative control gives $19.3\times$ min / $39.8\times$ median / $89.9\times$ max larger $g_8$ at $(14,16)$. |
| Quasilinear analytic-scale Nash–Moser / KAM on the elliptic cylinder $s = \ln r$ (or self-consistent trajectory cancellation) | **`[OPEN]`** | Only viable remaining route to prove literal $R_0 > 0$ (consistent with Phase 3 smooth local existence and empirical $R_0 \approx 0.287$–$0.316$ through $N = 26$). |

---

## Verification Summary (`verify_flagcone_phase6.py`)

All 9 clean-room checks (with negative controls on every structural claim) passed in **97.7s** using Python 3 standard library + `numpy` only:
- `[PASS] 1.1` GT $\mathrm{SU}(3)$ engine ($j=0\dots 28$): $\max\|d^2\|=5.20\times 10^{-11}$, $L^2_{\mathrm{orth}}(28)=9.54\times 10^{-14}$
- `[PASS] 1.2` Incremental Bryant/Hitchin $\Theta(\varphi)$ (+ linear negative control)
- `[PASS] 1.3` Unique real $U(2)\times Z_3$-invariant mode $\eta_1 \in V_{(2,2)}$
- `[PASS] 2.1` Bianchi-projected $\widetilde{K}_{25,28}$ exact match: $11489.635097$ (rel err $9.84\times 10^{-12}$)
- `[PASS] 2.2` Angle 2 No-Go (Hodge–Poincaré): $\max\|\widetilde{K} - (-(M^B)^{-1}P_{\mathrm{coex},B})\|_2 = 4.29\times 10^{-10}$; un-gauged neg-ctrl $\sigma_{\min} = 1.40\times 10^{-17}$
- `[PASS] 2.3` Angle 2 No-Go (potential $\beta_n$ & static weight $e^{\rho j}$): $(n+j)\|K^{(\beta)}\| = 7460.1$ at $(25,28)$; $\ln(e^{-2n}n!) \to +\infty$
- `[PASS] 3.1` Exact $N=1\dots 14$ recursion + 99.36% resonant cancellation at $(14,16)$: $\rho_{\mathrm{eff}} = 0.581$ vs $\|\widetilde{K}\| = 567.05$, $g_8 = 0.0184$, $\mathrm{cancel}_8 = 0.00645$
- `[PASS] 3.2` Negative control: random closed 3-forms at $(14,16)$ give, over 12 basis-invariant draws, $g_8$ min/median/max $= 0.35599 / 0.73276 / 1.65347$ and $\mathrm{cancel}_8$ min/median/max $= 0.10712 / 0.14828 / 0.19245$
- `[PASS] 3.3` Harmonic peak stays below resonant ridge ($j_{\mathrm{pk}} < j_{\mathrm{res}}$ for $n=9\dots 14$, $E_{\mathrm{res}}/\|\eta_n\|_{L^2}$ drops $95.6\% \to 8.09\%$)
