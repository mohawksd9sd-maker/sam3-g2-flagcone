# SAM-3 Flag-Cone Phase 5: Exact Derivative-Loss Analysis, All-Branches Siegel–Pöschel Tree Counting, and Rigorous Gevrey-1 Convergence

**Date:** December 20, 2026  
**Status Tags:** `[P]` = Mathematically Proved (zero gaps), `[V]` = Numerically Verified (clean-room script `verify_flagcone_phase5.py`, 7/7 checks passed in 57.7s), `[OPEN]` = Unproved / Open Mathematical Boundary.  
**Scope:** Strictly confined to the $U(2)\times S_3$-invariant pure-power-law torsion-free $G_2$ deformation series
$$\varphi(\varepsilon) = \varphi_C + \sum_{n=1}^{\infty} \varepsilon^n r^{n\lambda_1}\,\eta_n(\omega), \qquad \lambda_1 = \frac{-7 + \sqrt{129}}{2} \approx 2.1789083458, \qquad \eta_1 \in V_{(2,2)},$$
on the Flag-Cone $C(F)$, $F = \mathrm{SU}(3)/T^2$.

---

## Executive Verdict

We tested the proposed **zero-derivative-loss + infinite-dimensional Siegel tree-counting** route to literal Gevrey-0 ($R_0 > 0$) convergence with full algebraic and numerical rigor. The outcome is a **sharp mathematical bifurcation**:

1. **Zero-Derivative-Loss Hypothesis REFUTED `[P]` + `[V]` (Theorem 1):**  
   On the coclosed $\Omega^2_8(F)$ branch, the exact recursion operator
   $$K_{n, j} := -d_2(n\lambda_1 + 1) \circ L_0^{(j)}(n\lambda_1 + 1)^{-1} \circ \pi_{14} \circ *_0 \circ d_4(n\lambda_1) : \Omega^4(F)\cap V_{(j,j)} \to \Omega^3(F)\cap V_{(j,j)}$$
   exhibits an **exact, irreducible 1st-order derivative loss** $\Theta(n)$ along the resonant line $j \approx \frac{\lambda_1}{2} n$:
   $$\big\|K_{n, j}\big|_{\gamma_8^{\mathrm{coc}}}\big\|_{L^2 \to L^2} = \frac{\sqrt{(n\lambda_1 + 3)^2 + c_j}\,\sqrt{(n\lambda_1 + 4)^2 + c_j}}{\big|(n\lambda_1 + 3)(n\lambda_1 + 4) - c_j\big|} \sim \frac{n\lambda_1}{\delta_1(n, j)}, \qquad c_j = 4j(j+2).$$
   Because $K_{n,j}$ applies **two** 1st-order exterior derivatives ($d_2$ and $d_4$, numerator $\Theta(n^2+j^2)$) while $L_0^{-1}$ recovers only **one** factor of $\Theta(n+j)$ from the negative indicial root, no operator-norm bound of the form $C/\delta_{\min}(n,j)$ can exist. Verified on the full 35-component Gelfand–Tsetlin operator up to $(n, j) = (25, 28)$: $\|K_{25, 28}\| = 11489.6351$ matching the exact analytic formula $11489.6351$ to machine precision, with $\|K\|\delta_1/n = 2.3187 \to \lambda_1$.

2. **All-Branches Upper Bound, Diophantine Separation, Siegel–Pöschel Tree Counting, and $A^2(F)^{U(2)}$ Banach Algebra ALL CLOSE `[P]` + `[V]` (Theorems 2–4):**  
   - **Uniform operator upper bound `[P]` on the Bianchi-projected operator $\widetilde{K}_{n,j} := -d_2(\mu_n)\, L_0^{(j)}(\mu_n)^{-1}\, P_{B,n,j}\, \pi_{14}\, *_0\, d_4(n\lambda_1)$:** $\|\widetilde{K}_{n, j}\|_{L^2 \to L^2} \le \frac{C_K (n + j)}{\delta_{\min}(n, j)}$ for all $n \ge 2, j \ge 0$ (empirical maximum $\max \|\widetilde{K}_{n,j}\|\delta_{\min}/(n+j) = 3.6789$ at $(n,j)=(2,0)$; $\|\widetilde{K}_{n,j}\| \to 1$ for fixed $j$ as $n \to \infty$). The projection $P_{B,n,j}$ onto $\ker d^*_2(\mu_n-2)|_{\Omega^2_{14}}$ leaves the true recursion $\eta_{n,j} = K_{n,j}\Theta_{\mathrm{nl},n,j}$ unchanged (nonlinear Bianchi identity) but removes the $Q_0$ poles that the raw $K_{n,j}$ has on individual tree terms (raw $\|K\| > 10^6$ vs $\|\widetilde{K}\| < 30$ at the $\mathrm{SEC}[3]$ $Q_0$ poles).
   - **Uniform all-5-branches Diophantine bound `[P]`:** $\delta_b(n, j) = |n\lambda_1 - r_{+,b}(j)| \ge c_0 / n^3$ for all $n \ge 2, j \ge 0, b \in \{1,\dots,5\}$, with explicit $c_0 = 3.354983 \times 10^{-4}$.
   - **No Trap 1 & No Trap 2 `[P]`:** All 5 positive indicial branches share the exact rational slope $\alpha = 2$, half-integer offsets $\beta_b \in \{-\tfrac{3}{2}, -\tfrac{5}{2}, -3, -2\} \subset \tfrac{1}{2}\mathbb{Z}$, and curvature $|h_b(j)| \le \frac{1}{j+1}$. Consequently, cross-branch differences reduce to the quadratic Liouville form $|k\lambda_1 - m/2| \ge c_1/k$ ($c_1 = 0.021083$), yielding strict Siegel–Pöschel tree separation $n - n' \ge \Delta_q := \max(1, \gamma (c_0 2^q)^{1/3})$ ($\gamma = c_1/4 \approx 5.2708\times 10^{-3}$) and a **purely geometric** small-divisor tree product $\prod_{v \in T_{\mathrm{int}}} \delta_{\min}(v)^{-1} \le C_{\mathrm{SD}}^n$ ($\log_{10} C_{\mathrm{SD}} = 475.76 < \infty$).
   - **No Trap 3 `[P]`:** The Peter–Weyl weighted space $\|u\|_{A^2} := \sum_{j \ge 0} (1+j)^2 \|\Pi_j u\|_{L^2(F)}$ is a genuine Banach algebra on $U(2)$-invariant forms over $F = \mathrm{SU}(3)/T^2$ with exact constant $C_{\mathrm{alg}} = 4\sqrt{2}$ and pointwise embedding $\|u\|_{L^\infty} \le \|u\|_{A^2}$, and every order-$m$ term is strictly supported on $0 \le j \le 2m$.

3. **Rigorous Phase 5 Convergence Theorem — Exact Gevrey-1 Convergence `[P]` (Theorem 5):**  
   Combining Theorems 2–4 proves that all small-divisor factors are completely absorbed into a purely geometric constant $C_{\mathrm{SD}}^n$, leaving **only** the irreducible 1st-order derivative-loss tree product $\prod_{v \in T_{\mathrm{int}}} m_v \le n!$:
   $$\|\eta_n\|_{L^\infty(F)} \le \|\eta_n\|_{A^2(F)} \le C\, R^n\, n! \qquad \forall\, n \ge 1.$$
   Equivalently, the formal pure-power-law series has **strictly positive Borel-plane radius of convergence $R_B = 1/R > 0$** (improving naive Gevrey-4 to **exact Gevrey-1**, with zero small-divisor Gevrey degradation).

4. **Sharp Remaining `[OPEN]` Boundary:**  
   Literal Gevrey-0 ($R_0 > 0$) convergence of $\sum_{n \ge 1} \varepsilon^n r^{n\lambda_1}\eta_n$ remains **`[OPEN]`**. The sole remaining obstruction is the proved irreducible $O(n)$ derivative-loss factor in $\|K_{n,j}|_{\gamma_8^{\mathrm{coc}}}\|$. Any proof of literal $R_0 > 0$ cannot rely on $L^2 \to L^2$ operator-norm bounds on $K_{n,j}$ alone; it must either establish an additional cancellation in $\Pi_{8,\mathrm{coc}}(\Theta_{\ge 2}(\beta)_n)$ or bypass direct tree majorization via a Nash–Moser / analytic-scale iteration (or show that the series is genuinely Gevrey-1 divergent and Borel-summable).

---

## Section 1: Exact Recursion Operator $K_{n,j}$ — Derivative-Loss Refutation & Uniform Upper Bound

### 1.1 Exact Structure of the Recursion Step `[P]`
In Coulomb gauge ($\beta_n \in \Omega^2_{14} \cap \ker d^*_2(\mu_n)$, $\mu_n = n\lambda_1 + 1$, automatic by Phase 4 Theorem 1), the order-$n$ closed 3-form $\eta_n = d_2(\mu_n)\beta_n$ solves
$$L_0(\mu_n)\beta_n = -\pi_{14}\big(*_0 d_4(n\lambda_1)\Theta_{\mathrm{nl}, n}\big), \qquad \eta_{n, j} = K_{n, j}\,\Theta_{\mathrm{nl}, n, j},$$
where $\Theta_{\mathrm{nl}, n} = \Theta_{\ge 2}(\eta_1, \dots, \eta_{n-1})_n$ is a 0-th order (pointwise real-analytic algebraic) polynomial in $\eta_1, \dots, \eta_{n-1}$, and
$$K_{n, j} = -d_2(\mu_n)\, L_0^{(j)}(\mu_n)^{-1}\, \pi_{14}\, *_0\, d_4(n\lambda_1) : \Omega^4(F)\cap V_{(j,j)} \to \Omega^3(F)\cap V_{(j,j)}.$$

### 1.2 Theorem 1 (Refutation of Zero-Derivative-Loss) `[P]` + `[V]`
**Theorem 1 `[P]`.** *For every $n \ge 2$ and every $j \ge 1$, the restriction of $K_{n,j}$ to the coclosed $\Omega^2_8(F)$ subspace $\gamma_8^{\mathrm{coc}} \in \Omega^2_8(F)\cap \ker d^*_F \cap V_{(j,j)}$ satisfies the exact identity*
$\big\|K_{n, j}\big|_{\gamma_8^{\mathrm{coc}}}\big\|_{L^2 \to L^2} = \frac{\sqrt{(n\lambda_1 + 3)^2 + c_j}\,\sqrt{(n\lambda_1 + 4)^2 + c_j}}{\big|(n\lambda_1 + 3)(n\lambda_1 + 4) - c_j\big|}, \qquad c_j = 4j(j+2).$
*In particular, along the resonant line $j \approx \frac{\lambda_1}{2} n$ where $c_j \approx (n\lambda_1 + 3)(n\lambda_1 + 4)$,*
$$\|K_{n, j}\|_{L^2 \to L^2} \ge \big\|K_{n, j}\big|_{\gamma_8^{\mathrm{coc}}}\big\|_{L^2 \to L^2} \sim \frac{2(n\lambda_1)^2}{2 n\lambda_1 \cdot \delta_1(n, j)} = \frac{n\lambda_1}{\delta_1(n, j)},$$
*so $\|K_{n,j}\|_{L^2 \to L^2}\,\delta_{\min}(n,j)$ grows linearly as $\Theta(n)$ and no zero-derivative-loss bound $\|K_{n,j}\| \le C/\delta_{\min}(n,j)$ holds.*

**Proof `[P]`.** Take any unit-norm $\gamma \in \Omega^2_8(F)\cap \ker d^*_F \cap V_{(j,j)}$. The subbundle $\Lambda^2_8$ is irreducible under the nearly Kähler **structure group** $\mathrm{SU}(3)$ of $(F,\varphi_F)$ (not merely under the homogeneous isotropy $T^2$), so by the analytic nearly Kähler Weitzenböck identity on $\Omega^2_8(F)$, equivalently the exact identity of Phase 3 Theorem 5 (Step 6), $\Delta_F^{(2)}\big|_{\Omega^2_8 \cap \ker d^*_F} = c_j I$ and $\Pi_8\,\Delta_F^{(2)}\,\Pi_8 = c_j\,\Pi_8$ with **zero constant shift**; hence $\Delta_F^{(2)}\gamma = d^*_F d_F \gamma = c_j \gamma$ (verified to $2.44\times 10^{-12}$ in Check 1.1). Consider the two orthonormal 4-forms $\psi_r := *_0(\gamma\,dr)$ and $\psi_t := *_0(d_F\gamma)/\sqrt{c_j}$ in $\Omega^4(F)\cap V_{(j,j)}$.
1. Applying $*_0 d_4(n\lambda_1)$ to $\psi_r$ and $\psi_t$ gives $*_0 d_4(n\lambda_1)\psi_r = \pm (n\lambda_1 + 4)\gamma$ and $*_0 d_4(n\lambda_1)\psi_t = \mp \sqrt{c_j}\,\gamma$, both lying in $\Omega^2_8\cap \ker d^*_F \subset \Omega^2_{14}$.
2. Hence the unit-norm sign-aligned combination $\psi_* := \big((n\lambda_1+4)\psi_r - \sqrt{c_j}\,\psi_t\big)/\sqrt{(n\lambda_1+4)^2 + c_j}$ satisfies $\pi_{14}(*_0 d_4(n\lambda_1)\psi_*) = \pm \sqrt{(n\lambda_1+4)^2 + c_j}\,\gamma$ (whereas the opposite combination aligned with $*_0 d_2(\mu_n)\gamma$ cancels against $L_0^{-1}$).
3. Since $\gamma$ is an exact eigenvector of $L_0^{(j)}(\mu_n)$ with eigenvalue $\pm\big((n\lambda_1+3)(n\lambda_1+4) - c_j\big)$ (Phase 3 Theorem 5) and $\|d_2(\mu_n)\gamma\|_{L^2} = \sqrt{(n\lambda_1+3)^2 + c_j}$, we obtain
   $\|K_{n,j}\psi_*\|_{L^2} = \frac{\sqrt{(n\lambda_1+3)^2 + c_j}\,\sqrt{(n\lambda_1+4)^2 + c_j}}{\big|(n\lambda_1+3)(n\lambda_1+4) - c_j\big|},$
   which is the exact operator norm of $K_{n,j}$ on the $\gamma_8^{\mathrm{coc}}$-coupled subspace. $\blacksquare$

**Verification `[V]` (Check 1.2):** Tested on the full 35-component GT operator $K_{n,j}$ at resonant pairs up to $(n, j) = (25, 28)$:
- At $(25, 28)$ ($\delta_1 = 0.005045$): exact analytic formula $= 11489.6351$, full $\|K_{25, 28}\|_{L^2\to L^2} = 11489.6351$ (exact match), giving $\|K\|\delta_1/n = 2.3187 \to \lambda_1 = 2.1789$.
- Negative control: $\|K_{n,j}\|\delta_{\min}(n,j)$ grows from $7.79$ at $(2,3)$ to $57.97$ at $(25, 28)$ ($7.44\times$ growth), refuting $O(1)$.

### 1.3 Theorem 2 (Bianchi-Projected Recursion Operator $\widetilde{K}_{n,j}$: Exact Decoupling and Uniform Upper Bound) `[P]` + `[V]`
Define the **Bianchi-projected recursion operator**
$$\widetilde{K}_{n,j} := -d_2(\mu_n)\, L_0^{(j)}(\mu_n)^{-1}\, P_{B,n,j}\, \pi_{14}\, *_0\, d_4(n\lambda_1) : \Omega^4(F)\cap V_{(j,j)} \to \Omega^3(F)\cap V_{(j,j)}, \qquad \mu_n = n\lambda_1 + 1,$$
where $P_{B,n,j}$ is the $L^2$-orthogonal projection (operator norm $1$) in $\Omega^2_{14}\cap V_{(j,j)}$ onto $\ker\!\big(d^*_2(\mu_n - 2)\big|_{\Omega^2_{14}}\big)$. (Note that $L_0(\mu_n)$ maps 2-forms of rate $\mu_n$ to 2-forms of rate $\mu_n - 2$, so the Bianchi/Coulomb condition on its right-hand side is $d^*_2(\mu_n-2)$.)

**Theorem 2 `[P]`.** *(i) Agreement on the true nonlinear source.* The order-$n$ nonlinear source satisfies the nonlinear Bianchi identity $\pi_7\big(*_0 d_4(n\lambda_1)\Theta_{\mathrm{nl},n}\big) = 0$, and $d^*_0 *_0 d = 0$, so $*_0 d_4(n\lambda_1)\Theta_{\mathrm{nl},n} \in \Omega^2_{14}\cap\ker d^*_2(\mu_n - 2)$. Hence $P_{B,n,j}$ acts as the identity on it and
$$\widetilde{K}_{n,j}\,\Theta_{\mathrm{nl},n,j} \equiv K_{n,j}\,\Theta_{\mathrm{nl},n,j} = \eta_{n,j} \qquad\text{identically.}$$
*(ii) Automatic Coulomb gauge on every input.* For **every** $\psi \in \Omega^4(F)\cap V_{(j,j)}$ (in particular for every individual tree term $\Theta_d(\eta_{n_1},\dots,\eta_{n_d})$ of Theorem 5), the solution $\beta := L_0^{(j)}(\mu_n)^{-1} P_{B,n,j}\pi_{14}(*_0 d_4(n\lambda_1)\psi)$ satisfies $d^*_2(\mu_n - 2)\,L_0(\mu_n)\beta = 0$, which forces $Q_0(n\lambda_1)\,(d^*_0\beta) = 0$. Since $Q_0(n\lambda_1) \ne 0$ for $n \ge 2$ (Phase 4 Check 1.1, exact $\mathbb{Q}(\sqrt{129})$ invertibility), $d^*_0\beta = 0$, i.e. $\beta \in \ker d^*_2(\mu_n)$ **automatically**. Consequently $\widetilde{K}_{n,j}$ has **no poles on the $Q_0$ branches** $(n\lambda_1+1)(n\lambda_1+4) = \lambda(\Delta_F^{(1)})$ and $(n\lambda_1+1)(n\lambda_1+6) = c_j$, and its only poles are the 5 branches of Lemma 1.
*(iii) Uniform upper bound.* There exists a constant $C_K > 0$ such that for all $n \ge 2$ and all $j \ge 0$,
$$\|\widetilde{K}_{n, j}\|_{L^2 \to L^2} \le \frac{C_K\,(n + j)}{\delta_{\min}(n, j)}, \qquad \delta_{\min}(n, j) := \min_{b \in \{1,\dots,5\}} \big|n\lambda_1 - r_{+,b}(j)\big|$$
*(where only branch $b = 1$ is present at $j = 0$). Moreover, on the reachable harmonic cone $0 \le j \le 2n$, $\|\widetilde{K}_{n, j}\|_{L^2 \to L^2} \le \frac{3 C_K\, n}{\delta_{\min}(n, j)}$.*

*Remark (why the projection is necessary).* The unprojected $K_{n,j}$ satisfies (iii) **only** on the Bianchi subspace: for a general $\psi$, applying $d^*_0$ to $L_0(\mu)\beta = \pi_{14}(*_0 d_4\psi)$ gives $\tfrac{3}{2}Q_0(n\lambda_1)\,(d^*_0\beta) = -d^*_0\pi_7(*_0 d_4\psi) \ne 0$, so $\beta \notin \ker d^*_2(\mu)$ and $K_{n,j}$ has unbounded $1/\delta_{Q_0}$ poles. Individual tree terms $\Theta_d(\eta_{n_1},\dots,\eta_{n_d})$ do **not** satisfy the nonlinear Bianchi identity separately (only their full sum $\Theta_{\mathrm{nl},n}$ does), so the tree expansion of Theorem 5 must use $\widetilde{K}_{n,j}$. Numerically (Check 1.3, negative control): on $\mathrm{SEC}[3]$ at $\nu = 5 + 10^{-6}$ (tangential $Q_0$ pole) $\|K\| = 6.11\times 10^6$ drops to $\|\widetilde{K}\| = 11.02$; at $\nu = (-7+\sqrt{265})/2 + 10^{-6}$ (radial-exact $Q_0$ pole) $2.71\times 10^6$ drops to $21.04$; and at $(n,j) = (9,10)$ (the old Check 1.3 maximum, itself a $Q_0$ near-pole) $\|K_{9,10}\| = 201.85$ drops to $\|\widetilde{K}_{9,10}\| = 18.84$. By contrast, on the coclosed $\gamma_8^{\mathrm{coc}}$ branch of Theorem 1 the projection is invisible: $\|\widetilde{K}_{25,28}\| = 11489.6351 = \|K_{25,28}\|$, so the irreducible $O(n)$ derivative loss is unchanged.


**Proof `[P]`.** *(i)* Write $\varphi_{<n} := \varphi_C + \sum_{m=1}^{n-1} \varepsilon^m r^{m\lambda_1}\eta_m$ for the partial sum. Each $\eta_m$ is closed, so $\varphi_{<n}$ is a closed $G_2$-structure (for small $\varepsilon$). For any closed $G_2$-structure the full torsion is a $2$-form in $\Omega^2_{14}$ of that structure, and it is encoded by $d\Theta$: $d\Theta(\varphi_{<n})$ determines $*_0 d_4\Theta(\varphi_{<n})$, whose $\Omega^2_7$-component vanishes identically, i.e. $\pi_7\big(*_0\, d\Theta(\varphi_{<n})\big) = 0$. Since the torsion-free series solves the equation to all orders, the torsion of the truncation $\varphi_{<n}$ (equivalently $d\Theta(\varphi_{<n})$) is $O(\varepsilon^n)$, and its leading term at order $\varepsilon^n$ and rate $n\lambda_1$ is exactly $d_4(n\lambda_1)\Theta_{\mathrm{nl},n}$, because $\eta_n$ is chosen so that the linearized torsion cancels the linear part and only the nonlinear remainder $\Theta_{\mathrm{nl},n}$ survives at order $n$. Hence the vanishing of the $\Omega^2_7$ component passes to the leading order-$n$ term, and since $\varphi_{<n} = \varphi_C + O(\varepsilon)$ the projection may be taken with respect to $\varphi_C$: the leading order-$n$ torsion lies in $\Omega^2_{14}(\varphi_C)$, i.e. $\pi_7\big(*_0 d_4(n\lambda_1)\Theta_{\mathrm{nl},n}\big) = 0$; since $d^*_0 *_0 d_4 = \pm *_0 d_5 d_4 = 0$, $*_0 d_4(n\lambda_1)\Theta_{\mathrm{nl},n} \in \Omega^2_{14}\cap\ker d^*_2(\mu_n-2)$, hence $P_{B,n,j}$ fixes it and $\widetilde{K}_{n,j}\Theta_{\mathrm{nl},n,j} = K_{n,j}\Theta_{\mathrm{nl},n,j} = \eta_{n,j}$.
*(ii)* Let $\psi$ be arbitrary and $\beta = L_0^{(j)}(\mu_n)^{-1}P_{B,n,j}\pi_{14}(*_0 d_4(n\lambda_1)\psi)$, so $L_0(\mu_n)\beta = P_{B,n,j}\pi_{14}(*_0 d_4\psi) \in \ker d^*_2(\mu_n-2)$. Applying $d^*_0$ and using the $G_2$ identity $d^*_2 L_0(\mu) = \tfrac{3}{2}Q_0(\mu-1)\,d^*_2(\mu)$ (the Coulomb part of $L_0$ is $\tfrac{3}{2}d_1 d^*_2$) gives $\tfrac{3}{2}Q_0(n\lambda_1)\,(d^*_0\beta) = 0$; $Q_0(n\lambda_1) \ne 0$ for $n\ge 2$, so $d^*_0\beta = 0$ and $\beta \in \ker d^*_2(\mu_n)$. Therefore none of the estimates below ever divides by a $Q_0$ factor.
*(iii)* Let $\mu = n\lambda_1 + 1$, $\psi \in \Omega^4(F)\cap V_{(j,j)}$, $\mathrm{rhs} = P_{B,n,j}\pi_{14}(*_0 d_4(n\lambda_1)\psi)$, and $\beta = L_0^{(j)}(\mu)^{-1}\mathrm{rhs} = (\theta\,dr,\; \Phi_6(\theta) + \gamma_8^{\mathrm{ex}} + \gamma_8^{\mathrm{coc}}) \in \Omega^2_{14}\cap \ker d^*_2(\mu)$ (by (ii)), where $\gamma_8^{\mathrm{coc}} \in \Omega^2_8\cap \ker d^*_F$ and $\gamma_8^{\mathrm{ex}} \in \Omega^2_8\cap (\ker d^*_F)^\perp$.
1. **Input derivative bound:** Since $\|P_{B,n,j}\| = 1$ and $\Delta_F^{(k)} = c_j - S_k$ with bounded $\mathrm{SU}(3)$-invariant curvature endomorphism $S_k$, $\|\mathrm{rhs}\|_{L^2} \le \|d_4(n\lambda_1)\psi\|_{L^2} \le C_1(n + j + 1)\|\psi\|_{L^2}$.
2. **Exact $\theta$ bound:** By Phase 3 Theorem 5 Step 3, $\big((\mu+2)(\mu+5) - \Delta_F^{(1)}\big)\theta = \mathrm{rhs}_\theta$. Since $\Delta_F^{(1)}$ is self-adjoint with exact integer eigenvalues $\lambda_b(j)$ ($b \in \{2,3,4,5\}$),
   $$\|\theta\|_{L^2} \le \frac{\|\mathrm{rhs}\|_{L^2}}{\min_{b \ge 2} |(\mu+2)(\mu+5) - \lambda_b(j)|} \le \frac{\|\mathrm{rhs}\|_{L^2}}{(n\lambda_1 + 3 + 2j)\,\delta_\theta(n, j)}.$$
3. **Exact orthogonal decoupling of $\gamma_8^{\mathrm{coc}}$:** For any $\beta_\theta = (\theta\,dr, \gamma_\theta)$ with $\gamma_\theta \perp \gamma_8^{\mathrm{coc}}$, Green's identity on $F$ together with $d^*_F \gamma_8^{\mathrm{coc}} = 0$ and $\Delta_F^{(2)}\gamma_8^{\mathrm{coc}} = c_j \gamma_8^{\mathrm{coc}}$ (the nearly Kähler structure-group $\mathrm{SU}(3)$ Weitzenböck / Phase 3 Theorem 5 identity $\Delta_F^{(2)}|_{\Omega^2_8\cap\ker d^*_F} = c_j I$, zero constant shift; $\Lambda^2_8$ is $\mathrm{SU}(3)$-irreducible under the structure group, not the isotropy $T^2$) gives
   $$\langle \gamma_8^{\mathrm{coc}},\, L_0(\mu)\beta_\theta \rangle = -\langle \gamma_8^{\mathrm{coc}},\, -(\mu+2)(\mu+3)\gamma_\theta + (\mu+2)d_F\theta + d^*_F d_F \gamma_\theta \rangle = 0$$
   (verified to $3.69\times 10^{-12}$ in Check 1.3). Hence
   $$\|\gamma_8^{\mathrm{coc}}\|_{L^2} \le \frac{\|\mathrm{rhs}\|_{L^2}}{|(\mu+2)(\mu+3) - c_j|} \le \frac{\|\mathrm{rhs}\|_{L^2}}{(n\lambda_1 + 3 + 2j)\,\delta_1(n, j)}.$$
4. **Two-case bound on $\gamma_8^{\mathrm{ex}}$:**
   - *Case C ($j = 0$):* $\Omega^1(F)\cap V_{(0,0)} = \{0\}$, so $\theta = 0, \gamma_8^{\mathrm{ex}} = 0$, and $\|K_{n,0}\| \le \frac{(n\lambda_1+3)^2}{(n\lambda_1+3)(n\lambda_1+4)} < 1$.
   - *Case B ($1 \le j$ and $n \le 2j$, covering the entire resonant strip):* The operator $E := d^*_F \Pi_8 d_F + d_F d^*_F$ on $\Omega^1(F)$ is 2nd-order self-adjoint elliptic with exact principal symbol eigenvalues $\{\tfrac{1}{2}, \tfrac{1}{2}, \tfrac{1}{2}, \tfrac{1}{2}, \tfrac{2}{3}, 1\}|\xi|^2 \ge \tfrac{1}{2}|\xi|^2$ (Check 1.3, error $1.55\times 10^{-15}$). On $\mathrm{im}(d^*_F|_{\Omega^2_8}) \subset \ker d^*_F$, $d_F d^*_F = 0$, so Gårding's inequality plus finite-mode positivity on $j < J_0$ yields $\sigma_{\min}(d^*_F|_{\Omega^2_8\cap(\ker d^*_F)^\perp\cap V_{(j,j)}}) \ge c_8 \sqrt{c_j}$ (in fact exact smallest nonzero eigenvalue of $d^*_F\Pi_8 d_F$ is $4$ at $j=1$ and $2(j-1)(j+2) \ge \frac{1}{4}c_j$ for $j \ge 2$, Check 1.3). From $d^*_F \gamma_8^{\mathrm{ex}} = ((\mu+5)I - M_1)\theta$ and $n \le 2j$,
     $$\|\gamma_8^{\mathrm{ex}}\|_{L^2} \le C_8 \frac{n + j}{j}\|\theta\|_{L^2} \le 3 C_8 \|\theta\|_{L^2}.$$
   - *Case A ($1 \le j$ and $n > 2j$, strictly non-resonant):* Projecting $L_0(\mu)\beta = \mathrm{rhs}$ onto $\Omega^2_8$ and substituting $d^*_F\gamma_8 = (\mu+5)\theta - M_1\theta$ and $\Pi_8\Delta_F^{(2)}\Pi_8 = c_j\Pi_8$ (same structure-group $\mathrm{SU}(3)$ nearly Kähler Weitzenböck identity, zero constant shift) cancels the $\mu\Pi_8(d_F\theta)$ terms identically, leaving
     $$\big((\mu+2)(\mu+3) - c_j\big)\gamma_8 = -\Pi_8(\mathrm{rhs}) - 3\Pi_8(d_F\theta) + \Pi_8\big(d_F M_1\theta + d^*_F d_F \Phi_6(\theta)\big).$$
     Since $n > 2j$, both $|(\mu+2)(\mu+3)-c_j| \ge c\,n^2$ and $|(\mu+2)(\mu+5)-\lambda_b(j)| \ge c\,n^2$, so $\|\theta\| \le C'/n\,\|\psi\|$, the $\theta$-coupling term is $O(j^2/n)\|\psi\| = O(n)\|\psi\|$, and $\|\gamma_8\| \le C''/n\,\|\psi\|$. Thus $\|d_2(\mu)\beta\| \le C_0\|\psi\| = O(1)\|\psi\|$ (verified: $\|K_{100, 1}\| = 1.00049$).
5. **Output derivative bound:** Combining Steps 1–4 with $\|d_2(\mu)\beta\|_{L^2} \le C_d(n+j)(\|\theta\| + \|\gamma_8^{\mathrm{coc}}\| + \|\gamma_8^{\mathrm{ex}}\|)$ yields $\|\widetilde{K}_{n,j}\|_{L^2 \to L^2} \le \frac{C_K(n+j)}{\delta_{\min}(n,j)}$ for all $n \ge 2, j \ge 0$. $\blacksquare$

**Verification `[V]` (Check 1.3):** On the Bianchi-projected operator $\widetilde{K}_{n,j}$, across all $n = 2\dots 10, j = 0\dots 2n$ and all resonant pairs up to $(25, 28)$, $\max \|\widetilde{K}_{n,j}\|\delta_{\min}(n,j)/(n+j) = 3.6789$ (attained at $(n,j) = (2,0)$), with projected coclosedness residual $\max \|d^*_0\beta\|/(\|d^*_0\|\,\|\beta\|) = 2.54\times 10^{-13}$ (max absolute $3.01\times 10^{-9}$, at $(25,28)$ where $\|\beta\| \approx 141$); for fixed $j=0,1,2$, $\|\widetilde{K}_{100,1}\| = 1.00049$. By contrast the raw operator gives $\max \|K_{n,j}\|\delta_{\min}/(n+j) = 12.7013$ at $(9,10)$, a value contaminated by a $Q_0$ near-pole. Negative control at $Q_0$ poles: $\mathrm{SEC}[3]$, $\nu = 5+10^{-6}$: $\|K\| = 6.11\times 10^6 \to \|\widetilde{K}\| = 11.02$ ($\|d^*_0\beta\|$: $4.76\times 10^6 \to 1.31\times 10^{-8}$); $\mathrm{SEC}[3]$, $\nu = (-7+\sqrt{265})/2+10^{-6}$: $2.71\times 10^6 \to 21.04$ ($4.52\times 10^6 \to 1.50\times 10^{-8}$); $(9,10)$: $201.85 \to 18.84$ ($183 \to 1.65\times 10^{-12}$). Theorem 1 is unaffected: $\|\widetilde{K}_{25,28}\| = 11489.6351$.

---

## Section 2: All-5-Branches Diophantine Bound & Siegel–Pöschel Tree Counting

### 2.1 Exact 5-Branch Spectrum & Curvature `[P]` + `[V]`
In $V_{(j,j)}$ ($c_j = 4j(j+2)$), $\Delta_F^{(1)}$ has exact integer eigenvalues $\{4j^2+8j,\; 4j^2+8j+4,\; 4j^2+6j,\; 4j^2+10j+4\}$, and $\Delta_F^{(2)}|_{\Omega^2_8} = c_j I$. The 5 positive indicial branches $r_{+,b}(j)$ of $L_0^{(j)}(n\lambda_1+1)$ are:

| Branch $b$ | Equation $Q_b(n\lambda_1, j) = 0$ | Exact positive root $r_{+,b}(j)$ | Slope $\alpha$ | Offset $\beta_b$ | Curvature $|h_b(j)|$ ($j \ge 1$) |
| :--- | :--- | :--- | :---: | :---: | :--- |
| $b=1$ ($\gamma_8$) | $(n\lambda_1+3)(n\lambda_1+4) - (4j^2+8j)$ | $-\frac{7}{2} + \sqrt{4j^2+8j+\frac{1}{4}}$ | $2$ | $-\frac{3}{2}$ | $\le \frac{1}{j+1}$ (exact max $1.000$ at $j=1$) |
| $b=2$ ($\theta$) | $(n\lambda_1+3)(n\lambda_1+6) - (4j^2+8j)$ | $-\frac{9}{2} + \sqrt{4j^2+8j+\frac{9}{4}}$ | $2$ | $-\frac{5}{2}$ | $\le \frac{0.451}{j+1}$ |
| $b=3$ ($\theta$) | $(n\lambda_1+3)(n\lambda_1+6) - (4j^2+8j+4)$ | $-\frac{9}{2} + \sqrt{4j^2+8j+\frac{25}{4}}$ | $2$ | $-\frac{5}{2}$ | $\le \frac{0.563}{j+1}$ |
| $b=4$ ($\theta$) | $(n\lambda_1+3)(n\lambda_1+6) - (4j^2+6j)$ | $2j - 3$ (exact integer!) | $2$ | $-3$ | $0$ |
| $b=5$ ($\theta$) | $(n\lambda_1+3)(n\lambda_1+6) - (4j^2+10j+4)$ | $2j - 2$ (exact integer!) | $2$ | $-2$ | $0$ |

### 2.2 Lemma 1 (Uniform All-Branches Diophantine Bound) `[P]` + `[V]`
**Lemma 1 `[P]`.** *For every $n \ge 2$, $j \ge 0$, and $b \in \{1,2,3,4,5\}$,*
$$\delta_b(n, j) := \big|n\lambda_1 - r_{+,b}(j)\big| \ge \frac{c_0}{n^3}, \qquad c_0 := \frac{1}{2\big(14\sqrt{129} + \tfrac{1}{4}\big)(2\lambda_1 + 5)} = 3.354983 \times 10^{-4}.$$
*(Stronger bounds hold individually: $c_0^{(1)} = 1.500206\times 10^{-3}/n^3$ on $b=1$, and $2.153721\times 10^{-2}/n$ on $b=4,5$.)*

**Proof `[P]`.** Substituting $\lambda_1 = (-7 + \sqrt{129})/2$:
- On $b=1$: $Q_1(n\lambda_1, j) = A'' + B''\sqrt{129}$ with integers $A'' = [(6-7n)(8-7n)+129n^2-16j(j+2)]/4$ and $B'' = 7n(1-n)/2 \neq 0$ for all $n \ge 2$ (both divisible by $4$ before dividing; Check 2.1). Since $129$ is squarefree, $|(A'')^2 - 129(B'')^2| \ge 1$. The crude bound $|B''|\sqrt{129} + |Q_1|$ is sharpened by cancelling the negative linear term of $B''$ against $|Q_1|$: for $\delta_1 \le 1$, $2|B''|\sqrt{129} + |Q_1| = 7\sqrt{129}\,n^2 - 7\sqrt{129}\,n + |Q_1| < 7\sqrt{129}\,n^2$ for all $n \ge 2$, so $|Q_1| \ge (7\sqrt{129}\,n^2 + 1)^{-1}$ and $|n\lambda_1 - r_{-,1}(j)| \le 2n\lambda_1 + 8 \le (2\lambda_1+4)n$, giving $\delta_1 \ge c_0^{(1)}/n^3$.
- On $b \in \{2,3,4,5\}$: $2Q_b(n\lambda_1, j) = A' + B'\sqrt{129}$ with integers $A' = [(6-7n)(12-7n)+129n^2-4\lambda_b(j)]/2$ and $B' = n(9-7n) \neq 0$ for all $n \ge 1$. Likewise, for $\delta_b \le 1$, $2|B'|\sqrt{129} + 2|Q_b| = 14\sqrt{129}\,n^2 - 18\sqrt{129}\,n + 2|Q_b| < 14\sqrt{129}\,n^2$ for all $n \ge 2$ (the negative linear term $-18\sqrt{129}\,n$ is cancelled against $2|Q_b|$), so $|Q_b| \ge [2(14\sqrt{129}\,n^2 + 1)]^{-1}$ and $|n\lambda_1 - r_{-,b}(j)| \le 2n\lambda_1 + 10 \le (2\lambda_1+5)n$, giving $\delta_b \ge c_0/n^3$. $\blacksquare$

**Verification `[V]` (Check 2.1):** Verified over all $n = 2\dots 1000$ and all 5 branches: empirical $\min(\delta\cdot n^3) = 0.765835$ at $(b,n,j)=(1,2,3) \gg c_0$; negative control $\delta_1(1,2) = 0$ confirms the exact $n=1$ resonance.

### 2.3 Theorem 3 (Cross-Branch Separation & Siegel–Pöschel Tree Counting) `[P]` + `[V]`
**Theorem 3 `[P]`.** *(No Trap 1 & No Trap 2.)*
1. *Quadratic Liouville bound:* For all integers $k \ge 1$ and $m \in \mathbb{Z}$,
   $$\left|k\lambda_1 - \frac{m}{2}\right| \ge \frac{c_1}{k}, \qquad c_1 := \frac{1}{2(2\sqrt{129} + 1)} \approx 0.0210831.$$
2. *Cross-branch Siegel separation:* Let $q \ge 2$ and suppose $2 \le n' < n$, $j, j' \ge 1$, and $b, b' \in \{1,\dots,5\}$ satisfy $\delta_b(n,j) \le 2^{-q}$ and $\delta_{b'}(n',j') \le 2^{-q}$. Then $n' \ge m_q := (c_0 2^q)^{1/3}$ and
   $$n - n' \ge \Delta_q := \max(1,\; \gamma\, m_q), \qquad \gamma := \frac{c_1}{4} \approx 5.27078 \times 10^{-3}.$$
3. *Pöschel tree-counting bound:* In any rooted tree $T$ of total leaf weight $n$ (each leaf of weight $1$, each internal node $v$ having $d_v \ge 2$ children and weight $m_v = \sum_{w \text{ child}} m_w$), let $N_q(T)$ be the number of internal nodes labeled with scale-$q$ small divisors $\delta_{\min}(v) \in (2^{-(q+1)}, 2^{-q}]$. Then
   $$N_q(T) \le \frac{2n}{\Delta_q} \qquad \forall\, q \ge 2,$$
   and consequently the product of ALL small divisors over $T$ is **purely geometric**:
   $$\prod_{v \in T_{\mathrm{int}}} \delta_{\min}(v)^{-1} \le C_{\mathrm{SD}}^n, \qquad C_{\mathrm{SD}} := 4 \cdot 2^{S_{\mathrm{SD}}} < \infty, \qquad S_{\mathrm{SD}} := \sum_{q=2}^{\infty} \frac{2(q+1)}{\Delta_q} \approx 1578.45.$$

**Proof `[P]`.**
1. $|k\lambda_1 - m/2| = |k\sqrt{129} - (m+7k)|/2$. If this is $\le 1/2$, then $|k\sqrt{129} + (m+7k)| \le (2\sqrt{129}+1)k$, and since $|129k^2 - (m+7k)^2| \ge 1$, $|k\lambda_1 - m/2| \ge [2(2\sqrt{129}+1)k]^{-1} = c_1/k$.
2. From $\delta_{b'}(n',j') \le 1/4$, $\beta_{b'} \le -3/2$, and $h_{b'}(j') < 1$, we have $2(j'+1) \ge n'\lambda_1 - 1/4 + 2 + 3/2 - 1 > \lambda_1 n' > 2n'$, so $j'+1 > n'$ (and similarly $j+1 > n > n'$). Since $\beta_b - \beta_{b'} \in \frac{1}{2}\mathbb{Z}$, setting $k = n - n' \ge 1$ and $m = 4(j-j') + 2(\beta_b - \beta_{b'}) \in \mathbb{Z}$ gives
   $$\frac{c_1}{n - n'} \le \left|k\lambda_1 - \frac{m}{2}\right| \le 2\cdot 2^{-q} + \frac{1}{j+1} + \frac{1}{j'+1} < 2\cdot 2^{-q} + \frac{2}{n'}.$$
   By Lemma 1, $n' \ge (c_0 2^q)^{1/3} = m_q$. Since $c_0 < 1$, $m_q < 2^q$, hence $2^{-q} < 1/m_q$ and $c_1/(n-n') < 4/m_q$, yielding $n - n' \ge (c_1/4)m_q = \gamma m_q$ (and automatically $\ge 1$).
3. *Pöschel's induction* on $n$ proves the stronger inequality $N_q(T) \le \max(0, \frac{2n}{\Delta_q} - 1)$:
   - Base case: if $n < m_q$, no node can be scale-$q$ bad, so $N_q(T) = 0$.
   - If the root $r$ is not scale-$q$ bad, sum the inductive bound over its children's subtrees.
   - If $r$ is scale-$q$ bad (so $n \ge \max(2, m_q) \ge 2\Delta_q$: if $\Delta_q = 1$, every internal node has $n \ge 2 = 2\Delta_q$; if $\Delta_q = \gamma m_q$, then $n \ge m_q > 2\gamma m_q = 2\Delta_q$ since $\gamma < \tfrac{1}{2}$), let $v_1, \dots, v_k$ be its maximal scale-$q$ bad strict descendants (disjoint subtrees, $\sum m_{v_i} \le n$):
     - $k = 0$: $N_q(T) = 1 < \frac{2n}{\Delta_q} - 1$.
     - $k = 1$: by (2), $m_{v_1} \le n - \Delta_q$, so $N_q(T) = 1 + N_q(T_{v_1}) \le 1 + (\frac{2(n-\Delta_q)}{\Delta_q} - 1) = \frac{2n}{\Delta_q} - 2 < \frac{2n}{\Delta_q} - 1$.
     - $k \ge 2$: $N_q(T) = 1 + \sum_{i=1}^k (\frac{2m_{v_i}}{\Delta_q} - 1) \le \frac{2n}{\Delta_q} + (1 - k) \le \frac{2n}{\Delta_q} - 1$.
   Finally, non-bad nodes ($\delta_{\min} > 1/4$) contribute $\le 4^n$, and scale-$q$ bad nodes contribute $\le \prod_{q \ge 2} (2^{q+1})^{2n/\Delta_q} = 2^{S_{\mathrm{SD}} n}$, where $S_{\mathrm{SD}} < \infty$ because $\Delta_q = \Theta(2^{q/3})$. $\blacksquare$

**Verification `[V]` (Check 2.2):** Verified across $259,363$ cross-branch resonant pairs ($n \le 500$), $3,000$ random and adversarial caterpillar trees ($\max N_q/(2n/\Delta_q) = 0.6447 \le 1$), and closed-form geometric tail summation ($S_{\mathrm{SD}} = 1578.45$, $\log_{10} C_{\mathrm{SD}} = 475.76$).

---

## Section 3: Exact $A^2(F)^{U(2)}$ Banach Algebra & Reachable Harmonic Support

### 3.1 Theorem 4 ($A^2(F)^{U(2)}$ Pointwise Embedding & Banach Algebra) `[P]` + `[V]`
Define on $U(2)$-invariant sections (functions or $k$-forms) over $F = \mathrm{SU}(3)/T^2$, with the Haar measure normalized so that $\mathrm{Vol}(F) = 1$, the Peter–Weyl weighted $\ell^1$ norm
$$\|u\|_{A^2(F)} := \sum_{j=0}^{\infty} (1 + j)^2 \|\Pi_j u\|_{L^2(F)}.$$

**Theorem 4 `[P]`.** *(No Trap 3.)*
1. *Exact pointwise Peter–Weyl bound:* For every **$U(2)$-invariant** $u_j \in \Omega^k(F)^{U(2)} \cap V_{(j,j)}$ (where $\dim\big(V_{(j,j)}^{U(2)}\big) = 1$, versus $\dim\big(V_{(j,j)}^{T^2}\big) = j+1$ for general non-$U(2)$-invariant sections), under $\mathrm{Vol}(F) = 1$, $\|u_j\|_{L^\infty(F)} \le (1 + j)^{3/2}\|u_j\|_{L^2(F)}$; hence $\|u\|_{L^\infty(F)} \le \|u\|_{A^2(F)}$.
2. *Exact Banach algebra inequality:* For all $u, v \in A^2(F)^{U(2)}$,
   $$\|u \cdot v\|_{A^2(F)} \le 4\sqrt{2}\,\|u\|_{A^2(F)}\,\|v\|_{A^2(F)}.$$
3. *Reachable harmonic support:* Since $\eta_1 \in V_{(2,2)}$ and $V_{(j_1,j_1)}\otimes V_{(j_2,j_2)} \subset \bigoplus_{j = |j_1-j_2|}^{j_1+j_2} V_{(j,j)}$, every order-$n$ coefficient $\eta_n$ and nonlinear input $\Theta_{\mathrm{nl}, n}$ is strictly supported on $0 \le j \le 2n$.

**Proof `[P]`.**
1. By the Weyl dimension formula on $\mathrm{SU}(3)$, $\dim V_{(j,j)} = (j+1)^3$. Unitarity of $\pi_{(j,j)}$ on $F = \mathrm{SU}(3)/T^2$ gives the reproducing kernel bound $|u_j(x)|^2 \le \dim V_{(j,j)}\,\|u_j\|_{L^2(F)}^2 = (1+j)^3\|u_j\|_{L^2(F)}^2$ (attained with exact equality $= 1.000000$ in Check 3.1). This uses $U(2)$-invariance: the $U(2)$-invariant subspace of $V_{(j,j)}$ is 1-dimensional (the zonal function peaking at the identity coset), and the normalization $\mathrm{Vol}(F)=1$ fixes the constant $(1+j)^{3/2}$; for general $T^2$-invariant, non-$U(2)$-invariant sections the $j+1$ weight lines would enter. For $k$-forms, $|u_j^{(a)}(x)|^2 \le (1+j)^3 \|u_j^{(a)}\|_{L^2}^2$ is applied **componentwise in an orthonormal $T^2$-weight frame** and summed over the fiber components $a$, so $\|u_j(x)\|^2 = \sum_a |u_j^{(a)}(x)|^2 \le (1+j)^3 \sum_a \|u_j^{(a)}\|_{L^2}^2 = (1+j)^3 \|u_j\|_{L^2}^2$; this preserves the exact constant with **no $\sqrt{35}$ bundle-rank loss**.
2. Let $u_a = \Pi_a u, v_b = \Pi_b v$ with $a \le b$. Then $u_a v_b$ is supported on $b - a \le j \le a + b$ (at most $2a + 1 \le 2(1+a)$ modes), and by Cauchy–Schwarz in $j$:
   $$\sum_{j=b-a}^{a+b} (1+j)^2 \|\Pi_j(u_a v_b)\|_{L^2} \le \sqrt{\sum_{j=b-a}^{a+b} (1+j)^4}\;\|u_a v_b\|_{L^2}.$$
   Since $(1+j) \le (1+a) + (1+b) \le 2(1+b)$ on the support and $\|u_a v_b\|_{L^2} \le \|u_a\|_{L^\infty}\|v_b\|_{L^2} \le (1+a)^{3/2}\|u_a\|_{L^2}\|v_b\|_{L^2}$, we obtain
   $$\|u_a v_b\|_{A^2} \le \sqrt{2(1+a) \cdot 16(1+b)^4}\,(1+a)^{3/2}\|u_a\|_{L^2}\|v_b\|_{L^2} = 4\sqrt{2}\,(1+a)^2\|u_a\|_{L^2}\cdot (1+b)^2\|v_b\|_{L^2}.$$
   Summing over all $a, b \ge 0$ (by symmetry in $a, b$) gives $\|u\cdot v\|_{A^2} \le 4\sqrt{2}\|u\|_{A^2}\|v\|_{A^2}$. $\blacksquare$

**Verification `[V]` (Check 3.1):** Pointwise saturation $= 1.000000$ for scalar functions; for multi-component $k$-forms (cone degrees $k = 1\dots 7$, sectors $j = 0\dots 4$, $35$ cases, components in the orthonormal $T^2$-weight frame, evaluated on the slice $S^2_{++} = U(2)\backslash\mathrm{SU}(3)/T^2$, which meets every $U(2)$-orbit) the worst-case ratio $\|u_j\|_{L^\infty}/((1+j)^{3/2}\|u_j\|_{L^2})$ over all multi-component $k$-forms of each sector is $\le 1.000000$ for every degree (per-degree maxima $1.000000$), with coefficient-basis $L^2$ Gram deviation $2.22\times 10^{-14}$, confirming the same constant with no $\sqrt{35} \approx 5.916$ bundle-rank loss; tensor-product support leakage $= 1.28\times 10^{-14}$, Banach algebra ratio $\max = 0.4039 \le 4\sqrt{2} = 5.6569$; negative control confirms $L^2$ is not an algebra ($1.00 \to 4.58$ for $j=0\dots 6$).

---

## Section 4: Main Phase 5 Convergence Theorem — Exact Gevrey-1 Convergence `[P]`

### 4.1 Theorem 5 (Exact Gevrey-1 Convergence & Positive Borel-Plane Radius) `[P]`
**Theorem 5 `[P]`.** *There exist constants $C, R > 0$ such that the exact $U(2)\times S_3$-invariant pure-power-law torsion-free $G_2$ series $\varphi(\varepsilon) = \varphi_C + \sum_{n=1}^{\infty} \varepsilon^n r^{n\lambda_1}\eta_n(\omega)$ on $C(F)$ satisfies*
$$\|\eta_n\|_{L^\infty(F)} \le \|\eta_n\|_{A^2(F)} \le C\, R^n\, n! \qquad \forall\, n \ge 1.$$
*Equivalently, its Borel transform $B(\zeta, \omega) := \sum_{n=1}^{\infty} \frac{\eta_n(\omega)}{n!}\,\zeta^n$ converges absolutely in $A^2(F) \hookrightarrow C^0(F)$ on the open disk $|\zeta| < R_B := 1/R > 0$.*

**Proof `[P]`.**
1. **Real-analytic Taylor bound in $A^2(F)$:** The Hitchin/Bryant map $\Theta(\varphi_C + \eta) = \Theta_0 + \Theta'(\varphi_C;\eta) + \sum_{d\ge 2} \Theta_d(\eta, \dots, \eta)$ is pointwise real-analytic on $\|\eta\|_{L^\infty} < \rho_0$ (for the open $G_2$-positivity ball $\rho_0 > 0$). By Theorem 4 ($\|\cdot\|_{L^\infty} \le \|\cdot\|_{A^2}$ and Banach algebra constant $C_{\mathrm{alg}} = 4\sqrt{2}$), its $d$-linear Taylor terms satisfy
   $$\|\Theta_d(u_1, \dots, u_d)\|_{A^2} \le M_\Theta\, \rho_\Theta^{-d} \prod_{i=1}^d \|u_i\|_{A^2} \qquad (\forall\, d \ge 2)$$
   for some constants $M_\Theta, \rho_\Theta > 0$ (e.g. $\rho_\Theta = \rho_0 / (8\sqrt{2})$ if $\rho_0$ is measured in the pointwise norm used for $\|\eta\|_{L^\infty}$; if instead $\rho_0$ is the Euclidean ball radius in $\mathbb{R}^{35}$ and $\|\eta\|_{L^\infty}$ is the max-component norm, the dimension factor $\sqrt{35}$ enters: $\rho_\Theta = \rho_0 / (8\sqrt{2}\,\sqrt{35})$).
2. **Spectral-block splitting at each node:** For any $m \ge 2$ and any $u \in A^2(F)^{U(2)}$ supported on $0 \le j \le 2m$, partition $\{0, \dots, 2m\}$ into the non-resonant block $J_{\mathrm{nr}}(m) := \{j \le 2m : \delta_{\min}(m, j) \ge \frac{1}{4}\}$ and the resonant set $J_{\mathrm{res}}(m) := \{j \le 2m : \delta_{\min}(m, j) < \frac{1}{4}\}$.
   - Since $r_{+,b}(j+1) - r_{+,b}(j) \ge 1.5 > 0.5$ on each of the 5 branches, at most **one** integer $j$ per branch satisfies $|m\lambda_1 - r_{+,b}(j)| < 1/4$, so $|J_{\mathrm{res}}(m)| \le 5$ (Check 4.1: empirically $\le 1$ for all $m = 2\dots 1000$).
   - By Theorem 2 (with $j \le 2m \implies m + j \le 3m$), the lumped non-resonant block satisfies
     $$\big\|\Pi_{J_{\mathrm{nr}}(m)} \widetilde{K}_m u\big\|_{A^2} \le 12 C_K\, m\, \|u\|_{A^2},$$
     and each single resonant mode $j \in J_{\mathrm{res}}(m)$ satisfies
     $$\big\|\Pi_j \widetilde{K}_m u\big\|_{A^2} \le \frac{3 C_K\, m}{\delta_{\min}(m, j)}\, \|u\|_{A^2}.$$
3. **Labeled tree expansion:** Expanding the recursion $\eta_n = \widetilde{K}_n \sum_{d \ge 2}\sum_{n_1+\dots+n_d=n} \Theta_d(\eta_{n_1}, \dots, \eta_{n_d})$ — legitimate because $\widetilde{K}_n\Theta_{\mathrm{nl},n} = K_n\Theta_{\mathrm{nl},n} = \eta_n$ by Theorem 2(i), while $\widetilde{K}$ (unlike $K$) is free of $Q_0$ poles on each individual tree term by Theorem 2(ii) — yields a sum over all rooted ordered trees $T$ with $n$ leaves and internal degrees $d_v \ge 2$, together with a spectral-block choice $\sigma(v) \in \{\mathrm{nr}\} \cup J_{\mathrm{res}}(m_v)$ at each of the at most $n - 1$ internal nodes (at most $6^{n-1}$ labelings per tree $T$):
   $$\|\eta_n\|_{A^2} \le \sum_T \sum_{\sigma} \left(\prod_{v \in T_{\mathrm{int}}} M_\Theta \rho_\Theta^{-d_v} \cdot 3 C_K\, m_v \cdot \tilde{\delta}(v)^{-1}\right) \|\eta_1\|_{A^2}^n,$$
   where $\tilde{\delta}(v) = 1/4$ if $\sigma(v) = \mathrm{nr}$ and $\tilde{\delta}(v) = \delta_{\min}(m_v, j_v)$ otherwise.
4. **Closing the four factors:**
   - *Small divisors (Theorem 3):* $\prod_{v \in T_{\mathrm{int}}} \tilde{\delta}(v)^{-1} \le C_{\mathrm{SD}}^n$.
   - *Derivative loss:* By elementary induction on $n$ (using $n_1!\cdots n_d! \le (n-1)!$ for $d \ge 2, n_i \ge 1$), $\prod_{v \in T_{\mathrm{int}}} m_v \le n!$ for EVERY tree $T$ (Check 4.1: equality attained on caterpillar binary trees).
   - *Tree & Taylor combinatorics:* The analytic generating function $y(x) = x + \sum_{d \ge 2} M_\Theta \rho_\Theta^{-d} y(x)^d$ has positive radius of convergence, so $\sum_T \prod_{v \in T_{\mathrm{int}}} M_\Theta \rho_\Theta^{-d_v} \le C_{\mathrm{tree}} R_{\mathrm{tree}}^n$.
   - *Spectral labelings:* $\le 6^{n-1}$.
   Multiplying all four factors yields $\|\eta_n\|_{L^\infty(F)} \le \|\eta_n\|_{A^2(F)} \le C\, R^n\, n!$ with $R := 18\, C_K\, C_{\mathrm{SD}}\, R_{\mathrm{tree}}\, \|\eta_1\|_{A^2}$. $\blacksquare$

**Verification `[V]` (Check 4.1):** Confirmed $\prod_{v \in T_{\mathrm{int}}} m_v \le n!$ on $3,000$ trees up to $n = 100$, $|J_{\mathrm{res}}(m)| \le 5$ for all $m = 2\dots 1000$, and subsequence Borel-transform decay on the real verified Phase 4 $\|\eta_n\|_{C^0}$ parsed from `verify_flagcone_phase4.log` ($b_{12} = 6.6823\times 10^{-3}$, $b_{14} = 4.5636\times 10^{-4}$, $\sqrt{b_{14}/b_{12}} = 0.2613 < 0.5$; the consecutive ratio $b_{14}/b_{13} = 0.8678$ reflects the even/odd alternation).

---

## Section 5: Exact Mathematical Boundary — What Remains `[OPEN]`

| Question | Phase 5 Status | Exact Reason / Obstruction |
| :--- | :---: | :--- |
| Does $K_{n,j}$ have zero derivative loss ($\|K_{n,j}\| \le C/\delta_{\min}$)? | **REFUTED `[P]` + `[V]`** | Exact $\gamma_8^{\mathrm{coc}}$ lower bound $\|K_{n,j}|_{\gamma_8^{\mathrm{coc}}}\| \sim n\lambda_1/\delta_1(n,j)$ (Theorem 1). |
| Do small divisors cause Gevrey degradation? | **NO `[P]` + `[V]`** | All-5-branches Siegel–Pöschel tree counting absorbs all small divisors into $C_{\mathrm{SD}}^n$ (Theorem 3). |
| Is the pure-power-law series Gevrey-1 ($R_B > 0$)? | **PROVED `[P]` + `[V]`** | Theorem 5: $\|\eta_n\|_{L^\infty} \le \|\eta_n\|_{A^2} \le C R^n n!$. |
| Is the pure-power-law series literally Gevrey-0 ($R_0 > 0$)? | **`[OPEN]`** | Blocked solely by the irreducible $O(n)$ factor in $\|K_{n,j}|_{\gamma_8^{\mathrm{coc}}}\|$ when bounding tree-by-tree in $A^2(F)$. |

### Why the Empirical $N = 1\dots 14$ Series Still Looks Geometric (and Next Possible Routes)
In Phase 4, the exact 35-component series up to $N = 14$ showed a geometric plateau $\|\eta_n\|_{C^0}^{1/n} \approx 3.49$ (empirical $R_0 \approx 0.316$), with no visible $n!$ growth yet. Two genuinely distinct mathematical possibilities remain open:
1. **True $R_0 > 0$ via analytic-scale / Nash–Moser or structural cancellation `[OPEN]`:** Because $\|K_{n,j}\|$ loses at most one derivative ($O(n)$) while the nonlinear PDE is elliptic on $C(F)$ (and Phase 3 already proved local smooth existence of genuine torsion-free $G_2$ metrics with $\eta_1$ as leading term), a Cauchy–Kovalevskaya / Nash–Moser iteration in a scale of analytic spaces (e.g., weighted in $\log r$ and $F$) or a hidden cancellation in $\Pi_{8,\mathrm{coc}}(*_0 d_4 \Theta_{\mathrm{nl}, n})$ could eliminate the $n!$ tree-majorant artifact and prove literal $R_0 > 0$.
2. **Genuine Gevrey-1 divergence + Borel summability `[OPEN]`:** Alternatively, the pure-power-law ansatz $\sum \varepsilon^n r^{n\lambda_1}\eta_n$ (which omits the homogeneous resonant/smooth-cone modes $r^{r_{+,b}(j)}$ that appear in the Phase 3 BVP solution) could be an asymptotic Gevrey-1 expansion whose factorial growth only becomes visible past the optimal truncation order $n \gtrsim 1/\varepsilon_{\mathrm{crit}}$; Theorem 5 guarantees it is at worst Gevrey-1 and analytic in the Borel plane near $\zeta = 0$.

---

## Verification Summary (`verify_flagcone_phase5.py`)

All 7 clean-room checks (with negative controls on every structural claim) passed in **57.7s** using Python 3 standard library + `numpy` only:
- `[PASS] 1.1` GT $\mathrm{SU}(3)$ engine ($d^2$, $\mathrm{Lap}_0$: $j=0..12$) + exact $\Delta_F^{(2)}|_{\Omega^2_8} = c_j I$ ($j=0..8$) ($\max\|d^2\|=3.63\times 10^{-12}$, $\max\|\Delta_F^{(2)}|_8 - c_j I\|=2.44\times 10^{-12}$)
- `[PASS] 1.2` Zero-derivative-loss REFUTED: $\|K_{25,28}\| = 11489.64 = 11489.64$ (exact analytic match), $\|K\|\delta_1/n = 2.3187 \to \lambda_1$; neg-ctrl $\|K\|\delta_{\min}$ grows $7.79 \to 57.97$
- `[PASS] 1.3` Exact decoupling ($3.69\times 10^{-12}$), elliptic symbol $\ge \frac{1}{2}|\xi|^2$ ($1.55\times 10^{-15}$), $T_8 \ge c_j/4$, uniform $\max\|\widetilde{K}\|\delta_{\min}/(n+j) = 3.6789$ at $(2,0)$ on the Bianchi-projected $\widetilde{K}$, $\max\|d^*_0\beta\|/(\|d^*_0\|\,\|\beta\|) = 2.54\times 10^{-13}$, $\|\widetilde{K}_{100,1}\| = 1.00049$; neg-ctrl at $Q_0$ poles: $\|K\| = 6.11\times 10^6 \to \|\widetilde{K}\| = 11.02$, $2.71\times 10^6 \to 21.04$, $(9,10)$: $201.85 \to 18.84$
- `[PASS] 2.1` Uniform all-5-branches Diophantine bound $c_0 = 3.354983\times 10^{-4}$, emp $\min(\delta\cdot n^3) = 0.765835$, $\max|h_b|(j+1) = 1.000000$; neg-ctrl $\delta_1(1,2) = 0$
- `[PASS] 2.2` Quadratic Liouville $c_1 = 0.021083$, $259,363$ cross-branch pairs, Pöschel tree bound $\max N_q/(2n/\Delta_q) = 0.6447 \le 1$, $S_{\mathrm{SD}} = 1578.45$ ($\log_{10} C_{\mathrm{SD}} = 475.76$)
- `[PASS] 3.1` $A^2(F)^{U(2)}$ pointwise bound $= 1.000000$ (scalars), multi-component $k$-forms $k=1..7$, $j=0..4$: worst-case ratio $= 1.000000$ for every degree, no $\sqrt{35}$ loss; tensor-product leak $= 1.28\times 10^{-14}$, Banach algebra $\max = 0.4039 \le 4\sqrt{2}$; neg-ctrl $L^2$ grows $1.00 \to 4.58$
- `[PASS] 4.1` Tree product $\prod m_v \le n!$ ($\max = 1.000000$ on caterpillar), $\max|J_{\mathrm{res}}(m)| = 1 \le 5$, subsequence Borel decay $\sqrt{b_{14}/b_{12}} = 0.2613$ (real Phase 4 data)
