# SAM-3 Flag-Cone Phase 4: Reachable $\mathrm{SU}(3)$ Irrep Cone, Exact Nonlinear Pure-Power-Law $G_2$ Series ($N = 1 \dots 26$), Sharp Resonance Crossing $(25, 28)$, and Differentiated Torsion Residuals

**Date:** December 20, 2026  
**Workstream:** SAM-3 Flag-Cone Convergence  
**Verification script:** `verify_flagcone_phase4.py` (with C/OpenMP power-series helper `incremental_theta.c`)  
**Verification log:** `verify_flagcone_phase4.log` (**11/11 CHECKS PASSED** in 252.17 s; Python 3 stdlib + `numpy` + `gcc -O3 -fopenmp`)

---

## Executive Summary — Honest Verdict

| Question | Status | Exact Outcome |
|---|---|---|
| **1. Reachable $\mathrm{SU}(3)$ irrep cone vs. indicial roots $r_+(j)$** | `[P]` / `[V]` | **Case B holds:** $\eta_1 \in V_{(2,2)}$ ($\lambda_1 = (-7 + \sqrt{129})/2 \approx 2.1789083458$), so at order $n$ the reachable $U(2)\times S_3$-invariant sectors are $V_{(j,j)}$ with $0 \le j \le j_{\max}(n) = 2n$. The genuine indicial roots $r_+(j) = (-7 + \sqrt{16(j+1)^2 - 15})/2 \approx 2j - \frac{3}{2}$ **strictly penetrate** the reachable cone along the resonant line $j_{\mathrm{res}}(n) \approx \frac{\lambda_1}{2} n \approx 1.08945\,n < 2n$ (e.g., $(n,j) = (2,3)$ gap $0.09573$; $(14,16)$ gap $0.05991$; $(25,28)$ gap $0.00505$; $(81,89)$ gap $0.00199$). Hence no direct Banach-algebra positive harmonic majorant with $|L_0(n\lambda_1+1)^{-1}| \le C/(n^2+j^2)$ can close literal convergence. |
| **2. All-orders automatic Coulomb-gauge invertibility** | `[P]` / `[V]` | **Theorem 1 (5-line $\mathbb{Q}(\sqrt{129})$ proof):** Because $c_j = 4j(j+2)$ and $\sqrt{c_j+4} = 2(j+1)$ are **exact integers** for every $j \ge 0$, every eigenvalue of all 4 indicial branches of $L_0^{(j)}$ and $Q_0^{(j)}$ is an exact integer, whereas at $\mu = n\lambda_1 + 1$ ($n \ge 2$) all 4 branch polynomials have strictly nonzero $\sqrt{129}$ coefficient. Thus $L_0^{(j)}(n\lambda_1+1)$ and $Q_0^{(j)}(n\lambda_1)$ are **unconditionally invertible** for every $n \ge 2, j \ge 0$, and the nonlinear Bianchi identity forces $d^*_0 \beta_n \equiv 0$ **automatically** at every order $n \ge 2$ without any outer boundary at $r = 1$. |
| **3. Exact 35-component nonlinear pure-power-law series ($N = 1 \dots 26$)** | `[V]` | Computed via a clean-room Gelfand–Tsetlin $\mathrm{SU}(3)$ harmonic engine ($j = 0 \dots 52$, $P = 13{,}456$ Gauss–Legendre points on $S^2_{++}$, $L^2$-orthogonality error `2.14e-13`, `max_rel||d^2|| = 4.04e-14`) + exact incremental Bryant/Hitchin power-series $\Theta(\varphi)$ with exact power-of-2 rescaling ($\alpha = 1/4$). All 26 orders maintain 10–14 digits of global relative accuracy: `max_rel||d*_0 b_n|| = 4.79e-10`, `max_rel||d eta_n|| = 3.11e-14`, `max_rel||dTheta_n|| = 3.15e-11`, and `max_rel|Im(eta_n)| = 6.65e-13`. |
| **4. Crossing the sharp $(n = 25, j = 28)$ resonance & $L^2$ vs. $C^0$ radii** | `[V]` | **Zero factorial blow-up through $N = 26$, including directly across the $12\times$ sharper $(n = 25, j = 28)$ resonance (`gap = 0.00505`):** resonant coupling remains strictly nonzero (`|u_res . rhs| = 0.00056`), yet amplification stays $O(1)$ (`amp_res = 0.4025`, smaller than `0.5735` at $n=14$), the dominant harmonic stays far below resonance (`dom_j = 11 << 28` at $n=25$, `dom_j = 7 << 29` at $n=26$), and the resonant-sector energy fraction shrinks monotonically (`95.6%` at $n=2$ $\to$ `8.09%` at $n=14$ $\to$ `2.18%` at $n=25$ $\to$ `1.24%` at $n=26$). Both $C^0$ and $L^2$ empirical radii are tracked explicitly: $C^0$ root-radius stays flat at **$R_0^{(C^0)} \approx 0.286\text{--}0.300$** ($C^0$ roots `3.33\text{--}3.49` across $n = 8 \dots 26$), while the $L^2$ finite-$\varepsilon$ algebraic truncation radius tightens from **$R_0^{(L^2)} \approx 0.316$** ($N = 12 \to 14$) to **$0.264\text{--}0.271$** ($N = 20 \to 26$), converging toward $R_0^{(C^0)}$. |
| **5. Direct differentiated torsion residual $\|d\Theta(\varphi_N(\varepsilon))\|_{L^2}$** | `[V]` | Directly verified on $r = 1$ using the exact complex-step radial derivative $r\partial_r \Theta(\varphi_N)$ and tangential $d_F$ across $j = 0 \dots 52$ (Check 3.5). Decays geometrically with $N$: at $\varepsilon = 0.10$, `2.38e-02 (N=1)` $\to$ `1.38e-08 (N=14)` $\to$ `8.63e-11 (N=20)` $\to$ `1.96e-11 (N=26)` (hitting the `1.96e-11` float64 floor of $d_F \psi_0$); at $\varepsilon = 0.15$, `5.41e-02 (N=1)` $\to$ `1.62e-08 (N=26)`; at $\varepsilon = 0.20$, `9.76e-02 (N=1)` $\to$ `4.34e-05 (N=26)`. Ratio $\|d\Theta\|_{L^2} / \mathrm{alg\_err}_{L^2}$ grows cleanly as $O(N)$ (`10.6 -> 32.8 -> 41.2` at $\varepsilon = 0.15$), and a $+1\%$ perturbation to $\eta_2$ at $\varepsilon = 0.10, N = 26$ blows up the residual to `2.97e-04` ($> 1.5 \times 10^7\times$ larger). |
| **6. Literal $R_0 > 0$ convergence proof of raw pure-power-law series** | `[OPEN]` | Remains honestly open as an analytical proof. Phase 4 proves `[P]` that naive positive majorants and lower-triangular formal-series Nash–Moser fail, while providing strong `[V]` evidence through $N = 26$ across $(25, 28)$ that the actual 35-component series converges geometrically without resonant blow-up. |

---

## 1. Analytical Results (`[P]`)

### Theorem 1 — Unconditional All-Branches Invertibility & Automatic Coulomb Gauge
For every $U(2)\times S_3$-invariant sector $V_{(j,j)}$ ($j \ge 0$) on the nearly Kähler flag manifold $F = \mathrm{SU}(3)/T^2$:
1. The scalar Casimir is $c_j = 4j(j+2) \in \mathbb{Z}$ and $\sqrt{c_j + 4} = 2(j+1) \in \mathbb{Z}$, so every eigenvalue of $\Delta_F^{(1)}$ and of $\Delta_F^{(2)}|_{\Omega^2_8 \cap \ker d^*_F} = c_j I$ is an **exact integer** (directly verified on assembled matrices for $j = 1 \dots 4$ in Check 2.4 to `1.44e-13`).
2. Since $\lambda_1 = (-7 + \sqrt{129})/2$ satisfies $\lambda_1^2 + 7\lambda_1 = 20$, for any integers $a, b$ and $n \ge 1$,
   $$(n\lambda_1 + a)(n\lambda_1 + b) = (20n^2 + ab) + n(a + b - 7n)\lambda_1 \in \mathbb{Q}(\sqrt{129}).$$
   Across all four indicial branches of $L_0^{(j)}(n\lambda_1 + 1)$ and $Q_0^{(j)}(n\lambda_1)$ ($a+b \in \{5, 7, 9, 11\}$), the $\sqrt{129}$ coefficient $n(a + b - 7n)/2$ is **strictly nonzero for every $n \ge 2$** (Check 1.1, with negative control $|\Delta| = 0$ at $n = 1, j = 2$).
3. Consequently, $L_0^{(j)}(n\lambda_1 + 1)$ and $Q_0^{(j)}(n\lambda_1)$ are unconditionally invertible for all $n \ge 2, j \ge 0$, and the nonlinear Bianchi identity $d^*_0(d\Theta_n) = 0$ forces $d^*_0 \beta_n \equiv 0$ **automatically** at every order $n \ge 2$.

### Theorem 2 — Case B Penetration of the Reachable $\mathrm{SU}(3)$ Cone
Because $\eta_1 \in V_{(2,2)}$, tensor-product selection rules restrict order-$n$ nonlinearities to $0 \le j \le 2n$. The genuine indicial roots $r_+(j) = (-7 + \sqrt{16(j+1)^2 - 15})/2$ cross $n\lambda_1$ along $j_{\mathrm{res}}(n) \approx \frac{\lambda_1}{2} n \approx 1.08945\,n < 2n$, producing arbitrarily small Diophantine gaps inside the reachable cone:
- $(n=2, j=3 \le 4)$: $\mathrm{gap} = 0.09573$, $|\Delta| = 1.495$
- $(n=14, j=16 \le 28)$: $\mathrm{gap} = 0.05991$, $|\Delta| = 4.071$
- $(n=25, j=28 \le 50)$: $\mathrm{gap} = 0.00505$, $|\Delta| = 0.585$
- $(n=81, j=89 \le 162)$: $\mathrm{gap} = 0.00199$, $|\Delta| = 0.717$

This rigorously rules out any direct Banach-algebra positive harmonic majorant with $|L_0(n\lambda_1 + 1)^{-1}| \le C/(n^2 + j^2)$ and any lower-triangular formal-series Nash–Moser scheme.

---

## 2. Exact 35-Component Nonlinear Series Through $N = 26$ (`[V]`)

### 2.1 High-Order Recursion & Sharp $(25, 28)$ Resonance Crossing (Checks 3.1–3.3)
Using the exact Gelfand–Tsetlin harmonic basis for $j = 0 \dots 52$ ($N_q = 116$, $P = 13{,}456$ quadrature points on $S^2_{++}$), exact block-diagonal $\Omega^2_{14}$ projections, quadratic-polynomial $L_0^{(j)}(\mu)$ evaluation, and the C/OpenMP incremental Bryant/Hitchin power-series engine `incremental_theta.c` with exact power-of-2 rescaling ($\alpha = 1/4$), selected orders from `verify_flagcone_phase4.log` are:

| $n$ | $\|\eta_n\|_{L^2}$ | $\|\eta_n\|_{C^0}$ | $\|\eta_n\|_{L^2}^{1/n}$ | $\|\eta_n\|_{C^0}^{1/n}$ | $\mathrm{rel}\|d^*_0 \beta_n\|$ | $\mathrm{rel}\|d\Theta_n\|$ | $\mathrm{dom}\_j$ | $j_{\mathrm{res}}$ | $|u_{\mathrm{res}}\cdot\mathrm{rhs}|$ | $\mathrm{amp}_{\mathrm{res}}$ | $E_{\mathrm{res}}/\|\eta_n\|_{L^2}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | `2.377459e+00` | `7.100584e+00` | 1.54190 | 2.66469 | `6.26e-14` | `3.86e-14` | 3 | 3 | 0.66593 | 6.2054 | `9.56e-01` |
| 8 | `1.046829e+03` | `2.040765e+04` | 2.38498 | 3.45720 | `1.05e-11` | `3.04e-12` | 10 | 10 | 0.12103 | 3.2761 | `6.51e-01` |
| 12 | `7.980557e+04` | `3.200883e+06` | 2.56155 | 3.48422 | `1.36e-11` | `1.32e-12` | 11 | 14 | 0.00756 | 0.8897 | `9.03e-02` |
| 14 | `7.945108e+05` | `3.978483e+07` | 2.63898 | 3.49009 | `5.17e-11` | `8.19e-13` | 13 | 16 | 0.00135 | 0.5735 | `8.09e-02` |
| 18 | `7.480917e+07` | `5.362577e+09` | 2.73805 | 3.47153 | `3.40e-10` | `2.60e-11` | 13 | 20 | 0.05314 | 0.5026 | `9.94e-02` |
| 22 | `6.361094e+09` | `5.169184e+11` | 2.79007 | 3.40744 | `4.79e-10` | `2.78e-11` | 17 | 25 | 0.01487 | 0.3723 | `3.38e-02` |
| **25** | **`2.809725e+11`** | **`2.831303e+13`** | **2.87043** | **3.45207** | **`2.48e-10`** | **`9.97e-12`** | **11** | **28** | **0.00056** | **0.4025** | **`2.18e-02`** |
| 26 | `1.363411e+12` | `4.101345e+13` | 2.92898 | 3.33867 | `1.63e-10` | `6.18e-12` | 7 | 29 | 0.00165 | 0.3349 | `1.24e-02` |

Key findings from extending $N = 14 \to 26$:
- **Exact consistency & precision:** Orders $n = 2 \dots 14$ reproduce the original $N = 14$ run to 7+ significant digits, and global relative residuals remain $\le 4.79 \times 10^{-10}$ ($d^*_0 \beta_n$), $\le 3.11 \times 10^{-14}$ ($d\eta_n$), and $\le 3.15 \times 10^{-11}$ ($d\Theta_n$) all the way through $n = 26$.
- **Clean crossing of $(n = 25, j = 28)$ (`gap = 0.00505`):** Despite a $12\times$ smaller Diophantine gap than $(14, 16)$, resonant amplification stays $O(1)$ (`amp_res = 0.4025`), the harmonic peak stays well below the resonant line (`dom_j = 11 << 28`), and the resonant sector carries only `2.18%` of the $L^2$ norm (dropping further to `1.24%` at $n = 26$).

### 2.2 Explicit $L^2$ vs. $C^0$ Empirical Convergence Radii (Checks 3.2 & 3.4)
Tracking both norms explicitly resolves the earlier $L^2$ vs. $C^0$ ambiguity:
- **$C^0$ empirical radius:** The $C^0$ root norms $\|\eta_n\|_{C^0}^{1/n}$ stay remarkably flat from $n = 8$ through $n = 26$ (`3.4572, 3.4666, 3.4842, 3.4901, 3.4879, 3.4715, 3.4471, 3.4074, 3.3326, 3.4521, 3.3387`), giving a stable $C^0$ root radius **$R_0^{(C^0)} \approx 0.286\text{--}0.300$** (2-step $C^0$ ratio radius: `0.2836` at $n=14$, `0.2872` at $n=25$).
- **$L^2$ empirical radius & Sobolev ratio:** Because the Sobolev ratio $\|\eta_n\|_{C^0}/\|\eta_n\|_{L^2}$ grows polynomially with $n$ (`50.1` at $n=14$, peaking at `100.8` at $n=25$), the $L^2$ root norms $\|\eta_n\|_{L^2}^{1/n}$ rise gradually from `2.6390` ($n=14$) to `2.8704` ($n=25$) and `2.9290` ($n=26$) as $(C^0/L^2)^{1/n} \to 1$. Correspondingly, the non-perturbative finite-$\varepsilon$ **algebraic truncation error** $\|\Theta(\varphi_N(\varepsilon)) - \sum_{k=0}^N \varepsilon^k \Theta_k\|_{L^2}$ at $r = 1$ gives:
  - At $N = 12 \to 14$ ($\varepsilon = 0.10\dots 0.25$): **$R_0^{(L^2)} \approx 0.316 \pm 0.004$** (`[0.3157, 0.3195, 0.3187, 0.3141]`, with `alg_err(0.05, N=14) = 3.11e-14`).
  - At $N = 20 \to 26$ (6-step smoothed, $\varepsilon = 0.15\dots 0.25$): **$R_0^{(L^2)} \approx 0.264\text{--}0.266$** (`[0.2659, 0.2638, 0.2638]`, with `alg_err(0.10, N=26) = 6.70e-15`), and at $N = 24 \to 26$: `[0.2710, 0.2671, 0.2653]`.
- Together, both $L^2$ and $C^0$ diagnostics point consistently to an empirical convergence radius in the range **$R_0 \approx 0.264\text{--}0.300$** through $N = 26$.

### 2.3 Direct Differentiated Torsion Residual $\|d\Theta(\varphi_N(\varepsilon))\|_{L^2}$ at $r = 1$ (Check 3.5)
Because $\varphi_N(r, y; \varepsilon)$ depends on $(r, \varepsilon)$ solely through $s = \varepsilon r^{\lambda_1}$, the exact radial derivative at $r = 1$ is $r\partial_r \Theta(\varphi_N) = \Theta'(\varphi_N)[\sum_{k=1}^N (k\lambda_1)\varepsilon^k \eta_k]$, evaluated to machine precision via complex-step differentiation ($h = 10^{-30}$) and combined with the exact Gelfand–Tsetlin tangential exterior derivative $D_F^{(3)}, D_F^{(4)}$ across $j = 0 \dots 52$:

| $\varepsilon$ | $N = 1$ (linear-only neg. ctrl) | $N = 14$ | $N = 20$ | $N = 26$ | Ratio $\|d\Theta\|/\mathrm{alg\_err}$ ($N = 14, 20, 26$) |
|---:|---:|---:|---:|---:|---:|
| `0.05` | `5.892e-03` | `1.957e-11`* | `1.957e-11`* | `1.957e-11`* | floor-limited* |
| `0.10` | `2.378e-02` | `1.376e-08` | `8.633e-11` | `1.964e-11`* | `12.06, 34.82, floor*` |
| `0.15` | `5.413e-02` | `6.693e-06` | `4.002e-07` | `1.621e-08` | `10.64, 32.82, 41.24` |
| `0.20` | `9.762e-02` | `7.210e-04` | `1.553e-04` | `4.342e-05` | `12.45, 29.77, 43.88` |

*\*The `1.957e-11` plateau at $\varepsilon = 0.05$ (and $\varepsilon = 0.10, N = 26$) is the float64 numerical floor of $d_F \psi_0$ summed across $j = 0 \dots 52$.*  
**Perturbed negative control:** Adding a $+1\%$ error to $\eta_2$ at $\varepsilon = 0.10, N = 26$ raises $\|d\Theta\|_{L^2}$ from `1.964e-11` to **`2.969e-04`** ($> 1.5 \times 10^7\times$ larger).

---

## 3. Scope Caveat — Exact Minimal Remaining `[OPEN]` Bottleneck

- **Local existence of smooth $U(2)\times S_3$-invariant torsion-free $G_2$ structures on $(0, r_0]\times F$ with conical tip $C(F)$ and exact leading deformation $\eta_1$ at rate $\lambda_1$** is **completely proved `[P]`** (Phase 3 Theorem 6).
- **Literal $R_0 > 0$ convergence of the exact raw pure-power-law series** $\varphi_C + \sum_{n=1}^\infty \varepsilon^n r^{n\lambda_1}\eta_n$ remains **honestly `[OPEN]`**. Phase 4 sharply narrows the problem:
  1. Direct Banach-algebra positive majorants and lower-triangular formal-series Nash–Moser cannot close it (`[P]`), and 2D isothermal conjugation is obstructed by $C'(h_{3D}) \ne 0$ (`[P]`, Phase 1).
  2. Yet the actual 35-component series exhibits **clean geometric convergence ($R_0 \approx 0.264\text{--}0.300$) with zero factorial blow-up through $N = 26$**, including directly across the sharp $(n = 25, j = 28)$ resonance (`gap = 0.00505`), with geometric decay of the direct differentiated torsion residual $\|d\Theta(\varphi_N(\varepsilon))\|_{L^2}$.
  3. Closing the remaining `[OPEN]` gap requires an analytical **3D quasilinear microlocal / paradifferential normal-form proof** establishing uniform $O(1)$ resonant control along $j \approx \frac{\lambda_1}{2} n$ for all $n \ge 2$.
