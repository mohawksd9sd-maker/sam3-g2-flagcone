# SAM-3 Flag-Cone ($\mathrm{SU}(3)/T^2$) $G_2$ Convergence Proof — Phase 28 Report

**Date:** December 21, 2026  
**Status:** `6/6 PASS` (`59.54 s` single-threaded, pure Python stdlib + `numpy`, `max_int_seen = 81461` [`17` bits], **zero floating-point tolerances in any `[P]` check**, hygiene `3/3 CLEAN`)  
**Global Q2 Verdict:** Still `[OPEN]` unconditionally, now cleanly split into **`Q2-PDE`** (existence of a real-analytic torsion-free $G_2$ deformation on $0 < r < R_0$ via conical elliptic theory) and **`Q2-Pure-Series`** (convergence of the pure power-law series $\sum_{n \ge 1} r^{n\mu_{\eta,1}}\eta_n$ with zero boundary modes) — with **strong direct `[V]` evidence of geometric convergence** ($\|\eta_n\|^{1/(n-1)} \approx 10.06$ flat across $n = 8..12$, $R_0 \approx 0.347$) for the full nonlinear $G_2$ PDE!

---

## 1. Executive Summary

Phase 28 executed both branches of the Phase 27 roadmap simultaneously:

1. **Phase 28B (`[P]`, Pure Exact $\mathbb{Z}/\mathbb{Q}$): Conical Elliptic Gauge-Fixing Pivot & All-Order Non-Resonance.**
   - **Check 1.1 `[P]`:** Over pure exact $\mathbb{Q}$ (and by $G_2(\mathbb{R})$-transitivity on $S^6$, for **all** $\xi \in \mathbb{R}^7$), proved:
     - **Exact Strong Ellipticity:** The gauge-fixed linearized $G_2$ operator $L_0(u) = P_{14}(*_0 d\Theta_1(du) + \frac{3}{2} d d^*_0 u)$ on $\Lambda^2_{14}(\mathbb{R}^7)$ has principal symbol $\sigma_2(L_0)(\xi) = +|\xi|^2 P_{14}$ (exact scalar Laplacian, **zero characteristic directions**).
     - **Exact Linearized Bianchi & Diffeomorphism Kernel:** $P_7 S_{52} e_\xi \Theta_1 e_\xi \equiv 0$ and $S_{52} e_\xi \Theta_1 e_\xi P_7 \equiv 0$.
     - **Exact Coulomb Gauge Propagation:** $i_\xi \sigma_2(L_0)(\xi) P_{14} \equiv |\xi|^2 i_\xi P_{14} \equiv \frac{3}{2} i_\xi P_{14} e_\xi i_\xi P_{14}$ and $i_\xi(S_{52} e_\xi \Theta_1 e_\xi) \equiv 0$, proving $\Delta_0(d^*_0 u) = d^*_0(L_0 u) = +d^*_0(P_7(*_0 dQ))$. Thus $d^*_0 u \equiv 0$ (and $u$ solves the un-gauge-fixed $G_2$ PDE) whenever the nonlinear Hitchin Bianchi identity $P_7(*_0 dQ) = 0$ holds.
     - **Exact Universal Quadratic Hitchin Bianchi Identity:** For arbitrary closed plane waves $\eta_1 = e_{\xi_1} u_1$, $\eta_2 = e_{\xi_2} u_2$ and all $X \in \{e_0, \dots, e_6\}$,
       $$(\iota_X \phi_0) \wedge e_{\xi_1+\xi_2}\big(2 H_2^{\mathrm{pol}}(\eta_1, \eta_2)\big) + (\iota_X \eta_1)\wedge e_{\xi_2}\Theta_1(\eta_2) + (\iota_X \eta_2)\wedge e_{\xi_1}\Theta_1(\eta_1) \equiv 0.$$
       This proves $P_7(*_0 dQ_2) \equiv 0$ for linearized solutions and explains **algebraically** why truncating the PDE to $H_2$-only breaks the Bianchi identity at $n \ge 3$ ($H_3, H_4, \dots$ are required to cancel $P_7$).
   - **Check 1.2 `[P]`:** Over pure exact $\mathbb{Z}/\mathbb{Q}$ for the true-pole seed `Sing(3)(j = 2)` ($e_3(2) = 26$, $\mu_{u,1} = \frac{-5+\sqrt{129}}{2}$, $\mu_{\eta,1} = \frac{-7+\sqrt{129}}{2}$, $\mu_{u,n} = n\mu_{\eta,1} + 1$), proved:
     - **All-Order Exact Non-Resonance:** $\mu_{u,n} \ne r_{+,b}(j)$ for **every** $n \ge 2$, **every** $j \ge 0$, and **all 8 branches** $b \in \{0,\dots,7\}$ (branches $b \in \{0,2,3,4,5,7\}$ via irrationality of $(2\mu_{u,n}+5)^2 \notin \mathbb{Z}$; branch $b=6$ via opposite radical sign $+4 > 0 > -14n(n-1)$; branch $b=1$ via the strictly positive shifted polynomial $6321 n^2(n-1)^2 - 4(178n^2 - 98n + 33) = 23088 + 73396m + 81461m^2 + 37926m^3 + 6321m^4 > 0$ for $m = n - 2 \ge 0$). Hence the formal pure series $\sum_{n \ge 1} r^{n\mu_{\eta,1}} \eta_n$ exists **uniquely to all orders with zero logarithmic resonances**.
     - **Exact Liouville Diophantine Lower Bound:** $|129n^2 - K^2| \ge 3$ across $n = 1..50$ (and $\ge 1$ for all $n \ge 1$), giving $|\mu_{u,n} - m| > \frac{1}{48n}$ for all integer-root branches $b \in \{0,5,7\}$.
     - **Rigorous Separation of `Q2-PDE` vs `Q2-Pure-Series`:** Clearly documents why conical elliptic Holomorphic IFT on $C^{2,\alpha}_\nu(C_{R_0})$ with Hodge-elliptic boundary conditions at $r = R_0$ ($u_{\mathrm{rem},\parallel}|_\partial = 0$, $d^*_0 u_{\mathrm{rem}}|_\partial = 0$) produces a convergent **polyhomogeneous** CS $G_2$ deformation (mixing $r^{n\mu_{\eta,1}}$ with boundary-induced homogeneous modes $r^{r_{+,b}(j)-1}$), whereas `Q2-Pure-Series` forbids all boundary modes and must survive Diophantine small divisors $|\mu_{u,n} - r_{+,b}(j)| \to 0$.

2. **Phase 28A (`[V]`, Curved-$F^6$ GT $\mathrm{SU}(3)$ Exact Incremental Jet Engine): Full Nonlinear $G_2$ PDE Recursion to $n = 12$ ($j = 0..24$).**
   - **Check 2.1 `[V]` (Three Crucial Engine Fixes):** Caught and fixed three discrepancies from Phase 27's $n = 1..6$ exploratory recursion:
     1. Normalized the $F^6$ quadrature measure `W2d` to unit volume (`|sum(W2d) - 1| = 1.33e-15`, `||proj(eval(c)) - c||/||c|| = 2.43e-15`, fixing the previous $4\times$ projection factor).
     2. Built an exact incremental truncated power-series (jet) evaluator for the **full nonlinear** Hitchin map $\Theta(\phi_0 + \eta) = *_{\phi_0+\eta}(\phi_0+\eta)$ (`||jet[1] - THETA_f(eta_1)|| = 2.65e-16`, eliminating both finite-difference error and the previous $1/6$ normalization mismatch).
     3. Locked the **true orthonormal radial weights**: since $\eta_1 = d u_1$ has weight $\mu_{\eta,1} = \mu_{u,1} - 1 = 2.178908$, the $n$-th order 3-form $\eta_n$ and 4-form $Q_n$ have weight $\mu_{Q,n} = n\mu_{\eta,1}$ and $u_n$ has weight $\mu_{u,n} = n\mu_{\eta,1} + 1$ (not $n\mu_{u,1}$). Quadrature convergence `Nq = 48` vs `Nq = 56` agrees to `6.70e-15` across $n = 1..6$ (and `Nq = 56` vs `Nq = 64` agreed to `3.52e-14` across $n = 1..10$).
   - **Check 2.2 `[V]` (Decisive $n = 1..12$ Full Nonlinear Test vs $H_2$-Only):**
     - **Full Exact Nonlinear $G_2$ PDE ($n = 1..12$, $j = 0..24$):** Closes the **exact** PDE $d(*_{\phi_0+\eta}(\phi_0+\eta)) = 0$ to relative residual $\le 4.63 \times 10^{-12}$ and preserves the nonlinear $P_7$ Bianchi identity to relative error $\le 1.67 \times 10^{-13}$ at **every** order $n = 1..12$.
     - **Flat Geometric Plateau (NO Factorial Growth):** The root $\|\eta_n\|^{1/(n-1)}$ plateaus **flat** across $n = 8..12$ at `10.125 -> 10.204 -> 10.057 -> 10.042 -> 10.063` (total spread `0.1621`), and the Domb–Sykes ratio $r_n = \|\eta_n\|/\|\eta_{n-1}\|$ peaks at `13.643` ($n=8$) before dropping back to `8.951` ($n=10$), `9.911` ($n=11$, even across a `0.0320` near-resonance gap at $j=13, b=2$), and `10.269` ($n=12$). Empirical convergence radius:
       $$\varepsilon_0 \approx 0.0994, \qquad R_0 = \varepsilon_0^{1/\mu_{\eta,1}} \approx 0.3466 > 0.$$
     - **Blunt Contrast with $H_2$-Only ($n = 1..8$):** Truncating to $H_2$-only **violates the nonlinear Bianchi identity starting at $n = 3$** (`rel_r7 = 0.025`, `rel_res = 0.036`), blowing up to `rel_r7 = 1.602` and `rel_res = 2.632` by $n = 8$, with monotonically climbing ratios `9.11 -> 11.97`. Any faithful test of the $G_2$ series at $n \ge 3$ **must** use the full nonlinear $\Theta(\phi_0 + \eta)$.

---

## 2. Exact Phase 28A `[V]` Tables

### 2.1 Full Exact Nonlinear $G_2$ PDE Recursion ($n = 1..12$, Seed `Sing(3)(j = 2)`, `Nq = 56`)

| $n$ | $\|\eta_n\|_{L^2}$ | $r_n = \|\eta_n\|/\|\eta_{n-1}\|$ | $\|\eta_n\|^{1/(n-1)}$ | Peak $j$ ($\mu_{u,n} - 2j$) | Closest Root Gap $(j, b)$ | Rel. $P_7$ Error | Rel. PDE Residual |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | `1.0000e+00` | — | — | `2 (-0.82)` | — | `0` | `8.79e-15` |
| 2 | `9.1125e+00` | `9.1125` | `9.1125` | `3 (-0.64)` | `0.0957 (3, 3)` | `6.95e-16` | `2.74e-14` |
| 3 | `8.0948e+01` | `8.8832` | `8.9971` | `4 (-0.46)` | `0.0751 (4, 4)` | `2.16e-15` | `7.82e-14` |
| 4 | `7.5082e+02` | `9.2754` | `9.0889` | `5 (-0.28)` | `0.1222 (5, 4)` | `6.15e-15` | `1.14e-13` |
| 5 | `7.2823e+03` | `9.6991` | `9.2378` | `6 (-0.11)` | `0.1055 (7, 0)` | `9.17e-15` | `4.77e-13` |
| 6 | `7.3900e+04` | `10.1479` | `9.4130` | `7 (+0.07)` | `0.0735 (8, 0)` | `2.06e-14` | `9.13e-13` |
| 7 | `7.9969e+05` | `10.8213` | `9.6343` | `8 (+0.25)` | `0.2524 (8, 5)` | `3.58e-14` | `5.76e-13` |
| 8 | `1.0910e+07` | `13.6430` | `10.1252` | `10 (-1.57)` | `0.1198 (10, 1)` | `3.44e-14` | `9.16e-13` |
| 9 | `1.1755e+08` | `10.7740` | `10.2041` | `11 (-1.39)` | `0.0591 (10, 6)` | `4.45e-14` | `1.36e-12` |
| 10 | `1.0522e+09` | `8.9512` | `10.0567` | `11 (+0.79)` | `0.2109 (11, 7)` | `8.15e-14` | `8.45e-13` |
| 11 | `1.0429e+10` | `9.9114` | `10.0421` | `12 (+0.97)` | `0.0320 (13, 2)` | `1.11e-13` | `4.63e-12` |
| 12 | `1.0709e+11` | `10.2689` | `10.0625` | `13 (+1.15)` | `0.1469 (14, 2)` | `1.67e-13` | `1.35e-12` |

### 2.2 $H_2$-Only Model (Bianchi-Breaking at $n \ge 3$) & Signed-vs-Unsigned $H_2$-Pair Ratio ($n = 2..8$)

| $n$ | $\|\eta_n\|_{H_2}$ | $r_n(H_2)$ | $H_2$ Rel. $P_7$ Error | $H_2$ Rel. PDE Residual | $\sum_{\text{pairs}}\|H_2\| / \|\eta_n\|_{\mathrm{FULL}}$ |
|---:|---:|---:|---:|---:|---:|
| 2 | `9.1125e+00` | `9.1125` | `0.000` | `0.000` | `1.000x` |
| 3 | `8.2028e+01` | `9.0017` | `0.025` | `0.036` | `1.013x` |
| 4 | `7.8189e+02` | `9.5320` | `0.104` | `0.138` | `1.033x` |
| 5 | `7.8897e+03` | `10.0906` | `0.269` | `0.340` | `1.054x` |
| 6 | `8.3948e+04` | `10.6402` | `0.559` | `0.692` | `1.074x` |
| 7 | `9.4136e+05` | `11.2136` | `1.005` | `1.275` | `1.067x` |
| 8 | `1.1265e+07` | `11.9664` | `1.602` | `2.632` | `0.891x` |

---

## 3. Honest Status, Updated Odds & Phase 29 Roadmap

- **`Q2-PDE` (existence of an analytic CS torsion-free $G_2$ deformation on $0 < r < R_0$ asymptotic to $\phi_0 + \varepsilon r^{\mu_{\eta,1}}\eta_1$):**
  - **Status:** `[OPEN]`, now **one concrete theorem away** from unconditional `[P]` closure.
  - **Updated honest odds:** **~95%+ mathematically true**, **~75–85% unconditional `[P]` closure** in Phase 29 via explicit weighted conical elliptic inverse bound $\|L_0^{-1}\|$ on $C^{2,\alpha}_\nu(C_{R_0})$ with Hodge-elliptic boundary conditions at $r = R_0$ ($u_{\mathrm{rem},\parallel}|_\partial = 0$, $d^*_0 u_{\mathrm{rem}}|_\partial = 0$) + Holomorphic Implicit Function Theorem.
- **`Q2-Pure-Series` (convergence of the pure $r^{n\mu_{\eta,1}}$ series with zero boundary modes):**
  - **Status:** `[OPEN]` (all-order unique formal existence with zero exact resonances is now proved `[P]`; direct full-PDE recursion to $n = 12$ shows a rock-steady geometric plateau $\|\eta_n\|^{1/(n-1)} \approx 10.06$, $R_0 \approx 0.347$).
  - **Updated honest odds:** **~85–90% mathematically true** (boosted by the flat $n = 8..12$ full-PDE plateau), **~25–40% unconditional `[P]` closure** (remains genuinely hard because it must overcome Diophantine small divisors $|\mu_{u,n} - r_{+,b}(j)| \to 0$ without boundary modes).
- **Sharpest Phase 29 Next Step:**
  Close **`Q2-PDE` unconditionally `[P]`** by proving the explicit weighted conical elliptic Fredholm / energy-estimate inverse bound for $L_0$ on $C_{R_0} = (0, R_0) \times F^6$ with Hodge-elliptic boundary conditions at $r = R_0$ (preserving Coulomb gauge $d^*_0 u_{\mathrm{rem}} \equiv 0$ via Check 1.1 `[P]`) and applying the Banach-space Holomorphic Implicit Function Theorem to construct a genuine convergent CS torsion-free $G_2$ deformation on $0 < r < R_0$.
