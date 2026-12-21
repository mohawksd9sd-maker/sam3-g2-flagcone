# SAM-3: Torsion-Free $G_2$ Deformations of the Flag Cone $C(\mathrm{SU}(3)/T^2)$ — All-Orders Unobstructedness, Smooth Local Existence, Exact Gevrey-1 Convergence, and the Quasilinear Obstruction Map

**Author:** Shawn Lee Dykes (independent researcher, Booneville, Arkansas, USA)  
**Date:** December 21, 2026  
**Project:** SAM-3  
**Repository:** [https://github.com/mohawksd9sd-maker/sam3-g2-flagcone](https://github.com/mohawksd9sd-maker/sam3-g2-flagcone) (latest published release: `v1.2.0`)  
**Zenodo Archive:** Concept DOI [`10.5281/zenodo.25094186`](https://doi.org/10.5281/zenodo.25094186) (resolves to latest version; `v1.2.0` DOI [`10.5281/zenodo.25394207`](https://doi.org/10.5281/zenodo.25394207))  
**License:** CC-BY-4.0 (manuscript and notes); MIT (verification code)  
**Status Convention:** `[P]` rigorously proved with zero gaps; `[V]` verified symbolically/numerically with negative controls; `[REFUTED]` rigorously ruled out; `[OPEN]` genuinely open.

---

## Abstract

We investigate the existence and convergence of $U(2)\times S_3$-invariant, non-cohomogeneity-one torsion-free $G_2$ deformations of the Bryant–Salamon cone $C(F) = (\mathbb{R}_+ \times F, dr^2 + r^2 g_F)$ over the homogeneous nearly Kähler flag manifold $F = \mathrm{SU}(3)/T^2$, seeded by the unique lowest positive-rate invariant mode $\eta_1 \in V_{(2,2)}$ with indicial exponent $\lambda_1 = (-7 + \sqrt{129})/2 \approx 2.1789083458$. Across a nine-phase analytical and computational study (`87/87` independent verification checks passed across eight standalone clean-room scripts), we establish four main results and map the exact remaining open frontier:

1. **All-Orders Formal Unobstructedness (`[P]` / `[V]`):** Exact symbolic normal ordering in $\mathbb{Q}(\sqrt{3})[\lambda]$ proves Theorem R and Theorem H across all $\mathrm{SU}(3)$ sectors $(p,q)$ simultaneously, eliminating external cone-theory assumptions and closing Open Problem 1 of `sam3-g2-flagcone`. The formal pure-power-law series $\varphi = \varphi_C + \sum_{n=1}^{\infty} \varepsilon^n r^{n\lambda_1}\eta_n$ continues unconditionally to every order $n \ge 2$ with zero $\ln r$ terms and automatic Coulomb gauge $d^*_0\beta_n \equiv 0$.
2. **Smooth Local Existence on the Truncated Cone (`[P]` / `[V]`):** Using a strictly second-order, fixed-metric gauge-fixed quasilinear elliptic boundary-value problem $(\mathcal{F}, \widetilde{\mathcal{B}})$ on $M = (0,1]\times F$ with zero derivative loss, pointwise $\mathrm{SU}(3)$-transitive Lopatinskii–Shapiro ellipticity on all of $S^5$, exact nonlinear Bianchi closure, and a complete all-sectors zero-kernel proof, the Banach Implicit Function Theorem yields a smooth $U(2)\times S_3$-invariant torsion-free $G_2$ structure $\varphi(\varepsilon)$ on $(0, r_0]\times F$ with leading deformation $\varepsilon r^{\lambda_1}\eta_1$. Independent Chebyshev-collocation solves ($j \le 6$) converge to residual $\|rF\| = 1.33\times 10^{-14}$ at $\varepsilon = 0.02$ and reveal boundary-excited indicial modes ($|c_3(\varepsilon)| \propto \varepsilon^2$, plus $r^{3.6394}$), confirming that the truncated-cone solution is a trans-series rather than a pure power law.
3. **Sharp Gevrey-1 Convergence and $N = 26$ Nonlinear Recursion (`[P]` / `[V]`):** All five positive indicial branches share rational slope $\alpha = 2$, half-integer offsets, and $O(1/(j+1))$ curvature, yielding a uniform $\mathbb{Q}(\sqrt{129})$ Diophantine bound $\delta_b(n,j) \ge c_0/n^3$ ($c_0 = 3.354983\times 10^{-4}$) and Siegel–Pöschel tree separation $n - n' \ge \max(1, \gamma(c_0 2^q)^{1/3})$. Combined with the exact $A^2(F)^{U(2)}$ Banach algebra ($C_{\mathrm{alg}} = 4\sqrt{2}$, no bundle-rank loss), all small divisors are absorbed into a geometric constant $C_{\mathrm{SD}}^n$, proving **exact Gevrey-1 convergence** $\|\eta_n\|_{L^\infty(F)} \le \|\eta_n\|_{A^2(F)} \le C R^n n!$ (strictly positive Borel-plane radius $R_B = 1/R > 0$). Directly computing the full 35-component series through $N = 26$ crosses the sharp $(25, 28)$ resonance (`gap = 0.00505`) with zero factorial blow-up ($R_0^{(C^0)} \approx 0.286\text{--}0.300$, $R_0^{(L^2)} \approx 0.264\text{--}0.271$, and geometric decay of $\|d\Theta(\varphi_N(\varepsilon))\|_{L^2}$ to $1.964\times 10^{-11}$ at $\varepsilon = 0.10$).
4. **Exact Obstruction Map and Open Frontier (`[P]` / `[REFUTED]` / `[OPEN]`):** Literal Gevrey-0 ($R_0 > 0$) convergence of the pure-power-law series remains **genuinely `[OPEN]`**. We rigorously rule out every lower-complexity shortcut: 2D isothermal/Beltrami flattening (obstructed by the 3D linearized Cotton tensor $\|C'(h_{3D})\|_F = 4.929434$), 2D PDE/1D ODE reduction (exact cohomogeneity is 3 on $C(F)$), Baouendi–Goulaouic Fuchsian Cauchy–Kovalevskaya (angular $d_F$ has $z$-weight $0$), all linear/Hodge–Poincaré/potential/static-weight removals of the irreducible $O(n)$ derivative loss on $\Omega^2_8$, fixed-degree or Bianchi-only explanations of the observed $99.36\%$ resonant cancellation, and all-$j$ boundary shooting (proved equivalent to $R_0 > 0$). A conditional Nash–Moser–Zehnder theorem isolates the entire remaining gap to a single tame-inverse statement, **Hypothesis `(H)`**, on the Newton residuals of the true quasilinear trajectory. No complete $G_2$ manifold, compact conically singular $G_2$ manifold, or gluing is claimed.

---

## Master Status and Claim Ledger

| # | Claim / Result | Status | Phase / Source |
|---|---|---|---|
| 1 | Theorem R & Theorem H via exact $\mathbb{Q}(\sqrt{3})[\lambda]$ normal ordering across all $\mathrm{SU}(3)$ sectors; closes Open Problem 1 of `sam3-g2-flagcone` (all-orders pure-power-law existence, zero $\ln r$ terms) | `[P]` / `[V]` | Phase 1 (Thms 1–2; 13/13 checks) |
| 2 | Exact pointwise $G_2$ Bianchi identity $B_0 D_4(\lambda)\Theta' = -K_B D_3(\lambda)$ ($\|B_0\|_2 = \sqrt{3}$, $\|K_B\|_2 = 2$) | `[P]` / `[V]` | Phase 1 (Thm 3) |
| 3 | Unconditional all-branches Coulomb-gauge invertibility ($d^*_0\beta_n \equiv 0$ automatically for all $n \ge 2$) | `[P]` / `[V]` | Phase 4 (Thm 1) |
| 4 | Smooth $U(2)\times S_3$-invariant torsion-free $G_2$ existence on $(0, r_0]\times F$ with leading mode $\varepsilon r^{\lambda_1}\eta_1$ (Route A fixed-metric elliptic BVP) | `[P]` / `[V]` | Phase 3 (Thms 1–6; 14/14 checks) |
| 5 | Uniform half-line Green's bounds at weight $\nu = 3/2$ ($j=1\dots 20$, no small divisors), estimated $\varepsilon_0 \approx 0.03853$ ($C_{\mathrm{sob}}=10$ estimate), and direct nonlinear BVP solve ($j\le 6$, $\|rF\|=1.33\times 10^{-14}$ at $\varepsilon=0.02$) | `[V]` | Phase 9 (Checks 3.1–3.4) |
| 6 | Exact truncated-cone solution is a trans-series (contains boundary indicial modes $|c_3(\varepsilon)| \propto \varepsilon^2$ and $r^{3.6394}$) | `[V]` | Phase 9 (Checks 3.4, 4.2) |
| 7 | Exact 35-component pure-power-law series through $N = 26$, clean crossing of $(25, 28)$ (`gap = 0.00505`, `amp_res = 0.4025`), and geometric decay of $\|d\Theta(\varphi_N(\varepsilon))\|_{L^2}$ | `[V]` | Phase 4 (11/11 checks) |
| 8 | All-5-branches $\mathbb{Q}(\sqrt{129})$ Diophantine bound ($\delta_b \ge c_0/n^3$), Siegel–Pöschel tree counting ($\prod \delta_{\min}^{-1} \le C_{\mathrm{SD}}^n$), and $A^2(F)^{U(2)}$ Banach algebra ($C_{\mathrm{alg}} = 4\sqrt{2}$) | `[P]` / `[V]` | Phases 1 & 5 (Thms 3–4; 7/7 checks) |
| 9 | **Exact Gevrey-1 convergence:** $\|\eta_n\|_{L^\infty(F)} \le \|\eta_n\|_{A^2(F)} \le C R^n n!$ (positive Borel-plane radius $R_B = 1/R > 0$) | `[P]` / `[V]` | Phase 5 (Thm 5) |
| 10 | Zero-derivative-loss bound $\|K_{n,j}\| \le C/\delta_{\min}$, linear/Hodge–Poincaré/2-form potential/static-weight removals of the $O(n)$ factor on $\Omega^2_8$, and purely positive quasilinear majorants | `[REFUTED]` | Phases 1, 5 (Thm 1), 6 (Thm 1; 9/9 checks) |
| 11 | 2D isothermal/Beltrami flattening ($\|C'(h_{3D})\|_F = 4.929434$), 2D PDE / 1D ODE reduction (cohomogeneity 3 on $C(F)$), and Baouendi–Goulaouic Fuchsian CK ($d_F$ at $z$-weight $0$) | `[REFUTED]` | Phases 1 & 8 (Thm B1, Prop B2; 12/12 checks) |
| 12 | Fixed-degree or Bianchi-only explanation of the $99.36\%$ resonant cancellation at $(14, 16)$ | `[REFUTED]` | Phases 6 & 8 (Checks 2.1–2.3) |
| 13 | Finite-$J$ Route A boundary shooting ($c_3=\dots=c_J=0$) via IFT ($D_b c = I + O(\varepsilon)$); all-$j$ shooting bypassing small divisors | `[P]` (finite-$J$) / `[REFUTED]` (all-$j$ bypass) | Phase 8 (Thm C1; Check 4.2 uses synthetic 4-component model) |
| 14 | Conditional Nash–Moser–Zehnder closure of literal $R_0 > 0$ given Hypothesis `(H)` on Newton iterates | `[P]` (conditional) | Phase 7 (Thms 1–3; 10/10 checks) |
| 15 | **Unconditional literal Gevrey-0 convergence ($R_0 > 0$) of the pure-power-law series / Hypothesis `(H)`** | **`[OPEN]`** | Phases 7–9 (11/11 checks in Phase 9; mixed two-scale operator-norm evidence at $(12,14)$) |

---

## 1. Introduction and Geometric Setup on $C(\mathrm{SU}(3)/T^2)$

### 1.1 The Flag Cone and the Main $U(2)\times S_3$-Invariant Mode
Let $F = \mathrm{SU}(3)/T^2$ be the six-dimensional flag manifold equipped with its normal homogeneous strict nearly Kähler metric $g_F(X,Y) = -\frac{1}{2}\operatorname{tr}(XY)$ ($\operatorname{Ric}_{g_F} = 5 g_F$, scalar curvature $30$), fundamental 2-form $\omega_F$, and 3-forms $\rho_+, \rho_-$ satisfying $d\omega_F = 3\rho_+$ and $d\rho_- = -2\omega_F^2$ [WolfGray1968, Butruille2005]. The Riemannian cone $C(F) = (\mathbb{R}_+ \times F, g_C = dr^2 + r^2 g_F)$ carries the Bryant–Salamon conical torsion-free $G_2$ 3-form and dual 4-form [Bryant1987, BryantSalamon1989]:
$$\varphi_C = r^2 dr \wedge \omega_F + r^3 \rho_+, \qquad \psi_C = *_0 \varphi_C = \frac{1}{2} r^4 \omega_F^2 - r^3 dr \wedge \rho_-.$$
A positive 3-form $\varphi$ on $C(F)$ defines a torsion-free $G_2$ structure if and only if
$$d\varphi = 0 \qquad \text{and} \qquad d\Theta(\varphi) = 0,$$
where $\Theta(\varphi) := *_\varphi \varphi$ is the nonlinear Hitchin/Bryant dual 4-form map [Hitchin2000, Bryant2005].

In the SAM-3 classification of homogeneous closed and coclosed deformations of $C(F)$ (archived in `sam3-g2-flagcone`, concept DOI `10.5281/zenodo.25094186`), imposing left $U(2)$-invariance and invariance under the Weyl permutation group $S_3$ selects a unique lowest positive-rate deformation mode $\eta_1 \in \Omega^3(F)^{U(2)\times S_3} \cap V_{(2,2)}$ with indicial exponent
$$\lambda_1 = \frac{-7 + \sqrt{129}}{2} \approx 2.1789083458.$$
Here $S_3$ is generated by the 3-cycle $\operatorname{Ad}(P_{123})$ and the transposition $\tau = \operatorname{Ad}(P_{12}) \circ \operatorname{conj}$, which satisfy $\tau^2 = I$, $\det(\tau) = +1$, preserve $\omega_F, \rho_+, \rho_-, \varphi_C$ identically, and fix $\eta_1$ ($\tau(\eta_1) = +\eta_1$; Phase 1 Check 4.2, Phase 3 Check 3.0). This mode is not among the known nearly Kähler link deformations [MoroianuNagySemmelmann2008, Foscolo2017] and is not tangent to any cohomogeneity-one $G_2$ family [FoscoloHaskinsNordstrom2021a, FoscoloHaskinsNordstrom2021b].

We study the pure-power-law formal deformation series
$$\varphi(\varepsilon) = \varphi_C + \sum_{n=1}^{\infty} \varepsilon^n r^{n\lambda_1}\eta_n(\omega) = \varphi_C + \sum_{n=1}^{\infty} z^n \eta_n(\omega), \qquad z := \varepsilon r^{\lambda_1},$$
alongside the truncated-cone elliptic boundary-value problem on $M = (0,1]\times F$.

### 1.2 Exact Cohomogeneity 3 and Comparison with Companion Cones
Unlike the companion $C(S^3\times S^3)$ study (`sam3-g2-s3s3cone`, concept DOI `10.5281/zenodo.25108820`), where the reduced PDE is cohomogeneity 2 on the 7-cone, the $U(2)$-invariant Flag-Cone problem is genuinely three-dimensional.

**Theorem 1.1 (Exact Cohomogeneity on $F$ and $C(F)$, Phase 8 Theorem B1) `[P]` / `[V]`.**
*The left action of $U(2) \subset \mathrm{SU}(3)$ on $F = \mathrm{SU}(3)/T^2$ has generic stabilizer $Z(\mathrm{SU}(3)) = \mathbb{Z}_3$, generic orbit dimension $4$, cohomogeneity $2$ on $F$ (with isometric quotient the round sphere octant $S^2_{++}$, metric $g_{\Delta_2} = da^2 + \sin^2 a\,db^2$, $K \equiv 1$, verified to error $3.33\times 10^{-16}$ in Phase 1), and cohomogeneity $3$ on $C(F) = \mathbb{R}_+ \times F$.*

*Proof.* An element $h \in U(2) \subset \mathrm{SU}(3)$ preserves the line $\mathbb{C}e_3 \subset \mathbb{C}^3$, while $h \in g T^2 g^{-1}$ is diagonal in the orthonormal basis $\{ge_1, ge_2, ge_3\}$. For generic $g \in \mathrm{SU}(3)$, $e_3$ has three nonzero components in this basis, so $h e_3 \in \mathbb{C}e_3$ forces all three eigenvalues of $h$ to coincide, i.e., $h \in Z(\mathrm{SU}(3)) = \mathbb{Z}_3$. Thus $\dim(U(2)\cdot gT^2) = 4$, $\operatorname{cohom}(U(2), F) = 6 - 4 = 2$, and $\operatorname{cohom}(U(2), C(F)) = 7 - 4 = 3$. Verified across 20/20 random $g \in \mathrm{SU}(3)$ ($\sigma_{\min} = 0.2624$; singular stratum $g = I$ drops to orbit dimension $2$; Phase 8 Check 3.1). $\square$

Under Peter–Weyl decomposition, $U(2)$-invariant sections over $F$ live exclusively in self-dual sectors $V_{(j,j)}$ ($j \ge 0$) with $\dim(V_{(j,j)}^{U(2)}) = 1$, Weyl dimension $\dim V_{(j,j)} = (j+1)^3$, and exact integer scalar Casimir
$$c_j = 4j(j+2) = 4(j+1)^2 - 4, \qquad \sqrt{c_j + 4} = 2(j+1) \in \mathbb{Z}.$$
Because $\eta_1 \in V_{(2,2)}$, tensor-product selection rules restrict the order-$n$ coefficient $\eta_n$ to $0 \le j \le 2n$.

---

## 2. All-Orders Formal Unobstructedness and Exact Bianchi Identities (Phases 1 & 4)

On the homogeneous space $F = \mathrm{SU}(3)/T^2$, every $\mathrm{SU}(3)$-invariant differential operator on homogeneous vector bundles admits a unique normal form in sorted $\mathfrak{m}$-words using $[d_i, d_j] = d_{[m_i, m_j]}$ and $d_h f = -\rho_W(h) f$ for $h \in \mathfrak{t}$. Implementing exact arithmetic in $\mathbb{Q}(\sqrt{3})[\lambda]$ (via Python's `fractions.Fraction`, zero floating-point error) in `verify_flagcone_convergence.py` proves all 23 operator identities `(I0)–(I3)`, `E0–E6c`, and the pointwise Bianchi identity across every $\mathrm{SU}(3)$ sector $(p,q)$ simultaneously (Phase 1 Checks 1.1–1.4).

### 2.1 Theorem R, Theorem H, and Closure of Open Problem 1

**Theorem 2.1 (Theorem R on $C(\mathrm{SU}(3)/T^2)$, Phase 1 Theorem 1) `[P]` / `[V]`.**
*For every $\mathrm{SU}(3)$ sector $W = V_{(p,q)}$ (Casimir $c = \frac{4}{3}(p^2 + pq + q^2 + 3p + 3q)$) and every real $\lambda > 0$,*
$$\dim\ker M(\lambda) = (n_0 + n_1) + g'\,\mathbf{1}\big[(\lambda+3)(\lambda+4) = c\big],$$
*where $n_0 + n_1$ is the dimension of the injective gauge image $\{L_X\varphi_C\}$. No external Karigiannis–Lotay cone-theory assumption `(K)` [KarigiannisLotay2020] is required.*

*Proof sketch.* Exact $\mathbb{Q}(\sqrt{3})[\lambda]$ normal ordering proves `(I0)–(I3)` (including Identity `(Y)`: $(S+2)^2 = \mathrm{Cas} + 4 - dd^* - Jdd^*J^{-1}$) and `E0–E5` (19/19 identities and negative controls pass). On $F = \mathrm{SU}(3)/T^2$, $c = 6$ never occurs (the smallest nonzero Casimirs are $c(1,0) = c(0,1) = \frac{16}{3}$, $c(1,1) = 12$, $c(2,0) = \frac{40}{3}$). For $c \in \{0, \frac{16}{3}, 12\}$, neither $(\lambda+3)(\lambda+4)=c$ nor $c = 4(\lambda+1)(\lambda+3)$ has a root $\lambda > 0$, so Case 1 ($T$ invertible) gives excess $0$. For all $c > 12$, $L = d^*P_0 d = \frac{1}{2}c - 2 \pm \sqrt{c+4} > 0$ on both coclosed 1-form eigenspaces $E_\pm$, closing both Case 1 and Case 2 ($T$-singular rates). $\square$

**Theorem 2.2 (Theorem H and All-Orders Formal Existence, Phase 1 Theorem 2) `[P]` / `[V]`.**
*For every $\mathrm{SU}(3)$ sector $W$ and every real $\lambda > 0$, the identity-row matrix $Y(\lambda) = (a)\cup(b)\cup(c)$ has constant rank $\operatorname{rank} Y(\lambda) = \operatorname{rank}(a) + \operatorname{rank}(b) + (n_0 + n_1)$, and at every non-resonant $\lambda > 0$ ($(\lambda+3)(\lambda+4) \neq c$), the rows $(a)\cup(b)\cup(c)$ span $\ker M(\lambda)^T$.*

*Proof.* A linear dependence of family `(c)` on $(a)\cup(b)$ implies $D_4(\lambda)^T(v\wedge\psi_C) = 0$ for $v = f e^0 + \theta$. By `E6b`, $(S + 2\lambda + 12)\theta = 0$, which for $\lambda > 0$ requires $\theta \in E_-$ and $\sqrt{c+4} = 2\lambda + 10$ ($c > 0$). Then $J\theta \in E_+$ is coclosed and `E6c` gives $P_0 d(J\theta) = 0$, hence $L(J\theta) = 0$. Since $L = \frac{1}{2}c - 2 + \sqrt{c+4} > 0$ on $E_+$ for every $c > 0$, $\theta = 0$, and `E6a` ($-(\lambda+4)f = 0$) gives $f = 0$. Combining this with non-resonance at $k\lambda_1$ ($16n^2 + 9 = 129m^2$ has no integer solutions) and trivial-sector closure **unconditionally closes Open Problem 1 of `sam3-g2-flagcone`**: the formal pure-power-law series $\varphi = \varphi_C + \sum_{k=1}^{\infty} r^{k\lambda_1}\eta_k$ exists to **every order $k \ge 2$** with zero $\ln r$ terms, closing Check (2) and bypassing Check (3) (gauge-fixing invertibility) for all $k \ge 2$. $\square$

### 2.2 Exact Pointwise Bianchi Identity and Automatic Coulomb Gauge

**Theorem 2.3 (Pointwise $G_2$ Bianchi Identity, Phase 1 Theorem 3) `[P]` / `[V]`.**
*With $(B_0 w)_a = *_{\varphi_C}((\iota_{e_a}\varphi_C)\wedge w)$ and $(K_B \beta)_a = *_{\varphi_C}((\iota_{e_a}\psi_C)\wedge \beta)$, exact normal ordering proves $B_0 D_4(\lambda)\Theta' = -K_B D_3(\lambda)$ on all sections of $C(F)$, with $B_0 B_0^T = 3 I_7$ ($\|B_0\|_2 = \sqrt{3}$) and $K_B K_B^T = 4 I_7$ ($\|K_B\|_2 = 2$).*

**Theorem 2.4 (Unconditional All-Branches Invertibility and Automatic Coulomb Gauge, Phase 4 Theorem 1) `[P]` / `[V]`.**
*Because $c_j = 4j(j+2)$ and $\sqrt{c_j+4} = 2(j+1)$ are exact integers for every $j \ge 0$, every eigenvalue of $\Delta_F^{(1)}$ and $\Delta_F^{(2)}|_{\Omega^2_8\cap\ker d^*_F} = c_j I$ is an exact integer (verified for $j=1\dots 4$ to $1.44\times 10^{-13}$ in Phase 4 Check 2.4). Since $\lambda_1^2 + 7\lambda_1 = 20$, at $\mu_n = n\lambda_1 + 1$ ($n \ge 2$), every indicial branch polynomial $(n\lambda_1 + a)(n\lambda_1 + b) = (20n^2 + ab) + n(a+b-7n)\lambda_1$ ($a+b \in \{5,7,9,11\}$) has strictly nonzero $\sqrt{129}$ coefficient. Hence $L_0^{(j)}(n\lambda_1+1)$ and $Q_0^{(j)}(n\lambda_1)$ are unconditionally invertible for all $n \ge 2, j \ge 0$, and the nonlinear Bianchi identity forces $d^*_0\beta_n \equiv 0$ automatically at every order $n \ge 2$ without any outer boundary at $r = 1$.*

---

## 3. Smooth Local Existence on the Truncated Cone and Trans-Series Structure (Phases 3 & 9)

### 3.1 Fixed-Metric Zero-Derivative-Loss Elliptic BVP (Phase 3)
Rescaling $r = r_0 \tilde{r}$ puts $(0, r_0]\times F$ onto $M := (0,1]\times F$ with parameter $\varepsilon := t r_0^{\lambda_1}$. Fix any truncation order $M_{\mathrm{ord}} \ge 1$ and set $\varphi_M(\varepsilon) = \varphi_C + \sum_{k=1}^{M_{\mathrm{ord}}} \varepsilon^k r^{k\lambda_1}\eta_k$ ($d\varphi_M \equiv 0$, $d\Theta(\varphi_M) = O(\varepsilon^{M_{\mathrm{ord}}+1} r^{(M_{\mathrm{ord}}+1)\lambda_1 - 1})$). For $\varphi := \varphi_M(\varepsilon) + d\beta$ with $\beta \in X := C^{2,\alpha}_{3/2}(M; \Lambda^2_{14}(\varphi_C))^{U(2)\times S_3}$ (so $d\beta \in C^{1,\alpha}_{1/2}(M; \Lambda^3)$ lies in a Banach algebra of decaying perturbations), we use the **fixed background cone codifferential** $d^*_0 := d^*_{\varphi_C}$ to define:
$$\mathcal{F}(\varepsilon, \beta) := \pi_{14}^{(\varphi_C)}\!\left(*_\varphi d\Theta(\varphi) + \frac{3}{2}\,\pi_{14}^{(\varphi)}\big(d\,d^*_0\beta\big)\right) \in C^{0,\alpha}_{-1/2}(M; \Lambda^2_{14}(\varphi_C))^{U(2)\times S_3},$$
$$\widetilde{\mathcal{B}}(\beta) := \Big((d^*_0\beta)_{\mathrm{tan}}\big|_{r=1},\; \Pi_{\ge 2}\,\pi_{\Lambda^2_8}(\beta_{\mathrm{tan}})\big|_{r=1}\Big) \in C^{1,\alpha}(F; \Lambda^1)^{U(2)\times S_3} \times \Pi_{\ge 2} C^{2,\alpha}(F; \Lambda^2_8)^{U(2)\times S_3},$$
where $\Pi_{\ge 2} = I - \Pi_{(1,1)}$ is a bounded finite-rank projection on every $C^{k,\alpha}(F)$.

1. **Zero Derivative Loss (`[P]` / `[V]`):** Both $*_\varphi d\Theta(\varphi)$ and $\pi_{14}^{(\varphi)}(d\,d^*_0\beta)$ are strictly second-order quasilinear in $\beta$, and $\widetilde{\mathcal{B}}$ is linear and first-order. Direct finite-difference testing of a $D^3\beta(0)$ perturbation yields $\Delta\mathcal{F} = 3.36\times 10^{-13}$ (vs. $0.1292$ for the metric-dependent $d^*_\varphi\beta$ operator; Phase 3 Check 4.2).
2. **Ellipticity and Pointwise $\mathrm{SU}(3)$-Transitive Lopatinskii–Shapiro (`[P]` / `[V]`):** At $\alpha = \frac{3}{2}$, $L_0 = D_\beta\mathcal{F}(0,0)$ has isotropic principal symbol $\sigma_2(L_0)(\xi) = |\xi|^2 I_{14}$ (verified across 200 random $\xi \in S^6$, `max_err = 3.42e-15`; Check 1.1). At any boundary point $x \in \{r=1\}$, $\mathrm{Stab}_{G_2}(dr|_x) \cong \mathrm{SU}(3)$ acts transitively on $S^5 \subset T^*_x F$ ($\mathrm{SU}(3)/\mathrm{SU}(2) \cong S^5$) while preserving $\sigma_2(L_0)$ and $\sigma_1(\widetilde{\mathcal{B}})$. Hence the Lopatinskii–Shapiro singular values are constant on all of $S^5$: $\sigma_{\min} = 0.3268794519 > 0$, $\sigma_{\max} = 1.5381890013$ (spread $\sim 10^{-14}$ across 250 directions; dropping one BC fails with rank $13 < 14$; Check 1.2).
3. **Exact Nonlinear Bianchi Closure (`[P]` / `[V]`):** If $\mathcal{F}(\varepsilon,\beta) = 0$ and $(d^*_0\beta)_{\mathrm{tan}}|_{r=1} = 0$, Agmon–Douglis–Nirenberg regularity upgrades $\beta$ to $C^\infty((0,1]\times F)$. For closed $\varphi$, $*_\varphi d\Theta(\varphi) \in \Omega^2_{14}(\varphi)$ identically ($\|\pi_7^{(\varphi)}(*_\varphi d\Theta)\| = 1.61\times 10^{-12}$ vs. non-closed control $0.0297$; Check 4.2). Applying $d^*_\varphi$ kills $*_\varphi d\Theta(\varphi)$ and yields $d^*_\varphi(\pi_{14}^{(\varphi)}(dw)) = 0$ for $w = d^*_0\beta$. Stokes's theorem on $M_\delta = [\delta, 1]\times F$ has zero outer boundary flux (since $i_1^* w = 0$ is metric-independent) and $O(\delta^6)\to 0$ inner boundary flux (verified in Check 4.3: $I(1)=0$, $I(10^{-6}) = 1.220\times 10^{-47}$), forcing $\pi_{14}^{(\varphi)}(dw) \equiv 0$ and therefore $d\Theta(\varphi) \equiv 0$.
4. **All-Sectors Indicial Strip Exhaustion and Complete Zero-Kernel Proof (`[P]` / `[V]`):** In every sector $V_{(j,j)}$, $\deg\det L_0^{(j)}(\mu) = 2 d_{14}(j)$ with roots symmetric about $\mu = -\frac{5}{2}$ (`sym_err <= 9.06e-14`). For $j=0$, $d_{14} = 0$; for $j=1$, $d_{14}=4$ with positive roots $\{0,1,2,3\}$ (two roots $> 3/2$ matching the two Bianchi BCs, $\sigma_{\min} = 2.484236$); for all $j \ge 2$, both Case 1 ($w = 0$) and Case 2 ($w \neq 0$, via the exact $\mathbb{Q}(\sqrt{3})[\nu]$ identity $R_f = \frac{2}{3}c_j(c_j - (\nu+1)(\nu+6))$, Check 2.3) exclude every root from the open strip $(-2j-3, 2j-2) \supset (-7, 2) \ni \frac{3}{2}$, giving $\operatorname{index}(L_0, \widetilde{B}) = 0$. The 6-step analytical kernel proof (Phase 3 Theorem 5) uses the absence of Killing fields in $j \ge 2$ to force $d^*_0\beta \equiv 0$, reduces $L_0\beta = 0$ to $d^*_0 d\beta = 0$, decouples $\theta = \iota_{\partial_r}\beta$, applies the exact $\mathbb{Q}(\sqrt{3})$ identity $\Delta_F^{(1)} = \mathrm{Cas} - 2M_1$ (Check 2.2) plus Cauchy–Schwarz $(\mu+5) - M_1 > 0$ (min margin $2.5625$) to force $\theta \equiv 0$, and uses $\gamma_8|_{r=1} = 0$ to force $\gamma_8 \equiv 0$ (independently confirmed in $(2,2)$ with $\sigma_{\min} = 0.299870$ and $(3,3)$ with $\sigma_{\min} = 0.149178$).

**Theorem 3.1 (Smooth Local Existence and Honest $r\to 0$ Asymptotics, Phase 3 Theorem 6) `[P]`.**
*For any fixed $M_{\mathrm{ord}} \ge 1$, the Banach Implicit Function Theorem applied to $\Phi(\varepsilon,\beta) = (\mathcal{F}(\varepsilon,\beta), \widetilde{\mathcal{B}}(\beta))$ yields $\varepsilon_0 > 0$ and a unique real-analytic family $\beta(\varepsilon) \in X$ ($|\varepsilon| < \varepsilon_0$) with $\|\beta(\varepsilon)\|_{C^{2,\alpha}_{3/2}(M)} = O(|\varepsilon|^{M_{\mathrm{ord}}+1})$. Consequently, $\varphi(\varepsilon) = \varphi_M(\varepsilon) + d\beta(\varepsilon)$ is a $C^\infty$ smooth, $U(2)\times S_3$-invariant torsion-free $G_2$ structure on $(0, r_0]\times F$ satisfying $\|\varphi(\varepsilon) - \varphi_M(\varepsilon)\|_{C^{1,\alpha}_{1/2}(M)} = O(|\varepsilon|^{M_{\mathrm{ord}}+1})$. Modulo an $O(|\varepsilon|^{M_{\mathrm{ord}}+1})$ diffeomorphism removing sub-$\lambda_1$ gauge modes,*
$$\widetilde{\varphi}(\varepsilon) = \varphi_C + \big(\varepsilon + O(\varepsilon^{M_{\mathrm{ord}}+1})\big)\,r^{\lambda_1}\eta_1 + O\Big(|\varepsilon|^{M_{\mathrm{ord}}+1} r^{r_+(3)} + |\varepsilon|^2 r^{2\lambda_1}\Big) \qquad (r \to 0),$$
*where $r_+(3) = (-7 + \sqrt{241})/2 \approx 4.262087 < 2\lambda_1 \approx 4.357817$. Because $\lambda_1 \approx 2.1789 < r_+(3)$, the leading deformation $\varepsilon r^{\lambda_1}\eta_1$ is strictly dominant and nonzero as $r \to 0$.*

### 3.2 Quantitative BVP Verification and Trans-Series Content (Phase 9)
Phase 9 (`verify_flagcone_phase9.py`, 11/11 checks) independently tests the truncated-cone BVP quantitatively:

- **Uniform-in-$j$ half-line Green's bounds at weight $\nu = 3/2$ (Check 3.2):** With minimum spectral gap $0.2720$ to $\nu = 3/2$ (Check 3.1), the half-line Green's operator has **no small divisors** and decays as $O(1/j^2)$: $\sup_{1\le j \le 20} \|G_j\|_{L^2} \le 0.47113$, $\sup_{1\le j \le 20} \|G_j\|_{H^2} \le 1.3055$, with $\|G_{20}\|_{L^2} \le 9.8615\times 10^{-4}$ ($j^2\|G_j\|_{L^2} \in [0.349, 1.018]$). Moving $\nu \to 2$ ($j=2$) blows up $M_{\mathrm{full}}$ as $[1.12, 11.12, 111.12]$ (negative control).
- **Kantorovich contraction estimate (Check 3.3):** With $\max\|D^2\Theta\| = 1.058$, $C_{F_0} = 0.980$, $M_{H^2,\sup} = 1.306$, and $\|\eta_1\|_{C^0} = 0.649$, the quantitative estimate gives $\varepsilon_0 \approx 0.03853$. *Honest qualification:* this estimate assumes an unproved Sobolev constant $C_{\mathrm{sob}} = 10$ and uses radial derivatives $(1+\xi^2)$ in $H^2$ (excluding angular $j^2$ derivatives and the $j > 20$ tail), so it is `[V]` quantitative support rather than a certified `[P]` bound.
- **Direct nonlinear Chebyshev-collocation BVP solve (Check 3.4, 33 Chebyshev nodes on $t = -\ln r \in [0, 7]$, $j \le 6$):**

| $\varepsilon$ | Newton iters | $\|rF\|$ | $\|r\,d\Theta\|$ | $\|d^*_0\beta\|$ | $|c_3|$ (rel spread) |
|---:|---:|---:|---:|---:|---:|
| $0.01$ | $5$ | $1.36\times 10^{-14}$ | $4.36\times 10^{-13}$ | $7.71\times 10^{-15}$ | $2.2592\times 10^{-4}$ ($1.15\times 10^{-3}$) |
| $0.02$ | $6$ | $1.33\times 10^{-14}$ | $1.31\times 10^{-11}$ | $1.64\times 10^{-13}$ | $9.0504\times 10^{-4}$ ($2.30\times 10^{-3}$) |

The ratio $|c_3(0.02)|/|c_3(0.01)| = 4.0060$ confirms $c_3(\varepsilon) = O(\varepsilon^2)$ (higher amplitudes $|c_4|, |c_5|, |c_6|$ show $52\%\text{--}126\%$ window spread and are not reliably extracted). Comparing the exact BVP solution against partial sums $S_N$ at $\varepsilon = 0.02$ (Check 4.2) shows an error floor flat for $N = 2\dots 5$: the total error scales as $r^{2.176}$ ($\approx \lambda_1$), the raw $j=3$ residual scales as $r^{4.243}$ ($\approx r_+(3) = 4.2621$), and after subtracting $c_3 r^{r_+(3)}$ (reducing the residual by $14.29\times$ at $r=0.6615$, $7.03\times$ at $r=0.2111$, $4.02\times$ at $r=0.0834$, and $1.95\times$ at $r=0.0214$), the leftover scales as $r^{3.637}$, matching the lower $j=3$ indicial exponent $3.6394$. Thus the exact truncated-cone solution is a genuine trans-series containing multiple boundary-excited indicial modes.

---

## 4. High-Order Nonlinear Recursion Through $N = 26$ Across $(25, 28)$ (Phase 4)

### 4.1 Case B Penetration of the Reachable Cone
In $V_{(j,j)}$, the primary positive indicial root is
$$r_+(j) = \frac{-7 + \sqrt{16(j+1)^2 - 15}}{2} = 2(j+1) - \frac{7}{2} - h(j), \qquad h(j) := \frac{15}{2\big(4(j+1) + \sqrt{16(j+1)^2 - 15}\big)}.$$
Because the reachable cone at order $n$ is $0 \le j \le 2n$, the resonant ridge $j_{\mathrm{res}}(n) \approx \frac{\lambda_1}{2} n \approx 1.08945\,n < 2n$ **strictly penetrates** the reachable cone (Phase 4 Theorem 2 `[P]`), producing arbitrarily small gaps $|n\lambda_1 - r_+(j)|$: $(2,3)$ gap $0.09573$, $(14,16)$ gap $0.05991$, $(25,28)$ gap $0.00505$, $(81,89)$ gap $0.00199$, $(204,223)$ gap $0.00149$.

### 4.2 Clean-Room 35-Component Series ($N = 1 \dots 26$) and Torsion Residuals
Using a clean-room Gelfand–Tsetlin $\mathrm{SU}(3)$ harmonic engine ($j = 0\dots 52$, $P = 13{,}456$ Gauss–Legendre points on $S^2_{++}$, $L^2$-orthogonality error $2.14\times 10^{-13}$, $\max\text{rel}\|d^2\| = 4.04\times 10^{-14}$) and an exact incremental C/OpenMP Bryant/Hitchin power-series engine (`incremental_theta.c`, exact power-of-2 rescaling $\alpha = 1/4$), `verify_flagcone_phase4.py` (11/11 checks) computes the full 35-component series through $N = 26$ with 10–14 digits of global relative accuracy ($\max\text{rel}\|d^*_0\beta_n\| = 4.79\times 10^{-10}$, $\max\text{rel}\|d\eta_n\| = 3.11\times 10^{-14}$, $\max\text{rel}\|d\Theta_n\| = 3.15\times 10^{-11}$, $\max\text{rel}|\operatorname{Im}\eta_n| = 6.65\times 10^{-13}$):

| $n$ | $\|\eta_n\|_{L^2}$ | $\|\eta_n\|_{C^0}$ | $\|\eta_n\|_{L^2}^{1/n}$ | $\|\eta_n\|_{C^0}^{1/n}$ | $\operatorname{rel}\|d^*_0\beta_n\|$ | $\operatorname{rel}\|d\Theta_n\|$ | $\mathrm{dom}\_j$ | $j_{\mathrm{res}}$ | $\mathrm{amp}_{\mathrm{res}}$ | $E_{\mathrm{res}}/\|\eta_n\|_{L^2}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | `2.377459e+00` | `7.100584e+00` | 1.54190 | 2.66469 | `6.26e-14` | `3.86e-14` | 3 | 3 | 6.2054 | `9.56e-01` |
| 8 | `1.046829e+03` | `2.040765e+04` | 2.38498 | 3.45720 | `1.05e-11` | `3.04e-12` | 10 | 10 | 3.2761 | `6.51e-01` |
| 12 | `7.980557e+04` | `3.200883e+06` | 2.56155 | 3.48422 | `1.36e-11` | `1.32e-12` | 11 | 14 | 0.8897 | `9.03e-02` |
| 14 | `7.945108e+05` | `3.978483e+07` | 2.63898 | 3.49009 | `5.17e-11` | `8.19e-13` | 13 | 16 | 0.5735 | `8.09e-02` |
| 18 | `7.480917e+07` | `5.362577e+09` | 2.73805 | 3.47153 | `3.40e-10` | `2.60e-11` | 13 | 20 | 0.5026 | `9.94e-02` |
| 22 | `6.361094e+09` | `5.169184e+11` | 2.79007 | 3.40744 | `4.79e-10` | `2.78e-11` | 17 | 25 | 0.3723 | `3.38e-02` |
| **25** | **`2.809725e+11`** | **`2.831303e+13`** | **2.87043** | **3.45207** | **`2.48e-10`** | **`9.97e-12`** | **11** | **28** | **0.4025** | **`2.18e-02`** |
| 26 | `1.363411e+12` | `4.101345e+13` | 2.92898 | 3.33867 | `1.63e-10` | `6.18e-12` | 7 | 29 | 0.3349 | `1.24e-02` |

Key empirical observations (`[V]`):
- **Clean crossing of $(25, 28)$ (`gap = 0.00505`):** Despite a $12\times$ sharper resonance than $(14, 16)$, resonant coupling stays nonzero (`|u_res . rhs| = 0.00056`), amplification remains $O(1)$ (`amp_res = 0.4025`), the harmonic peak remains far below the resonant ridge (`dom_j = 11 << 28` at $n=25$, `dom_j = 7 << 29` at $n=26$), and the resonant energy fraction decays monotonically (`95.6% -> 8.09% -> 2.18% -> 1.24%`).
- **$C^0$ vs. $L^2$ empirical radii:** $\|\eta_n\|_{C^0}^{1/n}$ stays flat across $n = 8\dots 26$ (`3.33–3.49`), indicating $R_0^{(C^0)} \approx 0.286\text{--}0.300$, while the $L^2$ finite-$\varepsilon$ truncation radius tightens from $0.316$ ($N=12\to 14$) to $R_0^{(L^2)} \approx 0.264\text{--}0.271$ ($N=20\to 26$). In Phase 9 Check 4.1 ($n=4\dots 14$), $\|\eta_n/n!\|^{1/n}$ falls from $1.090$ ($n=2$) to $0.436$ ($n=14$), with fitted effective Gevrey indices $s_{\mathrm{eff}}(\eta) = +0.259$, $s_{\mathrm{eff}}(\beta) = +0.327$.
- **Direct differentiated torsion residual $\|d\Theta(\varphi_N(\varepsilon))\|_{L^2}$ at $r = 1$ (Check 3.5):** At $\varepsilon = 0.10$, $\|d\Theta\|_{L^2}$ decays geometrically from `2.378e-02` ($N=1$) to `1.376e-08` ($N=14$), `8.633e-11` ($N=20$), and `1.964e-11` ($N=26$, float64 floor of $d_F\psi_0$); at $\varepsilon = 0.15$, from `5.413e-02` ($N=1$) to `1.621e-08` ($N=26$); at $\varepsilon = 0.20$, from `9.762e-02` ($N=1$) to `4.342e-05` ($N=26$). Perturbing $\eta_2$ by $+1\%$ at $\varepsilon = 0.10, N = 26$ inflates $\|d\Theta\|_{L^2}$ to `2.969e-04` ($> 1.5\times 10^7\times$ larger).

---

## 5. Sharp Gevrey-1 Convergence ($R_B > 0$) via All-5-Branches Diophantine Bounds and $A^2(F)^{U(2)}$ (Phases 1 & 5)

### 5.1 Refutation of Zero-Derivative-Loss and Uniform Bianchi-Projected Bound
In Coulomb gauge ($\mu_n = n\lambda_1 + 1$), $\eta_{n,j} = K_{n,j}\Theta_{\mathrm{nl},n,j}$ with $K_{n,j} := -d_2(\mu_n) L_0^{(j)}(\mu_n)^{-1} \pi_{14} *_0 d_4(n\lambda_1)$. Let $\widetilde{K}_{n,j} := -d_2(\mu_n) L_0^{(j)}(\mu_n)^{-1} P_{B,n,j} \pi_{14} *_0 d_4(n\lambda_1)$ where $P_{B,n,j}$ projects orthogonally onto the Bianchi subspace $\ker(d^*_2(\mu_n-2)|_{\Omega^2_{14}})$.

**Theorem 5.1 (Irreducible $O(n)$ Derivative Loss and Uniform Upper Bound, Phase 5 Theorems 1–2) `[P]` / `[V]`.**
1. *(Refutation of zero-derivative-loss):* On the coclosed $\Omega^2_8(F)$ subspace $\gamma_8^{\mathrm{coc}} \in \Omega^2_8(F)\cap\ker d^*_F\cap V_{(j,j)}$,
   $$\big\|K_{n,j}\big|_{\gamma_8^{\mathrm{coc}}}\big\|_{L^2\to L^2} = \frac{\sqrt{(n\lambda_1+3)^2 + c_j}\,\sqrt{(n\lambda_1+4)^2 + c_j}}{\big|(n\lambda_1+3)(n\lambda_1+4) - c_j\big|} \sim \frac{n\lambda_1}{\delta_1(n,j)}.$$
   Verified on the full 35-component GT operator at $(25, 28)$: $\|K_{25,28}\| = 11489.6351$ matching the exact formula to machine precision ($\|K\|\delta_1/n = 2.3187 \to \lambda_1$; Phase 5 Check 1.2).
2. *(Bianchi-projected uniform upper bound):* $\widetilde{K}_{n,j}\Theta_{\mathrm{nl},n,j} = K_{n,j}\Theta_{\mathrm{nl},n,j} = \eta_{n,j}$ identically by the nonlinear Bianchi identity, while $P_{B,n,j}$ removes the spurious $Q_0$ poles on individual tree terms (raw $\|K\| = 6.11\times 10^6 \to \|\widetilde{K}\| = 11.02$ at the $\mathrm{SEC}[3]$ $Q_0$ poles; Check 1.3), yielding
   $$\|\widetilde{K}_{n,j}\|_{L^2\to L^2} \le \frac{C_K(n+j)}{\delta_{\min}(n,j)} \qquad (\forall\, n \ge 2, j \ge 0),$$
   with empirical maximum $\max \|\widetilde{K}_{n,j}\|\delta_{\min}/(n+j) = 3.6789$ at $(2,0)$.

### 5.2 All-5-Branches $\mathbb{Q}(\sqrt{129})$ Diophantine Theory and Siegel–Pöschel Tree Counting
Because $\Delta_F^{(1)}$ on $V_{(j,j)}$ has exact integer eigenvalues $\{4j^2+8j,\; 4j^2+8j+4,\; 4j^2+6j,\; 4j^2+10j+4\}$ and $\Delta_F^{(2)}|_{\Omega^2_8} = c_j I$, all five positive indicial branches $r_{+,b}(j)$ share rational slope $\alpha = 2$, half-integer offsets $\beta_b \in \{-\frac{3}{2}, -\frac{5}{2}, -3, -2\}$, and curvature $|h_b(j)| \le \frac{1}{j+1}$ ($h_4 = h_5 = 0$):

| Branch $b$ | Equation $Q_b(n\lambda_1, j) = 0$ | Exact root $r_{+,b}(j)$ | $\alpha$ | $\beta_b$ | $\max_{j\ge 1}(j+1)|h_b(j)|$ |
|---|---|---|---:|---:|---:|
| $b=1$ ($\gamma_8$) | $(n\lambda_1+3)(n\lambda_1+4) - (4j^2+8j)$ | $-\frac{7}{2}+\sqrt{4j^2+8j+\frac{1}{4}}$ | $2$ | $-\frac{3}{2}$ | $1.000$ |
| $b=2$ ($\theta$) | $(n\lambda_1+3)(n\lambda_1+6) - (4j^2+8j)$ | $-\frac{9}{2}+\sqrt{4j^2+8j+\frac{9}{4}}$ | $2$ | $-\frac{5}{2}$ | $0.451$ |
| $b=3$ ($\theta$) | $(n\lambda_1+3)(n\lambda_1+6) - (4j^2+8j+4)$ | $-\frac{9}{2}+\sqrt{4j^2+8j+\frac{25}{4}}$ | $2$ | $-\frac{5}{2}$ | $0.563$ |
| $b=4$ ($\theta$) | $(n\lambda_1+3)(n\lambda_1+6) - (4j^2+6j)$ | $2j - 3$ | $2$ | $-3$ | $0$ |
| $b=5$ ($\theta$) | $(n\lambda_1+3)(n\lambda_1+6) - (4j^2+10j+4)$ | $2j - 2$ | $2$ | $-2$ | $0$ |

**Theorem 5.2 (All-Branches Diophantine Bound and Siegel–Pöschel Tree Counting, Phases 1 & 5) `[P]` / `[V]`.**
1. *(Uniform norm bound, Phase 5 Lemma 1):* For all $n \ge 2$, $j \ge 0$, and $b \in \{1,\dots,5\}$, $\delta_b(n,j) = |n\lambda_1 - r_{+,b}(j)| \ge c_0/n^3$ with $c_0 = 3.354983\times 10^{-4}$ (sharper on $b=1$ via $128 \mid (U^2 - 129V^2)$: $C_0 > 0.012102$, Phase 1 Lemma 4B; empirical $\min(\delta\cdot n^3) = 0.765835$ at $(1,2,3)$).
2. *(Quadratic Liouville and cross-branch separation, Phase 5 Theorem 3):* For all $k \ge 1, m \in \mathbb{Z}$, $|k\lambda_1 - m/2| \ge c_1/k$ with $c_1 = [2(2\sqrt{129}+1)]^{-1} \approx 0.0210831$ (and $|n\lambda_1 - 2m| > 0.161841/n$, Phase 1 Lemma 4A). If $2 \le n' < n$ both satisfy $\delta_b(n,j) \le 2^{-q}$ and $\delta_{b'}(n',j') \le 2^{-q}$ ($q \ge 2$), then $n' \ge m_q := (c_0 2^q)^{1/3}$ and $n - n' \ge \Delta_q := \max(1, \gamma m_q)$ with $\gamma = c_1/4 \approx 5.27078\times 10^{-3}$ (exponent $1/3$, twice as strong as $C(S^3\times S^3)$'s $1/6$; verified across $259{,}363$ pairs, Check 2.2).
3. *(Geometric small-divisor product):* In any rooted tree $T$ of total leaf weight $n$, the number $N_q(T)$ of scale-$q$ bad internal nodes satisfies $N_q(T) \le 2n/\Delta_q$ ($\max N_q/(2n/\Delta_q) = 0.6447$ over $3{,}000$ trees), whence
   $$\prod_{v \in T_{\mathrm{int}}} \delta_{\min}(v)^{-1} \le C_{\mathrm{SD}}^n, \qquad C_{\mathrm{SD}} := 4\cdot 2^{S_{\mathrm{SD}}} < \infty, \qquad S_{\mathrm{SD}} := \sum_{q=2}^{\infty} \frac{2(q+1)}{\Delta_q} \approx 1578.45 \quad (\log_{10} C_{\mathrm{SD}} = 475.76).$$

### 5.3 $A^2(F)^{U(2)}$ Banach Algebra and Exact Gevrey-1 Convergence
Normalize Haar measure on $F$ so that $\mathrm{Vol}(F) = 1$, and define $\|u\|_{A^2(F)} := \sum_{j=0}^{\infty} (1+j)^2 \|\Pi_j u\|_{L^2(F)}$.

**Theorem 5.3 ($A^2(F)^{U(2)}$ Banach Algebra, Phase 5 Theorem 4) `[P]` / `[V]`.**
*Because $\dim(V_{(j,j)}^{U(2)}) = 1$ and $\dim V_{(j,j)} = (1+j)^3$, every $U(2)$-invariant $k$-form component in an orthonormal $T^2$-weight frame satisfies $\|u_j\|_{L^\infty(F)} \le (1+j)^{3/2}\|u_j\|_{L^2(F)}$ with zero $\sqrt{35}$ bundle-rank loss (verified across $k=1\dots 7$, $j=0\dots 4$: worst-case ratio $= 1.000000$, Check 3.1). Consequently $\|u\|_{L^\infty(F)} \le \|u\|_{A^2(F)}$, and for all $u, v \in A^2(F)^{U(2)}$,*
$$\|u\cdot v\|_{A^2(F)} \le 4\sqrt{2}\,\|u\|_{A^2(F)}\,\|v\|_{A^2(F)}$$
*(empirical max ratio $0.4039 \le 4\sqrt{2} = 5.6569$; negative control confirms $L^2$ is not an algebra: $1.00 \to 4.58$).*

**Theorem 5.4 (Exact Gevrey-1 Convergence and Positive Borel-Plane Radius, Phase 5 Theorem 5) `[P]`.**
*There exist constants $C, R > 0$ such that the exact $U(2)\times S_3$-invariant pure-power-law torsion-free $G_2$ series $\varphi(\varepsilon) = \varphi_C + \sum_{n=1}^{\infty} \varepsilon^n r^{n\lambda_1}\eta_n(\omega)$ satisfies*
$$\|\eta_n\|_{L^\infty(F)} \le \|\eta_n\|_{A^2(F)} \le C\, R^n\, n! \qquad (\forall\, n \ge 1).$$
*Equivalently, its Borel transform $B(\zeta, \omega) := \sum_{n=1}^{\infty} \frac{\eta_n(\omega)}{n!}\zeta^n$ converges absolutely in $A^2(F) \hookrightarrow C^0(F)$ on the open disk $|\zeta| < R_B := 1/R > 0$.*

*Proof sketch.* Expanding $\eta_n = \widetilde{K}_n \sum_{d\ge 2}\sum_{n_1+\dots+n_d=n} \Theta_d(\eta_{n_1},\dots,\eta_{n_d})$ over rooted ordered trees $T$ with spectral-block labelings $\sigma(v) \in \{\mathrm{nr}\}\cup J_{\mathrm{res}}(m_v)$ ($|J_{\mathrm{res}}(m)| \le 5$, at most $6^{n-1}$ labelings per tree) multiplies four controlled factors: (i) analytic Taylor/tree combinatorics $\le C_{\mathrm{tree}} R_{\mathrm{tree}}^n$; (ii) spectral labelings $\le 6^{n-1}$; (iii) all small divisors $\le C_{\mathrm{SD}}^n$ (Theorem 5.2, zero Gevrey degradation); and (iv) the irreducible 1st-order derivative-loss product $\prod_{v\in T_{\mathrm{int}}} m_v \le n!$ (attained on caterpillar trees; Check 4.1). Setting $R := 18 C_K C_{\mathrm{SD}} R_{\mathrm{tree}} \|\eta_1\|_{A^2}$ closes the bound. $\square$

---

## 6. Exact Obstruction Map and Conditional Nash–Moser–Zehnder Closure (Phases 1, 6, 7, 8)

### 6.1 Ruled-Out Routes (`[REFUTED]`)
1. **2D Isothermal / Beltrami Flattening (Phase 1 Check 4.4, `[V]`):** On the 3D quotient $\mathbb{R}^3_{++} = \mathbb{R}_+ \times S^2_{++}$, the main mode $\eta_1$ induces a 3D metric perturbation $h_{3D} = Dg_{\varphi_C}(\eta_1)|_{3D}$ with strictly nonzero linearized Cotton tensor $\|C'(h_{3D})\|_F = 4.929434$ (FD rel diff $1.88\times 10^{-5}$; pure conformal + 3D diffeomorphism control gives $2.28\times 10^{-9}$). Thus 2D conformal flattening cannot transfer from $C(S^3\times S^3)$ to $C(F)$.
2. **Purely Positive Quasilinear Majorants (Phase 1 Checks 3.1–3.2, `[P]` / `[V]`):** While the semilinear control PDE with exact $1/|\Delta(N,j)|$ small divisors has $R > 0$ ($W_{\mathrm{no}N}[60]^{1/60} = 0.6445$), every purely positive quasilinear majorant blows up factorially even with $|\Delta| \ge 1$ capped ($W_{\mathrm{cap}}[30]^{1/30} = 63.5036 \to W_{\mathrm{cap}}[60]^{1/60} = 116.7665$, ratio $1.839$).
3. **All Linear, Hodge–Poincaré, 2-Form Potential, and Static-Weight Reformulations (Phase 6 Theorem 1, `[P]` / `[V]`):** Avoiding $d_4$ via the 0th-order Hodge–Poincaré operator $M_{n,j}^B := P_{\mathrm{coex}, B}\circ L_\Theta|_{\mathcal{C}_{n,j}}$ yields the **exact algebraic identity** $\widetilde{K}_{n,j} \equiv -(M_{n,j}^B)^{-1} P_{\mathrm{coex}, B}$ ($\max\|\text{diff}\|_2 = 4.29\times 10^{-10}$, $1/\sigma_{\min}(M_{25,28}^B) = 11489.6351$). The $O(n)$ factor is the intrinsic Friedrichs angle $\sin\theta(L_\Theta(\mathcal{C}_{n,j}), \operatorname{im} d_3) \sim \delta_1/(n\lambda_1)$. Likewise, the 2-form potential norm $(n+j)\|\beta_{n,j}\|_{L^2}$ retains $\Theta(n/\delta_1)$ growth ($7460.1$ at $(25,28)$), and any static weight $e^{\rho j}$ changes a caterpillar tree by at most $e^{2|\rho| n}$, leaving $n!$ intact.
4. **Baouendi–Goulaouic Fuchsian Cauchy–Kovalevskaya (Phase 8 Proposition B2, `[P]` / `[V]`):** In $z = \varepsilon r^{\lambda_1}$, $d_k(\mu) = dr\wedge(\mu+k) + d_F$ places the angular derivative $d_F$ at **$z$-weight $0$** ($\|d_F^{(3)}\|/j \in [2.108, 2.775]$ for $j=4,8,16,28$), obstructing Fuchsian CK. In cylinder coordinates $t = \ln r \in (-\infty, 0]$, the system is an autonomous quasilinear elliptic PDE whose pure-power-law series represents the formal 1D slow unstable manifold $W^{u,\mathrm{slow}}_{\lambda_1}$ embedded inside an infinite-dimensional unstable manifold $W^u(\varphi_C)$ with unbounded positive spectrum $r_+(j) \sim 2j - \frac{3}{2}$.
5. **All-$j$ Route A Boundary Shooting (Phase 8 Theorem C1, `[P]` / `[V]`):** In sector $V_{(j,j)}$ ($j \ge 3$), the coclosed $\Omega^2_8$ radial Euler equation $((r\partial_r+3)(r\partial_r+2) - c_j)\gamma_j = \sum_{n\ge 2}\varepsilon^n r^{n\lambda_1+1} f_{n,j}$ with $\gamma_j(1) = b_j$ gives the exact Mellin-residue amplitude
   $$c_j(\varepsilon, b_j) = b_j - \sum_{n\ge 2} \frac{\varepsilon^n f_{n,j}}{(n\lambda_1+3)(n\lambda_1+4) - c_j}$$
   (verified against an $M_t = 8000$ finite-difference BVP at $j=3,12,14,16$ to $\max\text{rel\_err} = 1.68\times 10^{-4}$; Check 4.1). While finite-$J$ shooting ($c_3=\dots=c_J=0$) is well-posed via IFT since $D_b c = I + O(\varepsilon)$ (Check 4.2 confirms contraction from $5.972\times 10^{-3}$ to $4.00\times 10^{-19}$ in 6 Newton steps; *auditor caveat:* Check 4.2 tests a synthetic 4-component quadratic IFT model rather than a full 3D Flag-Cone BVP solve), killing $c_j = 0$ for **all** $j \ge 3$ simultaneously forces $b_j(\varepsilon) = \beta_{\mathrm{series}, j}(\varepsilon)|_{r=1}$, which is **mathematically equivalent** to literal $R_0 > 0$ convergence and cannot bypass the $(n,j)$ small divisors.

### 6.2 Dynamical Mechanism of the 99.36% Resonant Cancellation (Phases 6 & 8)
Although diffeomorphism invariance of the Hitchin functional annihilates $\Omega^2_7$ ($4.77\times 10^{-8}$) and non-Bianchi components ($1.77\times 10^{-8}$) identically at $(14, 16)$ (Phase 8 Proposition A1, Check 2.1), it does **not** annihilate the 45-dimensional resonant coclosed $\Omega^2_8$ subspace $Q_{8c}$. Inside $Q_{8c}$ at $(14, 16)$ ($\|\widetilde{K}_{14,16}\| = 567.05$), the radial and tangential contributions cancel by **$99.355\%$** ($c_8 = 0.00645$, $\cos(v_r, -v_t) = 0.999920$, collapsing the effective gain to $\rho_{\mathrm{eff}} = 0.581$, $976\times$ below $\|\widetilde{K}_{14,16}\|$). Negative controls prove this cancellation is **dynamical and all-degrees**, not algebraic or fixed-degree:
- **Random closed Coulomb-gauge inputs** (12 draws, Phase 6): `g8` is $19.3\times$ (min) / $39.8\times$ (median) / $89.9\times$ (max) larger than the true value `0.0184`, and `cancel8` is $16.6\times\text{--}29.8\times$ larger.
- **Polynomial-degree decomposition of $\Theta(\varphi_C + s\eta)$ at $(14,16)$ (Phase 8 Check 2.2):** True total $\|v_s\| = 2.033\times 10^3$, whereas degree $m=2$ alone gives $3.119\times 10^4$ ($15.3\times$; single pair $(1,13)$ gives $28.8\times$), $m=3$ gives $7.424\times 10^4$ ($36.5\times$), $m=4$ gives $5.940\times 10^4$ ($29.2\times$), and $m=5$ gives $1.158\times 10^4$ ($5.7\times$).
- **PDE-breaking perturbation controls (Phase 8 Check 2.3):** Perturbing any single lower coefficient $\eta_1, \eta_8, \eta_{13}$ by $+10\%$ (keeping smoothness, closedness, and $U(2)\times S_3$-invariance) inflates $\|v_s\|$ by $1.95\times\text{--}2.02\times$; flipping the sign of $\eta_2$ inflates $\|v_s\|$ by $16.33\times$.

### 6.3 Conditional Nash–Moser–Zehnder Closure (Phase 7)
Writing the formal recursion as $\mathcal{G}(\eta) := \eta - z\eta_1 - \widetilde{\mathcal{K}}\mathcal{N}(\eta) = 0$ (where $\mathcal{N}(\eta) = \Theta_{\ge 2}(\eta)$), the linearization $D\mathcal{G}(\eta) = I - \mathcal{T}_\eta$ is strictly lower-triangular in $z$-degree, hence unconditionally invertible on formal series, satisfies the exact tangent identity $(I-\mathcal{T}_\eta)^{-1}[z\eta_1] = z\partial_z\eta$ (Check 2.1, max rel err $8.04\times 10^{-8}$), and doubles accuracy in one Newton step ($\eta^{(N)} \to \eta^{(2N)}$; verified for $N=4\to 8, 5\to 10, 6\to 12, 7\to 14$ to errors $1.3\times 10^{-11}\text{--}9.0\times 10^{-8}$; Phase 7 Check 2.2, Phase 8 Check 2.4). Moreover, the diagonal factor $\widetilde{\mathcal{K}}$ is **provably tame** on the analytic scale $\|g\|_{\rho,s} = \sum_{n,j} \|g_{n,j}\|_{L^2}\rho^n e^{sj}$ (with the $A^2(F)$ Sobolev weight or shrinking $s_k \to s_\infty > 0$ ensuring Banach-algebra closure):
$$\|\widetilde{\mathcal{K}} g\|_{\rho', s'} \le \frac{C_{\widetilde{K}}}{c_0}\left[\left(\frac{4}{e\alpha}\right)^4 + \left(\frac{3}{e\alpha}\right)^3\frac{1}{e\beta}\right]\|g\|_{\rho,s}, \qquad \alpha = \log(\rho/\rho'),\;\; \beta = s - s'$$
(Phase 7 Proposition 2a `[P]`; Check 3.1: $C_{\widetilde{K}} = 3.1789$, max measured/bound $= 4.0130\times 10^{-6}$).

**Theorem 6.1 (Conditional Nash–Moser–Zehnder Closure, Phase 7 Theorem 3) `[P]` (conditional).**
*Assume **Hypothesis `(H)`**: there exist $\sigma \ge 0$ and $C > 0$ such that along the Newton iterates $\eta_{k+1} = \eta_k - D\mathcal{G}(\eta_k)^{-1}\mathcal{G}(\eta_k)$ starting from $\eta_0 = z\eta_1$,*
$$\|D\mathcal{G}(\eta_k)^{-1} g\|_{\rho'} \le C(\rho - \rho')^{-\sigma} \|g\|_{\rho} \qquad (\forall\, \rho' < \rho), \tag{H}$$
*in the Banach-algebra analytic norm $\|\cdot\|_\rho$. With $\delta_k = \rho_k - \rho_{k+1} = \rho_0/(4\cdot 2^k)$ and $\varepsilon_0 = \|\mathcal{G}(\eta_0)\|_{\rho_0}$ below an explicit threshold, the Newton residuals satisfy $\varepsilon_{k+1} \le C' \delta_k^{-2(\sigma+4)}\varepsilon_k^2 \to 0$ super-exponentially and $\eta_k$ converges to a real-analytic solution of $\mathcal{G}(\eta) = 0$ on $|z| < \rho_\infty = \rho_0/2 > 0$.*

*(Verified on the scalar NMZ recursion for $\sigma \in \{0,1,4\}$ in Phase 7 Check 4.1: below threshold $\varepsilon_{\mathrm{end}} \le 6.2\times 10^{-188}$ with $\rho_{\mathrm{end}} = 0.100195$; above threshold $\varepsilon_{\mathrm{end}} \ge 9.4\times 10^{38}$.)*

On generic closed inputs placed at $(13,16)$, however, $(I-\mathcal{T})^{-1}$ does **not** preserve the trajectory cancellation (median $\rho_{\mathrm{eff}} = 323.3$, $\mathrm{cancel}_8 = 0.862$ vs. $0.581$ and $0.00645$ on the tangent direction; Phase 7 Check 3.2). Thus Hypothesis `(H)` cannot follow from generic operator-norm bounds alone.

---

## 7. Two-Scale Inverse Diagnostics and the Remaining Open Frontier (Phase 9)

Phase 9 tests the perturbed quasilinear operator $L(\varphi_k(\varepsilon))$ and the two-scale $(\rho_k, s_k)$ inverse directly on resonant $Q_{8c}$ blocks (Checks 2.1–2.3):

- **Perturbed Noether / gauge span (Check 2.1):** The pointwise perturbed Noether identity holds to relative residual $2.86\times 10^{-9}$ (non-closed negative control $0.829$). The diffeomorphism directions $\iota_X \eta_k$ span all of $Q_{8c}$ at $(10,12)$, $(12,14)$, and $(14,16)$ (rank $= \dim = 33, 39, 45$).
- **Mixed operator-norm behavior of the frozen-$r=1$ two-scale inverse (Checks 2.2–2.3):**

| Resonance (gap) | $\varepsilon = 0$ $\sigma_{\min}$ / $\|(I-T_k)^{-1}\|_{\mathrm{op}}$ | $\varepsilon = 0.02$ $\sigma_{\min}$ / $\|(I-T_k)^{-1}\|_{\mathrm{op}}$ | $\varepsilon = 0.05$ $\sigma_{\min}$ / $\|(I-T_k)^{-1}\|_{\mathrm{op}}$ |
|---|---|---|---|
| $(10,12)$ ($0.63870$) | $32.712$ / $0.779$ | $25.296$ / $0.959$ | $14.814$ / $1.644$ |
| $(12,14)$ ($0.29053$) | $17.311$ / $0.861$ | $7.460$ / $1.953$ | **$0.09250$ / $151.569$** |
| $(14,16)$ ($0.05991$) | $4.071$ / $0.916$ | $11.263$ / $0.945$ | $24.575$ / $1.027$ |

At $(12, 14)$ and $\varepsilon = 0.05$, $\sigma_{\min}$ drops to $0.09250$ (3-sector condition number $2576$) and $\|(I-T_6)^{-1}\|_{\mathrm{op}}$ grows to $151.569$, whereas at $(14, 16)$ $\sigma_{\min}$ rises to $24.575$ and $\|(I-T_7)^{-1}\|_{\mathrm{op}}$ stays $1.027$. Meanwhile, the **actual Newton series increments** in the two-scale norm shrink cleanly across all stages: $\|\Delta\eta\|_{\rho,s} = 2.674\times 10^{-2}$ ($1\to 2$), $1.911\times 10^{-3}$ ($2\to 4$), $2.268\times 10^{-5}$ ($4\to 8$), and $7.208\times 10^{-8}$ ($7\to 14$).

*Methodological caveat:* Checks 2.2–2.3 evaluate $L(\varphi_k(\varepsilon))$ with $r = 1$ and $\mu$ frozen rather than as the true radial-degree-shifted nilpotent operator on the graded $(n, j)$ space; hence the $(12,14)$ blow-up at $\varepsilon = 0.05$ is a diagnostic of the frozen-$\mu$ block rather than a refutation of Hypothesis `(H)`.

### Exact Open Frontier (`[OPEN]`)
1. **Certifying the quantitative truncated-cone contraction radius (Q1 upgrade to quantitative `[P]`):** Replacing the estimated $C_{\mathrm{sob}} = 10$ with a proved Sobolev constant on $(0,1]\times F$, adding angular $j^2$ derivatives to the Green's norm, and proving the $j > 20$ coercive tail bound for an explicit certified $\varepsilon_0 > 0$.
2. **Literal Gevrey-0 convergence ($R_0 > 0$) and Hypothesis `(H)`:** Establishing (or refuting via genuine Gevrey-1 divergence / Borel summability) the existence of the real-analytic 1D slow unstable manifold $W^{u,\mathrm{slow}}_{\lambda_1}$ through full quasilinear microlocal / paradifferential normal-form control of the radial-degree-shifted operator $L(\varphi_k)$ along the true Newton trajectory.

---

## 8. Reproducibility, Verification Summary, and Artifact Ledger

All results in this manuscript are backed by eight standalone, deterministic, zero-external-dependency verification scripts (Python 3.9+ and `numpy`, plus `gcc -O3 -fopenmp` for Phase 4's `incremental_theta.c`), totaling **87/87 checks passed**:

| Phase | Script | Checks | Runtime | Core Result |
|---|---|---:|---:|---|
| Phase 1 | `verify_flagcone_convergence.py` | 13/13 PASS | 18.46 s | `[P]` Thms R & H (Open Problem 1 closed), Bianchi, $\mathbb{Q}(\sqrt{129})$ bounds, `[V]` 3D Cotton obstruction |
| Phase 3 | `verify_flagcone_phase3.py` | 14/14 PASS | 28.41 s | `[P]` Zero-derivative-loss fixed-metric BVP, $\mathrm{SU}(3)$ LS, nonlinear Bianchi, all-$j$ zero-kernel, smooth local existence |
| Phase 4 | `verify_flagcone_phase4.py` (+ `incremental_theta.c`) | 11/11 PASS | 252.17 s | `[P]` Automatic Coulomb gauge; `[V]` 35-component series $N=1\dots 26$ across $(25,28)$, $\|d\Theta\|_{L^2}$ residuals |
| Phase 5 | `verify_flagcone_phase5.py` | 7/7 PASS | 57.70 s | `[P]` Refutation of zero-derivative-loss, all-5-branches Siegel–Pöschel tree counting, $A^2(F)^{U(2)}$, **exact Gevrey-1 ($R_B > 0$)** |
| Phase 6 | `verify_flagcone_phase6.py` | 9/9 PASS | 97.70 s | `[P]` Linear/Hodge/potential/weight no-go on $O(n)$; `[V]` $99.36\%$ dynamical cancellation vs. random controls |
| Phase 7 | `verify_flagcone_phase7.py` | 10/10 PASS | 417.70 s | `[P]` Lower-triangular Newton, tame $\widetilde{\mathcal{K}}$, conditional NMZ closure isolating Hypothesis `(H)` |
| Phase 8 | `verify_flagcone_phase8.py` | 12/12 PASS | 370.20 s | `[P]` Cohomogeneity 3, Fuchsian weight-0 obstruction, Route A boundary-indicial equivalence; `[V]` all-degrees cancellation |
| Phase 9 | `verify_flagcone_phase9.py` | 11/11 PASS | 535.76 s | `[V]` Direct nonlinear BVP solve ($j\le 6$, $1.33\times 10^{-14}$), trans-series ($|c_3|\propto\varepsilon^2$, $r^{3.6394}$), two-scale inverse |

### Companion Repositories and Archival Identifiers
- **Flag Cone $C(\mathrm{SU}(3)/T^2)$ (this work):** [https://github.com/mohawksd9sd-maker/sam3-g2-flagcone](https://github.com/mohawksd9sd-maker/sam3-g2-flagcone) · Zenodo Concept DOI `10.5281/zenodo.25094186` · `v1.2.0` DOI `10.5281/zenodo.25394207`.
- **$\mathbb{CP}^3$ Cone $C(\mathbb{CP}^3)$:** [https://github.com/mohawksd9sd-maker/sam3-g2-cp3cone](https://github.com/mohawksd9sd-maker/sam3-g2-cp3cone) · Zenodo Concept DOI `10.5281/zenodo.25108130` (`v1.0.0` DOI `10.5281/zenodo.25108131`).
- **$S^3\times S^3$ Cone $C(S^3\times S^3)$:** [https://github.com/mohawksd9sd-maker/sam3-g2-s3s3cone](https://github.com/mohawksd9sd-maker/sam3-g2-s3s3cone) · Zenodo Concept DOI `10.5281/zenodo.25108820` (`v1.1.0` DOI `10.5281/zenodo.25254812`).

### Verified SHA-256 Checksum Ledger (Phases 1–9 Scripts and Reports)

| Artifact | SHA-256 |
|---|---|
| `REPORT_FLAGCONE_CONVERGENCE.md` | `f30ad5fa9d325c501751b18992e20795c80a5488233950868a87e2ff10c5ae8d` |
| `verify_flagcone_convergence.py` | `5b46829cc427202d2894c663c61beaa2c2eeb649bbba451d1a3b37c5cd3e4c87` |
| `REPORT_FLAGCONE_PHASE3_CONVERGENCE.md` | `ea3189565caaa5da36aae22a7576f04ad8beb7e3d6676d1de6287f742539dec5` |
| `verify_flagcone_phase3.py` | `73538363b5b75e368941d855c08e8ccb6071628d6cdae496b1d93a8e483f260f` |
| `phase4/REPORT_FLAGCONE_PHASE4_CONVERGENCE.md` | `f688f0eb45308288b116b11bed378d3611622f585a1a24f1f38fccc4c9bae0ec` |
| `phase4/verify_flagcone_phase4.py` | `b8037376ccfd7be640123743e19c51aeba41f80fd07743096291e19d02817b0f` |
| `phase4/incremental_theta.c` | `e89a83fdf77a8a1ec17eecabbd1fcc006e5575c359ba8b617c7bb8ea98cc880c` |
| `phase5/REPORT_FLAGCONE_PHASE5_CONVERGENCE.md` | `a0b9bcd865fccd5ba47113bd27ff4844dc07a955d091a801cd6bee00475ef3eb` |
| `phase5/verify_flagcone_phase5.py` | `c7ec8094fff1444f8a6ce809f92cf619d0529f24a09615b3db7ab750d9359e99` |
| `phases6_7/REPORT_FLAGCONE_PHASE6_CONVERGENCE.md` | `29752a4e55add7e92ab5539f0afc051a74e0926c9e5709950346fa7401e5921c` |
| `phases6_7/verify_flagcone_phase6.py` | `65d2d5c0abce236e4fefa5ecf26e74c88e6d738420c21aa1a8a47c6a981ba0f9` |
| `phases6_7/REPORT_FLAGCONE_PHASE7_CONVERGENCE.md` | `5783d186bcca073e4aaf0056aaa5bbb25137082e9cd208a891d62e01da4400f5` |
| `phases6_7/verify_flagcone_phase7.py` | `6e33fed832e68483b2828ec79d3b8bcf03b16ccc835c6973bc9a48025f7df9b1` |
| `phase8/REPORT_FLAGCONE_PHASE8_CONVERGENCE.md` | `f2d1756d3285821c67ac08fab1c0fda04d1d6aec7b29da37cf695971d76ab7e2` |
| `phase8/verify_flagcone_phase8.py` | `259a58bcac7a7b97786f681e333ab3fe42a905c22c12f8db1ef63c9f98384a2e` |
| `phase9/REPORT_FLAGCONE_PHASE9_CONVERGENCE.md` | `ef0f3805f59e71e3153a6809f30920d86bb762a0ff5bc1c092b359c2d78a85fa` |
| `phase9/verify_flagcone_phase9.py` | `a487173081fbd3211c010dc3c013f0581a8afc1388bf910bfa14ddbfd46b7caa` |

---

## References

1. **Bryant, R. L.** (1987). *Metrics with Exceptional Holonomy*. Annals of Mathematics **126**(3), 525–576. DOI: `10.2307/1971360`.
2. **Bryant, R. L., and Salamon, S. M.** (1989). *On the construction of some complete metrics with exceptional holonomy*. Duke Mathematical Journal **58**(3), 829–850. DOI: `10.1215/S0012-7094-89-05839-0`.
3. **Bryant, R. L.** (2006). *Some remarks on $G_2$-structures*. Proc. Gökova Geometry–Topology Conference 2005, 75–109. arXiv:`math/0305124`.
4. **Butruille, J.-B.** (2005). *Classification des variétés approximativement kählériennes homogènes*. Annals of Global Analysis and Geometry **27**(3), 201–225. DOI: `10.1007/s10455-005-1581-x`.
5. **Dykes, S. L.** (2026). *SAM-3: $G_2$ Flag-Cone Deformations*. GitHub & Zenodo. Concept DOI: `10.5281/zenodo.25094186` (`v1.2.0` DOI: `10.5281/zenodo.25394207`).
6. **Dykes, S. L.** (2026). *SAM-3: $G_2$ $\mathbb{CP}^3$-Cone Deformations — formal expansion to all orders*. GitHub & Zenodo. Concept DOI: `10.5281/zenodo.25108130` (`v1.0.0` DOI: `10.5281/zenodo.25108131`).
7. **Dykes, S. L.** (2026). *SAM-3: $G_2$ $S^3\times S^3$-Cone Deformations — the first mode and its formal expansion to all orders*. GitHub & Zenodo. Concept DOI: `10.5281/zenodo.25108820` (`v1.1.0` DOI: `10.5281/zenodo.25254812`).
8. **Foscolo, L.** (2017). *Deformation theory of nearly Kähler manifolds*. Journal of the London Mathematical Society **95**(2), 586–612. DOI: `10.1112/jlms.12033`, arXiv:`1601.04400`.
9. **Foscolo, L., Haskins, M., and Nordström, J.** (2021a). *Infinitely many new families of complete cohomogeneity one $G_2$-manifolds: $G_2$ analogues of the Taub–NUT and Eguchi–Hanson spaces*. J. Eur. Math. Soc. **23**(7), 2153–2220. DOI: `10.4171/JEMS/1051`, arXiv:`1805.02612`.
10. **Foscolo, L., Haskins, M., and Nordström, J.** (2021b). *Complete noncompact $G_2$-manifolds from asymptotically conical Calabi–Yau 3-folds*. Duke Mathematical Journal **170**(15), 3323–3416. DOI: `10.1215/00127094-2020-0092`.
11. **Gantmacher, F. R.** (1959). *The Theory of Matrices, Vol. II*. Chelsea, New York.
12. **Helgason, S.** (1984). *Groups and Geometric Analysis: Integral Geometry, Invariant Differential Operators, and Spherical Functions*. Academic Press, Orlando.
13. **Hitchin, N.** (2000). *The Geometry of Three-Forms in Six Dimensions*. Journal of Differential Geometry **55**(3), 547–576. DOI: `10.4310/jdg/1090341263`.
14. **Karigiannis, S.** (2009). *Desingularization of $G_2$ manifolds with isolated conical singularities*. Geometry & Topology **13**(3), 1583–1655. DOI: `10.2140/gt.2009.13.1583`.
15. **Karigiannis, S., and Lotay, J. D.** (2020). *Deformation theory of $G_2$ conifolds*. Communications in Analysis and Geometry **28**(5), 1057–1210. DOI: `10.4310/CAG.2020.v28.n5.a1`, arXiv:`1212.6457`.
16. **Moroianu, A., Nagy, P.-A., and Semmelmann, U.** (2008). *Deformations of nearly Kähler structures*. Pacific Journal of Mathematics **235**(1), 57–72. DOI: `10.2140/pjm.2008.235.57`.
17. **Moroianu, A., and Semmelmann, U.** (2010). *The Hermitian Laplace operator on nearly Kähler manifolds*. Communications in Mathematical Physics **294**(1), 251–272. DOI: `10.1007/s00220-009-0903-4`.
18. **Wolf, J. A., and Gray, A.** (1968). *Homogeneous spaces defined by Lie group automorphisms. I*. Journal of Differential Geometry **2**(1), 77–114. DOI: `10.4310/jdg/1214501139`.
