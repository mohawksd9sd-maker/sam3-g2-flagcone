# SAM-3 Flag-Cone Phase 7: Quasilinear Nash–Moser / Zehnder Analysis and Nonlinear Elliptic Closure

**Date:** December 20, 2026  
**Status tags:** \`[P]\` = proved with no gaps; \`[V]\` = checked numerically (with negative controls); \`[OPEN]\` = genuinely open.  
**Verification script:** \`verify_flagcone_phase7.py\`  
**Verification log:** \`verify_flagcone_phase7.log\` — **10/10 CHECKS PASSED in 417.7s** (exit code 0; Python 3 standard library + \`numpy\`, \`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1\`).  
**Scope:** The $U(2)\times S_3$-invariant pure-power-law series $\varphi(z) = \varphi_C + \eta(z)$, $\eta(z) = \sum_{n\ge 1} z^n \eta_n$, $z = \varepsilon r^{\lambda_1}$, on the Flag-Cone with link $F = \mathrm{SU}(3)/T^2$, together with the elliptic boundary-value route of Phases 2–3 on $(0,1]\times F$.

---

## Executive Verdict

**Literal convergence ($R_0 > 0$) of the pure-power-law series is NOT proved in Phase 7 and remains \`[OPEN]\`.** Phase 7 gives an exact structural description of what a Nash–Moser / Zehnder iteration on the $z$-series can and cannot do:

1. **Exact lower-triangular structure \`[P]\` + \`[V]\`.** Written as the fixed-point map $\mathcal{G}(\eta) = \eta - z\eta_1 - \widetilde{\mathcal{K}}\,\Theta_{\ge 2}(\eta)$, the linearized operator on the $z$-series is $D\mathcal{G}(\eta) = I - \mathcal{T}_\eta$, where $\mathcal{T}_\eta = \widetilde{\mathcal{K}}\circ\big(\Theta'(\varphi_C+\eta) - \Theta'(\varphi_C)\big)$ strictly raises the $z$-degree. Hence $I - \mathcal{T}_\eta$ is **always invertible on formal series**, by forward substitution in the degree, for every background $\eta$. So there is no invertibility obstruction. The only question is the size of $(I-\mathcal{T}_\eta)^{-1}$ in analytic norms.
2. **The diagonal factor $\widetilde{\mathcal{K}}$ is tame on the analytic scale \`[P]\` + \`[V]\`.** From the Phase 5 bounds $\|\widetilde{K}_{n,j}\|\le C_{\widetilde K}(n+j)/\delta_{\min}(n,j)$ and $\delta_{\min}\ge c_0/n^3$, the degree-$n$ multiplier is $O(n^4(1+j/n))$. The Cauchy estimate turns this into a loss of finitely many radius units: $\|\widetilde{\mathcal{K}} g\|_{\rho',s'} \le C(\rho-\rho')^{-4}\big(1+(s-s')^{-1}\big)\|g\|_{\rho,s}$. Check 3.1: $C_{\widetilde K} = 3.1789$ over $2\le n\le 14$, and the largest ratio of the measured weighted norm to the tame bound is $4.0130\times 10^{-6}$.
3. **The off-diagonal factor $(I-\mathcal{T}_\eta)^{-1}$ is the remaining obstruction \`[V]\`.** On the tangent direction $z\eta_1$ the inverse is harmless: $(I-\mathcal{T}_{\eta})^{-1}[z\eta_1] = z\,\partial_z\eta = \sum_n n z^n\eta_n$ (Check 2.1, max relative error $8.04\times 10^{-8}$), which costs only one factor of $n$. On generic closed Coulomb-gauge inputs, though, the cancellation that protects the true trajectory is absent. At the $(14,16)$ resonance, 6 random inputs placed at degree 13 give median $\rho_{\mathrm{eff}} = 323.3$ (range $293.8$–$332.4$) and median $\mathrm{cancel}_8 = 0.862$, against $\rho_{\mathrm{eff}} = 0.581$ and $\mathrm{cancel}_8 = 0.00645$ on the tangent direction (Check 3.2). So the $99.4\%$ cancellation is **not** a property of the linearized operator. It belongs to the specific nonlinear trajectory.
4. **Conditional closure \`[P]\` (conditional) + \`[V]\` (scalar model only).** *If* $(I-\mathcal{T}_{\eta_k})^{-1}$ satisfies a tame bound $\|(I-\mathcal{T}_{\eta_k})^{-1}g\|_{\rho'}\le C(\rho-\rho')^{-\sigma}\|g\|_\rho$ uniformly along the Newton iterates, then the shrinking-radius Newton scheme converges super-exponentially and keeps a positive limiting radius (Theorem 3). Check 4.1 confirms the scalar recursion for $\sigma\in\{0,1,4\}$: below the threshold, $\varepsilon$ falls to $6.2\times10^{-188}$, $5.9\times10^{-196}$, $5.1\times10^{-220}$ with $\rho_{\mathrm{end}} = 0.100195$ (limit $\rho_0/2 = 0.100000$); above the threshold it diverges ($2.5\times10^{46}$, $9.4\times10^{38}$, $9.2\times10^{88}$). **The hypothesis itself is not proved**, and item 3 shows it cannot follow from operator-norm bounds alone.
5. **Route A (elliptic BVP) \`[P]\` by Phases 2–3, but it does not give series convergence.** Phases 2–3 already prove that a smooth $U(2)\times S_3$-invariant torsion-free $G_2$ structure exists on $(0,1]\times F$ for small $\varepsilon$. Its $r\to 0$ expansion is polyhomogeneous and, after removing diffeomorphism modes, may contain the genuine indicial mode $r^{r_+(3)}$, $r_+(3)\approx 4.2621 < 2\lambda_1\approx 4.3578$, excited by the boundary data at $r=1$. Phase 7 adds only a pointwise check (Check 5.1): the principal symbol at $\varphi_C$ is an involution (singular values $1.000000$, $\|\sigma^2-I_{14}\|_F = 5.26\times10^{-15}$), and at $\varphi_C + 0.05\,\eta_1$ its singular values lie in $[0.9643, 1.0429]$. So the operator stays elliptic under a finite perturbation. This does not control the expansion at the tip $r=0$.

**Bottom line:** Nash–Moser / Zehnder reduces literal $R_0>0$ to one precise statement \`[OPEN]\`: a tame bound for $(I-\mathcal{T}_{\eta_k})^{-1}$ **on the Newton residuals of the true trajectory** (or on the whole space). The residuals are not generic. In the $N=7\to 14$ Newton step, the total forcing at $(14,16)$ has $g_8 = 0.01840$ and $\mathrm{cancel}_8 = 0.00645$ (Check 2.2).

---

## 1. Setup and notation

Let $\widetilde{\mathcal{K}}$ be the diagonal (in $z$-degree and in sector) Bianchi-projected inverse of Phase 5,
$$\widetilde{K}_{n,j} = -d_2(\mu_n)\,L_0^{(j)}(\mu_n)^{-1}P_{B,n,j}\,\pi_{14}\,*_0\,d_4(n\lambda_1),\qquad \mu_n = n\lambda_1+1 .$$
The formal series is defined by the recursion $\eta_1$ given, and
$$\eta_n = \widetilde{K}_n\,\big[\Theta(\varphi_C+\eta)\big]_n^{\ \ge 2}\qquad (n\ge 2).$$
Define $\mathcal{N}(\eta) := \Theta(\varphi_C+\eta) - \Theta(\varphi_C) - \Theta'(\varphi_C)\,\eta$ (terms of degree $\ge 2$ in $\eta$) and
$$\mathcal{G}(\eta) := \eta - z\eta_1 - \widetilde{\mathcal{K}}\,\mathcal{N}(\eta).$$
The series solves $\mathcal{G}(\eta)=0$. Since $\Theta'$ is a pointwise algebraic (0th-order) operation on 3-forms, $D\mathcal{G}(\eta)\,u = u - \widetilde{\mathcal{K}}\big(\Theta'(\varphi_C+\eta)u - \Theta'(\varphi_C)u\big) = (I-\mathcal{T}_\eta)u$.

## 2. Theorem 1 — Lower-triangular Newton structure on the $z$-series

### Theorem 1 \`[P]\`
*Let $\eta = \sum_{n\ge1} z^n\eta_n$ be any formal series with no constant term. Then:*
*(i) $\mathcal{T}_\eta$ strictly raises the $z$-degree: $[\mathcal{T}_\eta u]_n$ depends only on $u_1,\dots,u_{n-1}$.*
*(ii) $I-\mathcal{T}_\eta$ is invertible on formal series, with $(I-\mathcal{T}_\eta)^{-1} = \sum_{m\ge0}\mathcal{T}_\eta^m$, a finite sum at each degree.*
*(iii) If $\eta(z)$ solves $\mathcal{G}(\eta(z)) = 0$ for the family of leading data $z\eta_1$, then $D\mathcal{G}(\eta)\,(z\,\partial_z\eta) = z\eta_1$, i.e. $(I-\mathcal{T}_\eta)^{-1}[z\eta_1] = \sum_{n\ge1} n\,z^n\eta_n$.*
*(iv) If $\eta^{(N)}$ agrees with the solution through degree $N$, then $\mathcal{G}(\eta^{(N)})$ vanishes through degree $N$, and one exact Newton step $\eta^{(N)} - D\mathcal{G}(\eta^{(N)})^{-1}\mathcal{G}(\eta^{(N)})$ agrees with the solution through degree $2N$ (order doubling).*

*Proof.* (i) $\eta$ has no constant term, so $\Theta'(\varphi_C+\eta)-\Theta'(\varphi_C)$ is $O(z)$ as a multiplication operator in $z$, and $\widetilde{\mathcal{K}}$ preserves degree. (ii) A strictly degree-raising operator is nilpotent on each truncation, so the Neumann series terminates. (iii) Apply $z\partial_z$ to $\mathcal{G}(\eta(z))=0$. The explicit term $z\eta_1$ contributes $z\eta_1$, and the chain rule gives $D\mathcal{G}(\eta)(z\partial_z\eta) = z\eta_1$. (iv) Write the solution as $\eta = \eta^{(N)} + e$ with $e = O(z^{N+1})$. Taylor expansion gives $0 = \mathcal{G}(\eta^{(N)}) + D\mathcal{G}(\eta^{(N)})e + O(e^2)$, and $O(e^2) = O(z^{2N+2})$. The Newton update replaces $\eta^{(N)}$ by $\eta^{(N)} - D\mathcal{G}(\eta^{(N)})^{-1}\mathcal{G}(\eta^{(N)}) = \eta + D\mathcal{G}(\eta^{(N)})^{-1}O(z^{2N+2})$. By (i)–(ii) the inverse preserves the lowest degree, so the error is $O(z^{2N+2})$. $\square$

**Remark (why this does not close $R_0>0$).** Theorem 1 controls the formal series and the tangent direction. Norm convergence needs bounds on $D\mathcal{G}(\eta^{(N)})^{-1} = (I-\mathcal{T}_{\eta^{(N)}})^{-1}\,$ (composed with the extraction of the residual) that are uniform in $N$ in a fixed analytic norm with controlled radius loss. Formal invertibility says nothing about those bounds.

### Numerical checks \`[V]\`
- **Check 2.1:** $(I-\mathcal{T}_{\eta})^{-1}[z\eta_1]$ versus $\sum n z^n\eta_n$, $n\le 14$: max relative error $8.04\times10^{-8}$. At $(14,16)$ the tangent output has $\rho_{\mathrm{eff}} = 0.581$, $g_8 = 0.01840$, $\mathrm{cancel}_8 = 0.00645$, reproducing the Phase 6 trajectory values.
- **Check 2.2:** Exact Newton step from the degree-7 truncation to degree 14: max relative error over $n=8..14$ is $9.02\times10^{-8}$, consistent with (iv). *Negative control:* replacing $(I-\mathcal{T}_{\eta^{(7)}})^{-1}$ by $I$ (the frozen-cone / Picard step) gives relative error $1.189$ at $n=14$, so the off-diagonal correction is essential.
- **Cross-cancellation at $(14,16)$ in the Newton step:** the residual part $R_{\mathrm{th}}[14]$ has $g_8 = 0.7493$, $\mathrm{cancel}_8 = 0.1096$; the linearized correction $A\,du[14]$ has $g_8 = 0.0656$, $\mathrm{cancel}_8 = 0.0247$; their sum has $g_8 = 0.01840$, $\mathrm{cancel}_8 = 0.00645$. The cancellation appears in the sum, not in either piece alone.

## 3. Theorem 2 — Tame diagonal factor, and the off-diagonal factor

### Proposition 2a (tameness of $\widetilde{\mathcal{K}}$) \`[P]\`
*On the analytic scale $\|g\|_{\rho,s} = \sum_{n,j}\|g_{n,j}\|_{L^2}\rho^n e^{sj}$, for $\rho'<\rho$ and $s'<s$,*
$$\|\widetilde{\mathcal{K}} g\|_{\rho',s'} \le \frac{C_{\widetilde K}}{c_0}\left[\Big(\frac{4}{e\,\alpha}\Big)^4 + \Big(\frac{3}{e\,\alpha}\Big)^3\frac{1}{e\,\beta}\right]\|g\|_{\rho,s},$$
*where $\alpha = \log(\rho/\rho') \ge (\rho-\rho')/\rho$ and $\beta = s-s'$.*
*Proof.* $\|\widetilde K_{n,j}\|\le C_{\widetilde K}(n+j)/\delta_{\min}\le (C_{\widetilde K}/c_0)\,n^3(n+j)$. Bound $n^3(n+j)(\rho'/\rho)^n e^{-(s-s')j} \le n^4 e^{-\alpha n} + n^3 e^{-\alpha n}\cdot j e^{-\beta j}$ and use $\max_{x\ge0}x^p e^{-ax} = (p/(ea))^p$ and $\max_{j\ge0} j e^{-\beta j} = 1/(e\beta)$. $\square$

\`[V]\` Check 3.1: $C_{\widetilde K} = 3.1789$ over the scanned range; max(measured / bound) $= 4.0130\times10^{-6}$ over three radius pairs. *Negative control:* with no radius loss ($\rho'=\rho$, $s'=s$) the multiplier is unbounded along the resonant ridge, $\|\widetilde K_{14,16}\| = 567.05$.

### Observation 2b (off-diagonal factor on generic inputs) \`[V]\`
For the background equal to the true series truncated at degree 14, apply $(I-\mathcal{T})^{-1}$ to random closed Coulomb-gauge inputs (seed 123):

| Input | $\rho_{\mathrm{eff}}$ at $(14,16)$ | $\mathrm{cancel}_8$ at $(14,16)$ |
|---|---|---|
| tangent $z\eta_1$ | 0.581 | 0.00645 |
| 6 draws at degree 13, $j=16$ | median 323.3 (293.8–332.4) | median 0.862 |
| degree 12, $j=14$ | 78.5 | 0.513 |
| degree 10, $j=12$ | 91.7 | 0.430 |

So the inverse does **not** keep the trajectory cancellation on generic closed data. This rules out proving a uniform tame bound by importing the observed cancellation. It does not prove that the inverse is untame on the residuals that Newton actually produces.

*Note on the Neumann series:* the log line for Check 3.2 mentions "Neumann m! divergence". The script only evaluates the scalar model $(\varepsilon m/\delta)^m$ for $m\in\{30,50,100\}$. That illustrates the standard fact that $\sum_m (C m^\sigma)^m x^m$ is Gevrey-type. It is **not** a computation of the Neumann series of $\mathcal{T}_\eta$, and no claim that the Neumann series diverges is made here. \`[OPEN]\`

## 4. Theorem 3 — Conditional Nash–Moser–Zehnder closure \`[P]\` (conditional)

*Assume there are $\sigma\ge 0$ and $C$ such that, for all iterates $\eta_k$ of the Newton scheme $\eta_{k+1} = \eta_k - D\mathcal{G}(\eta_k)^{-1}\mathcal{G}(\eta_k)$ starting from $\eta_0 = z\eta_1$, and for all $\rho'<\rho$,*
$$\|D\mathcal{G}(\eta_k)^{-1} g\|_{\rho'} \le C(\rho-\rho')^{-\sigma}\|g\|_{\rho}. \qquad (\mathrm{H})$$
*Assume also the quadratic Taylor remainder bound $\|\mathcal{G}(\eta+u)-\mathcal{G}(\eta)-D\mathcal{G}(\eta)u\|\le C\|u\|^2$ with the tame losses of Proposition 2a. Choose $\rho_k - \rho_{k+1} = \delta_k = \rho_0/(4\cdot 2^k)$. Then $\varepsilon_{k+1}\le C'\delta_k^{-2(\sigma+4)}\varepsilon_k^2$ with $\varepsilon_k = \|\mathcal{G}(\eta_k)\|_{\rho_k}$. If $\varepsilon_0$ is below an explicit threshold, then $\varepsilon_k\to 0$ super-exponentially, $\sum_k\|\eta_{k+1}-\eta_k\|_{\rho_\infty}<\infty$, and $\rho_\infty = \rho_0 - \sum_k\delta_k = \rho_0/2 > 0$. The limit solves $\mathcal{G}=0$ and is analytic in $z$ for $|z|<\rho_\infty$.*

*Proof sketch.* The standard Newton estimate $\varepsilon_{k+1}\le C\,\delta_k^{-(\sigma+\text{remainder loss})}\cdot(\delta_k^{-\sigma}\varepsilon_k)\cdot\varepsilon_k$, with the polynomial radius losses absorbed into the exponent $2(\sigma+4)$. Set $a_k = A_0\gamma^k\varepsilon_k$ with $\gamma = 2^{2(\sigma+4)}$. Then $a_{k+1}\le a_k^2$, so $a_k\le a_0^{2^k}$, which goes to 0 super-exponentially when $a_0<1$. The step sizes $\delta_k^{-\sigma}\varepsilon_k$ are summable, and $\sum_k\delta_k = \rho_0/2$. $\square$

\`[V]\` Check 4.1 verifies this scalar recursion for $\sigma = 0, 1, 4$: below threshold, $\varepsilon_{\mathrm{end}} = 6.2\times10^{-188},\ 5.9\times10^{-196},\ 5.1\times10^{-220}$, $\rho_{\mathrm{end}} = 0.100195$ (limit $0.100000$); above threshold, $2.5\times10^{46},\ 9.4\times10^{38},\ 9.2\times10^{88}$.

**Status of (H): \`[OPEN]\`.** Proposition 2a gives tameness of the diagonal factor. (H) also needs tameness of $(I-\mathcal{T}_{\eta_k})^{-1}$. By Observation 2b, that factor is not controlled by uniform operator bounds that ignore the trajectory. A proof of (H) restricted to residuals, or a proof that the residuals stay in the cancelling class, is the remaining step.

## 5. Theorem 4 — Route A: elliptic boundary-value existence versus the pure series

- **Smooth existence \`[P]\` (Phases 2–3):** For small $\varepsilon$ there is a smooth $U(2)\times S_3$-invariant torsion-free $G_2$ structure on $(0,1]\times F$ with leading mode $r^{\lambda_1}\eta_1$.
- **Asymptotics \`[P]\` (Phase 3):** After an $O(|\varepsilon|^{M_{\mathrm{ord}}+1})$ diffeomorphism, the expansion is $\varphi_C + (\varepsilon + O(|\varepsilon|^{M_{\mathrm{ord}}+1}))r^{\lambda_1}\eta_1 + O(|\varepsilon|^{M_{\mathrm{ord}}+1}r^{r_+(3)} + |\varepsilon|^2 r^{2\lambda_1})$, with $r_+(3)\approx 4.2621 < 2\lambda_1$. The boundary data at $r=1$ can excite genuine indicial modes other than the powers $r^{n\lambda_1}$. So the elliptic solution is **not** known to be the sum of the pure-power-law series.
- **Interior analyticity:** elliptic regularity with analytic coefficients gives real-analyticity in the interior of $(0,1)\times F$. The tip $r=0$ is a singular point of the cone, so this does not give analyticity in the variable $r^{\lambda_1}$ up to $r=0$.
- \`[V]\` Check 5.1: principal symbol of the Phase 3 gauge-fixed operator at $\varphi_C$ has singular values in $[1.000000, 1.000000]$ and $\|\sigma^2 - I_{14}\|_F = 5.26\times10^{-15}$ (an involution with eigenvalues $\pm 1$, not $\pm I_{14}$). At $\varphi_C + 0.05\eta_1$ the singular values lie in $[0.9643, 1.0429]$, so the symbol stays invertible. Indicial roots on branch $b=1$: $r_+(1,2) = \lambda_1 = 2.178908 < r_+(1,3) = 4.2621 < \dots < r_+(1,50) = 98.48$.
- **Conclusion:** Route A gives a genuine smooth torsion-free $G_2$ structure, but it does not prove that the pure-power-law series converges. \`[OPEN]\`

## 6. Status table

| Statement | Status |
|---|---|
| $I-\mathcal{T}_\eta$ invertible on formal $z$-series (lower-triangular) | \`[P]\` + \`[V]\` |
| Tangent identity $(I-\mathcal{T})^{-1}[z\eta_1] = z\partial_z\eta$ | \`[P]\` + \`[V]\` |
| Newton order doubling in $z$-degree | \`[P]\` + \`[V]\` ($N=7\to14$) |
| $\widetilde{\mathcal{K}}$ tame on analytic scale | \`[P]\` + \`[V]\` |
| Trajectory cancellation carries over to generic inputs of $(I-\mathcal{T})^{-1}$ | No \`[V]\` |
| Tame bound (H) for $(I-\mathcal{T}_{\eta_k})^{-1}$ along Newton iterates | \`[OPEN]\` |
| Conditional NMZ closure given (H) | \`[P]\` (conditional) |
| Smooth torsion-free existence on $(0,1]\times F$ (Route A) | \`[P]\` (Phases 2–3) |
| Pure-power-law series equals Route A solution / converges with $R_0>0$ | \`[OPEN]\` |

## 7. Verification summary (\`verify_flagcone_phase7.log\`)

- \`[PASS] 1.1\` GT engine ($j=0..28$): max‖d²‖=5.20e-11, max_rel‖Δ₀−c_j I‖=5.25e-15, L²_orth(j=28)=9.54e-14
- \`[PASS] 1.2a\` Unique real $U(2)\times Z_3$-invariant mode $\eta_1$: Z3_sv=6.13e-14, imag=2.19e-13
- \`[PASS] 1.2\` Analytical $D\Theta$: real_rel_err=3.62e-10, complex_rel_err=3.66e-10, wrong-sign negative control=5.310
- \`[PASS] 1.3\` Series to $N=14$: ‖η₁₄‖=7.945108e+05, ‖η₁₄‖^(1/14)=2.6390, max‖d₃η₁₄‖/‖η₁₄‖=1.50e-13, max‖d₄Θ₁₄‖/‖η₁₄‖=2.61e-08
- \`[PASS] 2.1\` Tangent identity: max_rel_err=8.04e-08; tangent (14,16): ρ_eff=0.581, g8=0.01840, cancel8=0.00645
- \`[PASS] 2.2\` Newton $N=7\to14$: max_newton_err=9.02e-08 vs frozen-cone error 1.189; split R_th=0.7493/0.1096, Adu=0.0656/0.0247, Sum=0.01840/0.00645
- \`[PASS] 3.1\` $C_{\widetilde K}$=3.1789, max ratio to tame bound=4.0130e-06; ‖Kt_(14,16)‖=567.05
- \`[PASS] 3.2\` Generic inputs (13,16)→(14,16): ρ_eff median=323.3 [293.8, 332.4], cancel8 median=0.862, ‖u₁₄‖ median=98.6; (12,14): 78.5/0.513; (10,12): 91.7/0.430
- \`[PASS] 4.1\` Conditional NMZ scalar scheme, σ=0,1,4 (values in §4)
- \`[PASS] 5.1\` Symbol check and indicial roots (values in §5)

**Caveats for auditors.** (a) Check 1.3 compares against the computed series itself; it checks consistency (closedness and $d\Theta_{14}=0$), not an independent recomputation. (b) The Neumann-series remark in §3 is a scalar illustration only. (c) Check 4.1 tests a scalar model of the NMZ recursion, not the Flag-Cone operator.

*Note (Banach-algebra norm):* Here $\|\cdot\|_\rho$ carries the $A^2(F)$ Sobolev weight (or shrinks $s_k \to s_\infty > 0$), so the space is a Banach algebra on which $\mathcal{N}$ is real-analytic.
