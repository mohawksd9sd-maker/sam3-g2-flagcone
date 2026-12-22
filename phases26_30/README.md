# SAM-3 Flag-Cone Unconditional `Q2-PDE` Closure & Convergence Suite (Phases 26–30)

This directory contains the audited, clean-room verification suite supporting the `v1.4.0` manuscript in `../docs/14_q2_pde_convergence_phases26_to_30.pdf` (`.md`).

Across **Phases 26–30**, **30/30 independent verification checks** pass across **5 standalone Python scripts** (pure Python standard library + `numpy`, single-threaded `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`). Every `[P]` check runs over pure exact $\mathbb{Z} / \mathbb{Q} / \mathbb{Q}(i)$ arithmetic with **zero floating-point tolerances** and **zero `numpy` calls**. Every claim follows the strict status convention: `[P]` rigorously proved, `[V]` verified symbolically/numerically with negative controls, and `[OPEN]` genuinely open.

## Directory Layout

| Path | Phase | Checks | Runtime (1T) | Summary |
|---|---:|---:|---:|---|
| `phase26/REPORT_FLAGCONE_PHASE26_CONVERGENCE.md`, `verify_flagcone_phase26.py/.log` | 26 | 5/5 | 20.43 s | Exact $\mathbb{Q}$ 13,720-equation factorization closing $P_7$ & Upper-3 at $O(1)$ `[P]`; exact $\mathbb{Q}/\mathbb{Q}(i)$ $\mathfrak{su}(3)$ horizontal/connection bounds `[P]`; linear-in-$j_1$ derivative loss on `Sing(3)` at $\Delta=1,2$ ruling out fixed-weight Banach contractions `[V]` |
| `phase27/REPORT_FLAGCONE_PHASE27_CONVERGENCE.md`, `verify_flagcone_phase27.py/.log` | 27 | 6/6 | 41.28 s | Defect-monotone Binomial/Ovsyannikov tree majorant ($R_0 \ge 1/216$ for $\mu_0 \ge 2j_0$) `[P]`; $G_2$-equivariant $\Delta=0$ stretched-weight principal symbol annihilation (`0/64`) `[P]`; Critical-Strip Zig-Zag Obstruction ruling out positive tree-by-tree majorants for true-pole seeds `[V]` |
| `phase28/REPORT_FLAGCONE_PHASE28_CONVERGENCE.md`, `verify_flagcone_phase28.py/.log` | 28 | 6/6 | 59.54 s | Exact $\mathbb{Q}$ strong ellipticity $\sigma_2(L_0)(\xi) = +|\xi|^2 P_{14}$, Coulomb gauge propagation, quadratic Hitchin Bianchi, & all-order $\mathbb{Z}/\mathbb{Q}$ non-resonance for `Sing(3)(j=2)` `[P]`; full nonlinear Hitchin jet recursion through $n=12$ showing flat geometric plateau $\|\eta_n\|^{1/(n-1)} \approx 10.06$ ($R_0 \approx 0.3466$) `[V]` |
| `phase29/REPORT_FLAGCONE_PHASE29_CONVERGENCE.md`, `verify_flagcone_phase29.py/.log` | 29 | 7/7 | 45.41 s | Exact $\mathbb{Q}$ proof of $L_0 = \Delta_0$ & $\mathbb{Q}(i)$ Lopatinskii–Shapiro ellipticity ($\det B_6(\xi') = \frac{9}{16}|\xi'|^6$) `[P]`; pointwise nonlinear Hitchin Bianchi ($c_{\mathrm{Bianchi}}=1$) & Coulomb energy uniqueness ($\|\eta\|_{L^\infty}<2/5$) `[P]`; Hitchin holomorphicity radius $\rho_\Theta = 1/32$, $\mathrm{SO}(3)$ symmetry reduction, & Euler Green's bound $\le 3/4$ `[P]`; direct nonlinear BVP Picard solve to `6.81e-15` `[V]` |
| `phase30/REPORT_FLAGCONE_PHASE30_CONVERGENCE.md`, `verify_flagcone_phase30.py/.log` | 30 | 6/6 | 4.34 s | Exact $\mathbb{Q}$ homogeneous Weitzenböck/Casimir bound $L_0(0) \ge \frac{2}{3}C_2 - \frac{56}{3}$ `[P]`; exact $\mathbb{Q}(i)$ Hermitian $LDL^T$ closing all 4 low irreps $(0,0),(2,2),(6,0),(0,6)$ `[P]`; global $\mathbb{Q}$ zero-kernel $\ker(L_0,B_*)=\{0\}$ & zero-cokernel $\operatorname{coker}(L_0,B_*)=\{0\}$ across all $\mathrm{SO}(3)$-invariant $(p,q)$ `[P]`; independent general-$(p,q)$ curved-$F^6$ audit `[V]`. **Unconditionally closes `Q2-PDE` `[P]`.** |

## Quick Clean-Room Verification

```bash
cd phases26_30
sha256sum -c SHA256SUMS.txt

# Re-run the two unconditional Q2-PDE closure verifiers (Phases 29 & 30):
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 phase29/verify_flagcone_phase29.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 phase30/verify_flagcone_phase30.py
```
