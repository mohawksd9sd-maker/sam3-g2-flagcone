# SAM-3 Flag-Cone Convergence & Gevrey-1 / BVP Suite (Phases 1–9)

This directory contains the audited, clean-room verification suite supporting the manuscript in `../paper/PAPER_SAM3_FLAGCONE_CONVERGENCE.pdf` (`.md`, `.tex`).

Across **Phases 1–9**, **87/87 independent verification checks** pass across **8 standalone Python scripts** (plus one C helper for incremental $\Theta$-expansion in Phase 4). Every claim follows the strict status convention: `[P]` rigorously proved, `[V]` verified symbolically/numerically with negative controls, `[REFUTED]` rigorously ruled out, and `[OPEN]` genuinely open.

## Directory Layout

| Path | Phase | Checks | Summary |
|---|---:|---:|---|
| `REPORT_FLAGCONE_CONVERGENCE.md`, `verify_flagcone_convergence.py/.log` | 1 | 11/11 | Exact $\mathbb{Q}(\sqrt{3})[\lambda]$ normal ordering proving Theorem R & Theorem H for all $(p,q)$ (closes Open Problem 1); exact pointwise Bianchi & automatic Coulomb gauge |
| `REPORT_FLAGCONE_PHASE3_CONVERGENCE.md`, `verify_flagcone_phase3.py/.log` | 3 | 12/12 | Direct 35-component nonlinear recursion through $N = 10$; 5-branch $\mathbb{Q}(\sqrt{129})$ Diophantine scan; 99.36% dynamical cancellation |
| `phase4/REPORT_FLAGCONE_PHASE4_CONVERGENCE.md`, `phase4/verify_flagcone_phase4.py/.log`, `phase4/incremental_theta.c` | 4 | 10/10 | Extended 35-component recursion through $N = 26$ across the $(25, 28)$ resonance ($\mathrm{gap} = 0.00505$); differentiated $d\Theta$ residual checks |
| `phase5/REPORT_FLAGCONE_PHASE5_CONVERGENCE.md`, `phase5/verify_flagcone_phase5.py/.log` | 5 | 12/12 | Smooth local existence on $(0, r_0] \times F$ via fixed-metric gauge-fixed quasilinear elliptic BVP, $\mathrm{SU}(3)$-transitive Lopatinskii–Shapiro ellipticity, all-sectors zero-kernel proof, and exact cohomogeneity 3 |
| `phases6_7/REPORT_FLAGCONE_PHASE6_CONVERGENCE.md`, `phases6_7/verify_flagcone_phase6.py/.log` | 6 | 9/9 | All-5-branches Siegel–Pöschel Diophantine bounds, $A^2(F)^{U(2)}$ Banach algebra, and **exact Gevrey-1 convergence ($R_B > 0$)** |
| `phases6_7/REPORT_FLAGCONE_PHASE7_CONVERGENCE.md`, `phases6_7/verify_flagcone_phase7.py/.log` | 7 | 10/10 | Exact quasilinear obstruction map; conditional Nash–Moser–Zehnder closure under Hypothesis `(H)` |
| `phase8/REPORT_FLAGCONE_PHASE8_CONVERGENCE.md`, `phase8/verify_flagcone_phase8.py/.log` | 8 | 12/12 | Finite-$J$ IFT shooting; honest boundary between `[P]` Gevrey-1 / conditional Nash–Moser and `[OPEN]` unconditional Gevrey-0 ($R_0 > 0$) |
| `phase9/REPORT_FLAGCONE_PHASE9_CONVERGENCE.md`, `phase9/verify_flagcone_phase9.py/.log` | 9 | 11/11 | Direct 35-component coupled nonlinear Hitchin BVP solve ($j \le 6$, $\|rF\| = 1.33 \times 10^{-14}$ at $\varepsilon = 0.02$), trans-series boundary modes, and uniform Green's operator bounds ($\varepsilon_0 \approx 0.03853$ with explicit $C_{\mathrm{sob}} = 10$ caveat) |

## Checksum Verification

```bash
cd phases1_9
sha256sum -c SHA256SUMS.txt
```
