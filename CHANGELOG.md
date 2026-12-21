# Changelog

## 1.3.0 — 21 Dec 2026
Phases 1–9 manuscript and clean-room verification suite (Shawn Lee Dykes, SAM-3). All v1.0.0–v1.2.0 proofs, code, results, and tests preserved unchanged.
- Added `paper/`: complete 13-page manuscript `PAPER_SAM3_FLAGCONE_CONVERGENCE.pdf` (with matching `.tex` and `.md` sources) synthesizing Phases 1–9 with a strict `[P]` / `[V]` / `[REFUTED]` / `[OPEN]` status ledger.
- Added `phases1_9/`: all audited Phase 1, 3, 4, 5, 6, 7, 8, and 9 reports (with cleaned Phase 6–8 reports), 8 standalone clean-room verification scripts (`87/87` checks passed), the Phase 4 C helper `incremental_theta.c`, full verification logs, `phases1_9/README.md`, and `phases1_9/SHA256SUMS.txt`.
- Key results archived:
  - `[P]` All-orders formal unobstructedness (Open Problem 1 closed via exact $\mathbb{Q}(\sqrt{3})[\lambda]$ normal ordering), exact pointwise Bianchi & automatic Coulomb gauge, smooth local existence framework on $(0, r_0]\times F$, exact cohomogeneity 3, all-5-branches $\mathbb{Q}(\sqrt{129})$ Diophantine & Siegel–Pöschel bounds, $A^2(F)^{U(2)}$ Banach algebra, exact Gevrey-1 convergence ($R_B > 0$), conditional Nash–Moser–Zehnder closure under Hypothesis `(H)`, and finite-$J$ IFT shooting.
  - `[V]` 35-component recursion through $N = 26$ across the $(25, 28)$ resonance ($\mathrm{gap} = 0.00505$), differentiated $d\Theta$ residuals, 99.36% dynamical cancellation, direct 35-component nonlinear Hitchin BVP solve ($j \le 6$, $\|rF\| = 1.33 \times 10^{-14}$ at $\varepsilon = 0.02$) showing trans-series boundary modes, and uniform Green's bounds ($\varepsilon_0 \approx 0.03853$ with explicit $C_{\mathrm{sob}} = 10$ caveat).
  - `[OPEN]` Unconditional Gevrey-0 convergence ($R_0 > 0$) / Hypothesis `(H)` and upgrading $\varepsilon_0$ to a certified `[P]` Sobolev bound remain explicitly open.
- Added top-level `SHA256SUMS.txt` and updated `README.md`, `CITATION.cff`, and `.zenodo.json`.

## 1.2.0 — 18 Dec 2026
Convergence working record archive (Shawn Lee Dykes, SAM-3).
- Added `convergence/` working record (Phases 1–4 reports, scripts, Phase 3 results and logs, per-level results $N = 2..23$, Route B results) and updated `docs/13_convergence_and_small_divisors.md` and `README.md`.

## 1.1.0 — 18 Dec 2026
Exposition, methodology, and convergence connection (Shawn Lee Dykes, SAM-3). No change to the proven or computed results of 1.0.0.
- Added `docs/00_exposition_motivation_methodology.md`: comprehensive, self-contained exposition covering geometric motivation (CS $G_2$ manifolds, Karigiannis–Lotay deformation theory, homogeneous nearly Kähler cones), significance of the non-cohomogeneity-one mode $\eta_1$ at $\lambda_1 = (-7+\sqrt{129})/2$, detailed methodology, and connection to the convergence programme.
- Added `docs/13_convergence_and_small_divisors.md`: records the Phase 3 flag-cone small-divisor scan to $j \le 10^7$ ($\min \mathrm{dist} = 4.8429 \times 10^{-8}$ at $j = 1{,}786{,}683$, $\min j\cdot\mathrm{dist} = 0.0865$) and links the companion $C(S^3 \times S^3)$ Phase 3–4 convergence study (`sam3-g2-s3s3cone` v1.1.0, DOI `10.5281/zenodo.25254812`), where Route B is reduced to Lemmas A, NB, and K while convergence remains open.
- Updated `README.md`, `docs/12_status_and_open_problems.md`, `CITATION.cff`, and `.zenodo.json` (additive; all v1.0.0 proofs, code, results, and tests preserved unchanged).

## 1.0.0 — 11 Dec 2026
First release (Shawn Lee Dykes, SAM-3).
- Unique $\mathrm{U}(2)$-invariant, $S_3$-even mode $\eta_1$ in $(2,2)$ at $\lambda_1 = (-7+\sqrt{129})/2$; formal expansion through order 5; all-orders non-resonance via Identity (Y) (note 171); finite checks 2 and 3 passing numerically through order 8 with validated interval-arithmetic bounds on the tightest gauge sectors.
