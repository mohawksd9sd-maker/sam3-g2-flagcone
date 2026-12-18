# Changelog

## 1.1.0 — 18 Dec 2026
Exposition, methodology, and convergence connection (Shawn Lee Dykes, SAM-3). No change to the proven or computed results of 1.0.0.
- Added `docs/00_exposition_motivation_methodology.md`: comprehensive, self-contained exposition covering geometric motivation (CS $G_2$ manifolds, Karigiannis–Lotay deformation theory, homogeneous nearly Kähler cones), significance of the non-cohomogeneity-one mode $\eta_1$ at $\lambda_1 = (-7+\sqrt{129})/2$, detailed methodology, and connection to the convergence programme.
- Added `docs/13_convergence_and_small_divisors.md`: records the Phase 3 flag-cone small-divisor scan to $j \le 10^7$ ($\min \mathrm{dist} = 4.8429 \times 10^{-8}$ at $j = 1{,}786{,}683$, $\min j\cdot\mathrm{dist} = 0.0865$) and links the companion $C(S^3 \times S^3)$ Phase 3–4 convergence study (`sam3-g2-s3s3cone` v1.1.0, DOI `10.5281/zenodo.25254812`), where Route B is reduced to Lemmas A, NB, and K while convergence remains open.
- Updated `README.md`, `docs/12_status_and_open_problems.md`, `CITATION.cff`, and `.zenodo.json` (additive; all v1.0.0 proofs, code, results, and tests preserved unchanged).

## 1.0.0 — 11 Dec 2026
First release (Shawn Lee Dykes, SAM-3).
- Unique $\mathrm{U}(2)$-invariant, $S_3$-even mode $\eta_1$ in $(2,2)$ at $\lambda_1 = (-7+\sqrt{129})/2$; formal expansion through order 5; all-orders non-resonance via Identity (Y) (note 171); finite checks 2 and 3 passing numerically through order 8 with validated interval-arithmetic bounds on the tightest gauge sectors.
