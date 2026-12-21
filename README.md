# SAM-3: G₂ Flag-Cone Deformations

**Shawn Lee Dykes** · manuscript & notes CC-BY-4.0, code MIT (see `LICENSE`) · cite with `CITATION.cff`

- **Repository:** [https://github.com/mohawksd9sd-maker/sam3-g2-flagcone](https://github.com/mohawksd9sd-maker/sam3-g2-flagcone)
- **Zenodo Archive (Concept DOI, resolves to latest version):** [10.5281/zenodo.25094186](https://doi.org/10.5281/zenodo.25094186)
- **Manuscript (Phases 1–9, v1.3.0):** [`paper/PAPER_SAM3_FLAGCONE_CONVERGENCE.pdf`](paper/PAPER_SAM3_FLAGCONE_CONVERGENCE.pdf) · [Markdown](paper/PAPER_SAM3_FLAGCONE_CONVERGENCE.md) · [LaTeX](paper/PAPER_SAM3_FLAGCONE_CONVERGENCE.tex)
- **Verification Suite (Phases 1–9, 87/87 checks):** [`phases1_9/`](phases1_9/README.md)

## Abstract
We investigate the existence and convergence of $U(2)\times S_3$-invariant, non-cohomogeneity-one torsion-free $G_2$ deformations of the Bryant–Salamon cone $C(F) = (\mathbb{R}_+ \times F, dr^2 + r^2 g_F)$ over the homogeneous nearly Kähler flag manifold $F = \mathrm{SU}(3)/T^2$, seeded by the unique lowest positive-rate invariant mode $\eta_1 \in V_{(2,2)}$ with indicial exponent $\lambda_1 = (-7+\sqrt{129})/2 \approx 2.1789083458$.

Across a nine-phase analytical and computational study (`87/87` independent verification checks passed across eight standalone clean-room scripts in `phases1_9/`, in addition to the foundational `v1.0.0`–`v1.2.0` formal expansion and pytest suite), we establish four main results and map the exact remaining open frontier:

1. **All-Orders Formal Unobstructedness (`[P]` / `[V]`):** Exact symbolic normal ordering in $\mathbb{Q}(\sqrt{3})[\lambda]$ proves Theorem R and Theorem H across all $\mathrm{SU}(3)$ sectors $(p,q)$ simultaneously, eliminating external cone-theory assumptions and closing Open Problem 1. The formal pure-power-law series $\varphi = \varphi_C + \sum_{n=1}^{\infty} \varepsilon^n r^{n\lambda_1}\eta_n$ continues unconditionally to every order $n \ge 2$ with zero $\ln r$ terms and automatic Coulomb gauge $d^*_0\beta_n \equiv 0$.
2. **Smooth Local Existence on the Truncated Cone (`[P]` / `[V]`):** A strictly second-order, fixed-metric gauge-fixed quasilinear elliptic boundary-value problem on $M = (0,1]\times F$ with $\mathrm{SU}(3)$-transitive Lopatinskii–Shapiro ellipticity, exact nonlinear Bianchi closure, and an all-sectors zero-kernel proof yields smooth $U(2)\times S_3$-invariant torsion-free $G_2$ structures $\varphi(\varepsilon)$ on $(0, r_0]\times F$ via the Banach Implicit Function Theorem. Direct 35-component Chebyshev-collocation BVP solves ($j \le 6$) converge to residual $\|rF\| = 1.33 \times 10^{-14}$ at $\varepsilon = 0.02$ and reveal boundary-excited indicial modes ($|c_3(\varepsilon)| \propto \varepsilon^2$, plus $r^{3.6394}$), confirming that the truncated-cone solution is a trans-series.
3. **Exact Gevrey-1 Convergence & Conditional Nash–Moser Closure (`[P]` / `[V]`):** All five branches satisfy $\mathbb{Q}(\sqrt{129})$ Diophantine and Siegel–Pöschel bounds, $A^2(F)^{U(2)}$ is a Banach algebra, and the formal series satisfies exact Gevrey-1 (Borel-plane) convergence ($R_B > 0$). Under Hypothesis `(H)` on the linearized operator inverse, Nash–Moser–Zehnder iteration closes unconditionally.
4. **Exact Quasilinear Obstruction Map & Open Frontier (`[OPEN]`):** Unconditional literal Gevrey-0 convergence ($R_0 > 0$) / Hypothesis `(H)` and upgrading the truncated-cone contraction radius ($\varepsilon_0 \approx 0.03853$, currently using an explicit $C_{\mathrm{sob}} = 10$ assumption) to a certified `[P]` Sobolev bound remain open. No complete $G_2$ metric or compact conically singular $G_2$ manifold is claimed.

**Exposition & Foundational Notes.** For the foundational exposition, mode list, formal expansion through order 5, and companion $C(\mathbb{CP}^3)$ computation, see [`docs/00_exposition_motivation_methodology.md`](docs/00_exposition_motivation_methodology.md) through [`docs/13_convergence_and_small_divisors.md`](docs/13_convergence_and_small_divisors.md).

**Companion repositories.** This work is part of a unified study across the three nontrivial homogeneous nearly Kähler $G_2$ cones:
- $C(\mathrm{SU}(3)/T^2)$ (this repository, concept DOI `10.5281/zenodo.25094186`),
- $C(\mathbb{CP}^3)$: [`sam3-g2-cp3cone`](https://github.com/mohawksd9sd-maker/sam3-g2-cp3cone) (concept DOI `10.5281/zenodo.25108130`),
- $C(S^3 \times S^3)$: [`sam3-g2-s3s3cone`](https://github.com/mohawksd9sd-maker/sam3-g2-s3s3cone) (concept DOI `10.5281/zenodo.25108820`).

## What is proven, what is verified, what is open
Full status ledger: [`paper/PAPER_SAM3_FLAGCONE_CONVERGENCE.md`](paper/PAPER_SAM3_FLAGCONE_CONVERGENCE.md) and `docs/12_status_and_open_problems.md`.

**Proved (`[P]`)**
- Uniqueness of the $U(2)\times S_3$-invariant mode $\eta_1 \in V_{(2,2)}$ at $\lambda_1 = (-7+\sqrt{129})/2$, non-nearly-Kähler and exact cohomogeneity 3 (doc 03, doc 10, Phase 5).
- All-orders formal unobstructedness (Open Problem 1 closed): exact $\mathbb{Q}(\sqrt{3})[\lambda]$ normal ordering proving Theorem R & Theorem H for all $(p,q)$, exact pointwise Bianchi identity, and automatic Coulomb gauge (Phase 1, notes 170–171).
- Smooth local existence framework on $(0, r_0]\times F$ via gauge-fixed quasilinear elliptic BVP, $\mathrm{SU}(3)$-transitive Lopatinskii–Shapiro ellipticity, and all-sectors zero-kernel proof (Phase 5).
- All-5-branches $\mathbb{Q}(\sqrt{129})$ Diophantine and Siegel–Pöschel bounds, $A^2(F)^{U(2)}$ Banach algebra, **exact Gevrey-1 convergence ($R_B > 0$)**, conditional Nash–Moser–Zehnder closure under Hypothesis `(H)`, and finite-$J$ IFT shooting (Phases 6–8).

**Verified (`[V]`)**
- 35-component nonlinear recursion through $N = 26$ across the $(25, 28)$ resonance ($\mathrm{gap} = 0.00505$), differentiated $d\Theta$ residuals, and 99.36% all-degrees dynamical cancellation (Phases 3–4).
- Direct 35-component coupled nonlinear Hitchin BVP solve ($j \le 6$, $\|rF\| = 1.33 \times 10^{-14}$ at $\varepsilon = 0.02$) with trans-series boundary modes, and uniform Green's bounds ($\varepsilon_0 \approx 0.03853$ with explicit $C_{\mathrm{sob}} = 10$ caveat) (Phase 9).
- All `87/87` checks across the 8 standalone clean-room scripts in `phases1_9/`, plus the full foundational pytest suite in `tests/` (orders 2–8, validated interval-arithmetic gauge bounds, and companion $C(\mathbb{CP}^3)$ order-13 resonance).

**Open (`[OPEN]`)**
- Unconditional literal Gevrey-0 convergence ($R_0 > 0$) / Hypothesis `(H)` for the pure power-law series.
- Upgrading the truncated-cone contraction radius $\varepsilon_0$ from `[V]` (assumed $C_{\mathrm{sob}} = 10$) to a certified `[P]` Sobolev bound.
- Existence of any complete or compact conically singular $G_2$ manifold modelled on $C(F)$ with this leading term.

## Repository layout
| Path | Contents |
|---|---|
| `paper/` | Phases 1–9 manuscript (`PAPER_SAM3_FLAGCONE_CONVERGENCE.pdf`, `.tex`, `.md`) |
| `phases1_9/` | Audited Phases 1–9 reports, 8 standalone clean-room verification scripts, C helper, logs, and `SHA256SUMS.txt` (`87/87` checks) |
| `SHA256SUMS.txt` | Top-level SHA-256 manifest for `paper/` and `phases1_9/` |
| `docs/` | Foundational exposition and mathematical write-up (00–13) |
| `notes/` | Self-contained proof notes 169–171 |
| `convergence/` | Earlier Phases 1–4 working record archived in `v1.2.0` |
| `code/` | Foundational computation code, one folder per topic |
| `checks/`, `results/` | Finite-check code at $k\lambda_1$ and for notes 170–171, with JSON outputs and logs |
| `vendor/` | Trimmed code copies imported by `checks/` |
| `tests/` | Pytest suite reproducing the foundational results |
| `references.bib` | References (DOIs checked) |

## How to run the checks
Python 3.13 was used.
```bash
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
OMP_NUM_THREADS=2 .venv/bin/python -m pytest -q          # foundational test suite, about 1–2 minutes
sha256sum -c SHA256SUMS.txt                              # verify paper/ and phases1_9/ checksums
```
To run the standalone Phases 1–9 verification scripts, see `phases1_9/README.md`. Optional: `.venv/bin/pip install python-flint` enables `checks/certify_gauge.py` (skipped if absent).
