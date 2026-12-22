# SAM-3: G₂ Flag-Cone Deformations

**Shawn Lee Dykes** · manuscript & notes CC-BY-4.0, code MIT (see `LICENSE`) · cite with `CITATION.cff`

- **Repository:** [https://github.com/mohawksd9sd-maker/sam3-g2-flagcone](https://github.com/mohawksd9sd-maker/sam3-g2-flagcone)
- **Zenodo Archive (Concept DOI, resolves to latest version):** [10.5281/zenodo.25094186](https://doi.org/10.5281/zenodo.25094186)
- **v1.4.0 Manuscript (`Q2-PDE` Unconditional Closure, Phases 26–30):** [`docs/14_q2_pde_convergence_phases26_to_30.pdf`](docs/14_q2_pde_convergence_phases26_to_30.pdf) · [Markdown](docs/14_q2_pde_convergence_phases26_to_30.md)
- **v1.4.0 Verification Suite (Phases 26–30, 30/30 checks):** [`phases26_30/`](phases26_30/README.md)
- **v1.3.0 Manuscript (Phases 1–9):** [`paper/PAPER_SAM3_FLAGCONE_CONVERGENCE.pdf`](paper/PAPER_SAM3_FLAGCONE_CONVERGENCE.pdf) · [Markdown](paper/PAPER_SAM3_FLAGCONE_CONVERGENCE.md) · [LaTeX](paper/PAPER_SAM3_FLAGCONE_CONVERGENCE.tex)
- **v1.3.0 Verification Suite (Phases 1–9, 87/87 checks):** [`phases1_9/`](phases1_9/README.md)

## Abstract
We prove **unconditionally (`[P]`, zero numerical dependencies, zero open holes)** the local real-analytic existence of a genuine, non-cohomogeneity-one, one-parameter family of conically singular torsion-free $G_2$ structures on the truncated Bryant–Salamon Flag Cone $C_1 = (0, 1) \times \mathrm{SU}(3)/T^2$, asymptotic at the cone tip to the unique lowest positive-rate irrational indicial mode $\eta_1 \in V_{(2,2)}^{\mathrm{SO}(3)}$ with exponent $\mu_{\eta,1} = \lambda_1 = (-7 + \sqrt{129})/2 \approx 2.1789083458$:
$$\phi(\varepsilon) = \phi_0 + \varepsilon r^{\mu_{\eta,1}} \eta_1 + d u_{\mathrm{rem}}(\varepsilon), \qquad u_{\mathrm{rem}}(\varepsilon) \in H^5_{7/2}(C_1; \Lambda^2_{14})^{\mathrm{SO}(3)}, \qquad |\varepsilon| < \varepsilon_0,$$
satisfying $d\phi(\varepsilon) = 0$, $d\Theta(\phi(\varepsilon)) = 0$, Coulomb gauge $d^*_0 u_{\mathrm{rem}}(\varepsilon) = 0$ identically on $C_1$, and $|d u_{\mathrm{rem}}(\varepsilon)| = O(r^{5/2}) = o(r^{\mu_{\eta,1}})$ as $r \to 0^+$.

Building on the foundational `v1.0.0`–`v1.3.0` study (Phases 1–9, `87/87` checks in `phases1_9/`, plus the `88 passed, 1 skipped` legacy pytest suite), **Phases 26–30** (`30/30` clean-room checks in `phases26_30/`, with every `[P]` check executed over pure exact $\mathbb{Z} / \mathbb{Q} / \mathbb{Q}(i)$ arithmetic and zero floating-point tolerances) establish the following results with complete scope transparency:

1. **Unconditional Closure of `Q2-PDE` (`[P]`, Phases 28–30):**
   - Exact $\mathbb{Q}$ strong ellipticity $L_0 = \Delta_0$ on $\Lambda^2_{14}$ ($\sigma_2(L_0)(\xi) = +|\xi|^2 P_{14}$) and exact $\mathbb{Q}(i)$ Lopatinskii–Shapiro ellipticity of $B(u) = (P_{V_8}(u), (d^*_0 u)_t)$ ($\det B_6(\xi') = \frac{9}{16}|\xi'|^6 > 0$).
   - Exact $\mathbb{Q}$ pointwise nonlinear Hitchin Bianchi identity $(\iota_X \phi) \wedge d\Theta(\phi) \equiv 0$ ($c_{\mathrm{Bianchi}} = 1$) and Coulomb energy uniqueness forcing $d^*_0 u_{\mathrm{rem}} \equiv 0$ and $d\Theta(\phi) \equiv 0$ for $\|\eta\|_{L^\infty} < 2/5$.
   - Exact $\mathbb{Z}/\mathbb{Q}$ Hitchin holomorphicity radius $\rho_\Theta = 1/32$, $\mathrm{SO}(3) \subset \mathrm{SU}(3)$ symmetry reduction killing $j = 1$ ($V(1,1)^{\mathrm{SO}(3)} = 0$), and uniform radial Euler Green's bound $\le 3/4$.
   - Universal exact $\mathbb{Q}$ homogeneous Weitzenböck/Casimir bound $L_0(0) \ge \frac{2}{3} C_2(p, q) - \frac{56}{3}$ closing global non-indiciality of $\nu = 7/2$ for all $C_2 \ge 96$ (gap $\ge 187/12$), pure $\mathbb{Q}(i)$ Hermitian $LDL^T$ closing all four low irreps $(0,0), (2,2), (6,0), (0,6)$, and pure $\mathbb{Z}/\mathbb{Q}$ Dirichlet-to-Neumann/commutator bounds proving $\ker(L_0, B_*) = \{0\}$ and $\operatorname{coker}(L_0, B_*) = \{0\}$ across every $\mathrm{SO}(3)$-invariant $(p, q)$.
   - Closure via Lockhart–McOwen Fredholm isomorphism and the Banach-space Holomorphic Implicit Function Theorem on $H^5_{7/2}(C_1; \Lambda^2_{14})^{\mathrm{SO}(3)}$.
2. **Exact Algebraic Obstructions & All-Order Non-Resonance (`[P]` / `[V]`, Phases 26–28):**
   - Exact $\mathbb{Q}$ 13,720-equation polynomial factorization closing $P_7$ and Upper-3 at $O(1)$ (`[P]`), Defect-Monotone Binomial Tree Majorant Theorem ($R_0 \ge 1/216$ for above-strip seeds $\mu_0 \ge 2j_0$, `[P]`), $\Delta = 0$ stretched-weight symbol annihilation (`0/64`, `[P]`), and the Critical-Strip Zig-Zag Obstruction ruling out positive tree-by-tree majorants for true-pole seeds (`[V]`).
   - All-order exact non-resonance over $\mathbb{Z}$ for `Sing(3)(j = 2)` across all $n \ge 2$, $j \ge 0$, and all 8 branches (`[P]`), plus full nonlinear Hitchin jet recursion through $n = 12$ showing a flat geometric plateau $\|\eta_n\|^{1/(n-1)} \approx 10.06$ ($R_0 \approx 0.3466$, `[V]`).
3. **Honest Open Frontier & Local Scope (`[OPEN]`):**
   - **`Q2-Pure-Series`** (convergence of the pure $r^{n\mu_{\eta,1}}$ power-law series with zero boundary modes) remains honestly **`[OPEN]`** despite strong `[V]` support through $n = 12$.
   - All results are **local near the cone tip** on $C_1 = (0, 1) \times \mathrm{SU}(3)/T^2$: **no complete $G_2$ metric, compact conically singular $G_2$ manifold, or gluing construction is claimed**.

**Companion repositories.** This work is part of a unified study across the three nontrivial homogeneous nearly Kähler $G_2$ cones:
- $C(\mathrm{SU}(3)/T^2)$ (this repository, concept DOI `10.5281/zenodo.25094186`),
- $C(\mathbb{CP}^3)$: [`sam3-g2-cp3cone`](https://github.com/mohawksd9sd-maker/sam3-g2-cp3cone) (concept DOI `10.5281/zenodo.25108130`),
- $C(S^3 \times S^3)$: [`sam3-g2-s3s3cone`](https://github.com/mohawksd9sd-maker/sam3-g2-s3s3cone) (concept DOI `10.5281/zenodo.25108820`).

## What is proven, what is verified, what is open
Full status ledger: [`docs/14_q2_pde_convergence_phases26_to_30.md`](docs/14_q2_pde_convergence_phases26_to_30.md), [`paper/PAPER_SAM3_FLAGCONE_CONVERGENCE.md`](paper/PAPER_SAM3_FLAGCONE_CONVERGENCE.md), and `docs/12_status_and_open_problems.md`.

**Proved (`[P]`)**
- **`Q2-PDE` (100% unconditional, Phases 28–30):** Local real-analytic existence of a one-parameter family of conically singular torsion-free $G_2$ structures $\phi(\varepsilon) = \phi_0 + \varepsilon r^{\mu_{\eta,1}} \eta_1 + d u_{\mathrm{rem}}(\varepsilon)$ on $C_1 = (0, 1) \times \mathrm{SU}(3)/T^2$ with $u_{\mathrm{rem}}(\varepsilon) \in H^5_{7/2}(C_1; \Lambda^2_{14})^{\mathrm{SO}(3)}$ and exact Coulomb gauge $d^*_0 u_{\mathrm{rem}} \equiv 0$, proved over pure exact $\mathbb{Z}/\mathbb{Q}/\mathbb{Q}(i)$ arithmetic with zero `[V]` dependencies.
- All-orders formal unobstructedness and exact non-resonance across all $n \ge 2$, $j \ge 0$, and all 8 branches (Phases 1 & 28).
- Exact $\mathbb{Q}$ 13,720-equation $P_7$/Upper-3 factorization, $\Delta = 0$ stretched-weight symbol annihilation (`0/64`), Defect-Monotone Tree Majorant for $\mu_0 \ge 2j_0$, exact Gevrey-1 convergence ($R_B > 0$), and conditional Nash–Moser–Zehnder closure (Phases 6–8, 26–27).

**Verified (`[V]`)**
- Full exact nonlinear Hitchin jet recursion through $n = 12$ ($j = 0..24$) showing flat geometric plateau $\|\eta_n\|^{1/(n-1)} \approx 10.06$ ($R_0 \approx 0.3466$, PDE residual $\le 4.63 \times 10^{-12}$, $P_7$ Bianchi residual $\le 1.67 \times 10^{-13}$) (Phase 28).
- Direct nonlinear truncated-cone BVP Picard solve on $C_1$ converging in 6 steps to `6.81e-15` (Phase 29), and independent general-$(p, q)$ curved-$F^6$ GT $\mathrm{SU}(3)$ spectral/boundary-matrix audit across $(0,0), (2,2), (6,0), (0,6), (4,4), (8,2), (2,8)$ (Phase 30).
- All `30/30` checks in `phases26_30/`, all `87/87` checks in `phases1_9/`, and the foundational `pytest` suite in `tests/` (`88 passed, 1 skipped`).

**Open (`[OPEN]`)**
- **`Q2-Pure-Series`:** Analytic proof of convergence for the pure power-law series $\sum_{n \ge 1} r^{n\mu_{\eta,1}} \eta_n$ with zero boundary modes.
- Existence of any complete or compact conically singular $G_2$ manifold modelled on $C(F)$ with this leading term (out of scope; no global/compact claim is made).

## Repository layout
| Path | Contents |
|---|---|
| `docs/14_q2_pde_convergence_phases26_to_30.{pdf,md}` | **v1.4.0** publication manuscript proving `Q2-PDE` unconditionally `[P]` (Phases 26–30) |
| `phases26_30/` | **v1.4.0** clean-room verification suite, reports, logs, and `SHA256SUMS.txt` (`30/30` checks; pure $\mathbb{Z}/\mathbb{Q}/\mathbb{Q}(i)$ for all `[P]`) |
| `paper/` | `v1.3.0` Phases 1–9 manuscript (`PAPER_SAM3_FLAGCONE_CONVERGENCE.pdf`, `.tex`, `.md`) |
| `phases1_9/` | `v1.3.0` Phases 1–9 reports, 8 standalone clean-room verification scripts, C helper, logs, and `SHA256SUMS.txt` (`87/87` checks) |
| `SHA256SUMS.txt` | Top-level SHA-256 manifest for `docs/14_...`, `phases26_30/`, `paper/`, and `phases1_9/` |
| `docs/` | Foundational exposition and mathematical write-up (00–14) and `PROVENANCE.md` |
| `notes/` | Self-contained proof notes 169–171 |
| `convergence/` | Earlier Phases 1–4 working record archived in `v1.2.0` |
| `code/`, `checks/`, `results/`, `vendor/`, `tests/` | Foundational computation code, finite checks, and pytest suite |
| `references.bib` | References (DOIs checked) |

## How to run the checks
Python 3.12 / 3.13 was used.
```bash
# Verify SHA-256 checksums across v1.3.0 and v1.4.0 artifacts
sha256sum -c SHA256SUMS.txt

# Run the unconditional Q2-PDE closure verifiers (Phases 29 & 30, pure Python stdlib + numpy)
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 phases26_30/phase29/verify_flagcone_phase29.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 phases26_30/phase30/verify_flagcone_phase30.py

# Run the foundational pytest suite
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
OMP_NUM_THREADS=1 .venv/bin/python -m pytest -q          # 88 passed, 1 skipped
```
