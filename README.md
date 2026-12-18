# SAM-3: G₂ Flag-Cone Deformations

**Shawn Dykes** · notes CC-BY-4.0, code MIT (see `LICENSE`) · cite with `CITATION.cff`

## Abstract
We identify a U(2)-invariant, non-cohomogeneity-one deformation mode of the flag cone C(SU(3)/T²) with indicial root (−7+√129)/2. Its formal power series at the tip of the cone is computed directly through order 5; non-resonance is proven at every order k ≥ 2, and the remaining two finite checks pass numerically through order 8.

The setting is the G₂ cone C(F) = (ℝ₊ × F, dr² + r²g) over the flag manifold F = SU(3)/T² with its homogeneous nearly Kähler structure. We list the homogeneous closed and coclosed deformations of the cone's G₂ structure by rate, pick one direction by a symmetry rule (U(2)-invariant, invariant under the permutation symmetry S₃, lowest positive rate), and solve the torsion-free equations for it as a formal power series in r at the tip. The series is solved with pure powers of r through order 5. A general framework then reduces each higher order to three finite linear-algebra checks. The first check, non-resonance, is proven for every order k ≥ 2: the link spectrum is derived in closed form in every sector (note 170), using an operator identity (Y) that is proven exactly by a symbolic normal-ordering computation (note 171), together with cited cone-theory steps of Karigiannis–Lotay. The other two checks (full rank of the G₂ rows of family (c), and invertibility of the gauge operator) pass numerically for orders 2 through 8, so the formal series is unobstructed through order 8 within the framework tested. The tightest gauge sectors were additionally checked with a validated interval-arithmetic invertibility bound on the computed operator. The mode is not among the known nearly Kähler deformations (Moroianu–Nagy–Semmelmann, Foscolo) and is not tangent to any cohomogeneity-one family. A companion computation on the cone over CP³ tests the same machinery, including a resonance at order 13 that was predicted in advance and found.

**Exposition & Methodology (start here).** For a self-contained exposition of the geometric motivation, significance, detailed methodology, and connection to the convergence programme, see [`docs/00_exposition_motivation_methodology.md`](docs/00_exposition_motivation_methodology.md) and [`docs/13_convergence_and_small_divisors.md`](docs/13_convergence_and_small_divisors.md).

**Companion repositories.** This work is part of a unified study across the three nontrivial homogeneous nearly Kähler $G_2$ cones:
- $C(\mathrm{SU}(3)/T^2)$ (this repository, concept DOI `10.5281/zenodo.25094186`),
- $C(\mathbb{CP}^3)$: [`sam3-g2-cp3cone`](https://github.com/mohawksd9sd-maker/sam3-g2-cp3cone) (concept DOI `10.5281/zenodo.25108130`),
- $C(S^3 \times S^3)$ (including the Phase 4 convergence & Route B study): [`sam3-g2-s3s3cone`](https://github.com/mohawksd9sd-maker/sam3-g2-s3s3cone) v1.1.0 (DOI `10.5281/zenodo.25254812`).

**Convergence working record (Phases 1–4).** The full working record of the convergence investigation — the Phase 1 and Phase 2 reports, the Phase 3 report with its scripts, results and logs, and the Phase 4 report with its scripts, per-level results for N = 2 to 23 and Route B results — is in [`convergence/`](convergence/README.md). Convergence remains open (neither proved nor refuted).

**Scope.** Everything here concerns a formal expansion at the tip of the cone and preliminary convergence diagnostics. Convergence of the formal series remains open (neither proved nor refuted), and no complete $G_2$ metric or conically singular $G_2$ manifold is constructed or claimed. A negative or unfinished result means "not found within the framework tested".

## What is proven, what is computed, what is open
Full list with references: `docs/12_status_and_open_problems.md`.

**Proven** (arguments written out)
- The symmetry rule selects exactly one direction, the mode η₁ in the SU(3) representation (2,2) at rate λ₁ = (−7+√129)/2 ≈ 2.1789, the root of (λ+3)(λ+4) = 32 (doc 03).
- η₁ is not a nearly Kähler deformation and is not tangent to any cohomogeneity-one family (doc 10).
- Foscolo's second-order obstruction of the rate-0 nearly Kähler directions, reproduced (doc 04).
- A Kronecker log lemma, a G₂ identity showing one family of equations is automatic, and a conditional all-orders theorem (doc 06); exact closure of the SU(3)-invariant part of the source at every order (doc 07); the counting hypothesis at generic weight on nearly Kähler cones, using the Karigiannis–Lotay description of the generic kernel (doc 08).
- Sectors (p,q) with p ≠ q are never reached; 16n² + 9 = 129m² has no integer solutions; in every sector the link spectrum splits into three branches, two of which are derived in closed form and never meet kλ₁ for k ≥ 2 (doc 09, from note 170).
- Identity (Y), S₋² = c + 4 on the remaining branch, follows from the operator identity (S+2)² = Cas + 4 − dd* − J dd* J⁻¹ on 1-forms of SU(3)/T², proven exactly by symbolic normal ordering (note 171, `checks/identity171.py`). Hence **non-resonance (check 1) holds for every k ≥ 2**, given the cited Karigiannis–Lotay cone-theory steps listed in note 170.

**Computed** (numerical, with controls and cross-checks)
- The mode list of C(F) below rate 4.33 (doc 02).
- The formal expansion of η₁ through order 5, including an extended-precision rerun of order 5 (doc 05).
- Checks 2 and 3 (family (c) rank, gauge invertibility) at λ = kλ₁ for k = 2…8 in every reached sector, so the series is unobstructed through order 8 within the framework tested (doc 09; notes 169, 171). Smallest relative singular values: family (c) 0.845, gauge 0.0031 (k = 8, sector (10,10)).
- The tightest gauge sectors, k = 7 (8,8) and k = 8 (9,9), (10,10), numerically checked with a validated interval-arithmetic bound on the computed operator: σ_min ≥ 0.627, ≥ 0.289 and ≥ 0.297 (note 171 §5; `checks/certify_gauge.py`). This bound is rigorous for the matrices as computed in floating point; it is not a proof for the exact operator.
- Identity (Y) also reproduces the full link spectra with multiplicities in 26 sectors, and a sector-by-sector realisation of the note-171 operators agrees in 6 sectors (notes 170, 171).
- On C(CP³): the rate-1 mode through order 5, the root formula (λ+3)(λ+4) = Casimir, and the order-13 resonance in (4,8), predicted and found (doc 11).

**Open**
- Checks 2 and 3 for k ≥ 9, and a proof of them for all k (they are numerical for k ≤ 8). Unobstructedness at every order is conditional on these two checks.
- Convergence of the formal series (see `docs/13_convergence_and_small_divisors.md` for the flag-cone small-divisor scan to j ≤ 10⁷ and the companion `sam3-g2-s3s3cone` v1.1.0 Phase 4 / Route B reduction to Lemmas A, NB, K); existence of any conically singular G₂ manifold modelled on C(F) with this leading term.
- The other modes in the list, and several modes together.
- Expert confirmation of the points flagged in doc 04 §3, doc 08 §8 and doc 10 §3.

## Contents
| path | what |
|---|---|
| `docs/00` | self-contained exposition: motivation, significance, detailed methodology, and convergence connection |
| `docs/01`–`docs/12` | the write-up, in reading order; `docs/PROVENANCE.md` maps each doc to the original working notes |
| `docs/13` | convergence programme: flag-cone small-divisor scan (j ≤ 10⁷) and companion C(S³×S³) Phase 4 / Route B status |
| `notes/` | working notes with full tables: 169 (finite checks at kλ₁, k = 2…8), 170 (closed-form link spectra in every sector), 171 (exact proof of identity (Y); checks 2–3 at k = 7, 8; validated bound for the tightest gauge sectors). Their numbering continues the original working notes (up to 168), which `docs/` rewrites; see `docs/PROVENANCE.md` |
| `code/` | computation code, one folder per topic (module names kept from the working notes so stored results stay consistent) |
| `checks/`, `results/` | the finite-check code at kλ₁ and for notes 170–171, with JSON outputs and logs |
| `vendor/` | the code copies that `checks/` imports (trimmed to those modules; comments and paths cleaned, computations unchanged; see `vendor/README.md`) |
| `tests/` | pytest checks reproducing the stated results |
| `references.bib` | references (DOIs checked) |

## How to run the checks
Python 3.13 was used.
```
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
OMP_NUM_THREADS=2 .venv/bin/python -m pytest -q          # full test suite, about 1–2 minutes
.venv/bin/python -c "import sys; sys.path.insert(0,'checks'); import kcheck; print(kcheck.run(2, save=False)['all_pass'])"   # finite checks at 2λ₁, about 2 min, writes nothing
.venv/bin/python checks/closed170.py 12 7                # closed-form spectra comparison (note 170), 68 sectors: (j,j) for j ≤ 12 and (p,q), p ≠ q, p,q ≤ 7; about 2 min; rewrites results/closed170.json
.venv/bin/python checks/identity171.py                   # exact proof of identity (Y) (note 171), under a second
.venv/bin/python checks/validate171.py                   # sector realisation of the note-171 operators; rewrites results/validate171.json
```
Optional: `.venv/bin/pip install python-flint` and then `.venv/bin/python checks/certify_gauge.py` reproduces the validated interval-arithmetic bounds in `results/certify_gauge.json` (about half a minute); its test is skipped if python-flint is not installed.
`python checks/kcheck.py k` runs the same checks and overwrites `results/k{k}.json` with a fresh run.
Larger k (`checks/kcheck.py 3` … `6`) take longer; their stored outputs are in `results/`. Some tests compare against stored outputs in `code/*/` rather than recomputing the most expensive runs; the test files say which.
