> **v1.4.0 Update (December 21, 2026):** **`Q2-PDE`** (local real-analytic existence of a conically singular torsion-free $G_2$ deformation $\phi(\varepsilon) = \phi_0 + \varepsilon r^{\mu_{\eta,1}} \eta_1 + d u_{\mathrm{rem}}(\varepsilon)$ on $C_1 = (0, 1) \times \mathrm{SU}(3)/T^2$ with $u_{\mathrm{rem}}(\varepsilon) \in H^5_{7/2}(C_1; \Lambda^2_{14})^{\mathrm{SO}(3)}$ and exact Coulomb gauge $d^*_0 u_{\mathrm{rem}} \equiv 0$) is now **100% unconditionally proved `[P]`** over pure exact $\mathbb{Z}/\mathbb{Q}/\mathbb{Q}(i)$ arithmetic in Phases 26–30 (zero `[V]` dependencies, zero `[OPEN]` holes; see `docs/14_q2_pde_convergence_phases26_to_30.pdf` and `phases26_30/`, `30/30` checks). **`Q2-Pure-Series`** (convergence of the pure $r^{n\mu_{\eta,1}}$ power series with zero boundary modes) remains honestly **`[OPEN]`** (verified `[V]` through $n = 12$ with flat root plateau $\|\eta_n\|^{1/(n-1)} \approx 10.06$, $R_0 \approx 0.3466$). Global/complete $G_2$ metrics and compact conically singular $G_2$ manifolds remain out of scope. The original `v1.0.0`–`v1.2.0` ledger is preserved below for historical provenance.

# 12 — Status: what is proven, what is computed, what is open

*Shawn Dykes. License: CC-BY-4.0.*

## Proven (arguments written out in these notes)
- The selection rule picks exactly one direction: the main mode η₁ in (2,2) at rate λ₁ = (−7+√129)/2 is the unique lowest genuine, positive-rate, U(2)-invariant, S₃-even mode (doc 03; the selection itself is computed, the uniqueness count is exact linear algebra).
- η₁ is not among the Moroianu–Nagy–Semmelmann / Foscolo nearly Kähler deformations, and is not tangent to any cohomogeneity-one family (doc 10).
- Foscolo's second-order obstruction of the rate-0 directions, reproduced, with Ob(ξ) = κ·i(ξ²)₀ of constant norm on spheres (doc 04).
- Lemma A (Kronecker log lemma), Lemma B (the G₂ identity rows annihilate every source), and the conditional all-orders theorem (doc 06).
- The SU(3)-invariant part of the source is exactly closed at every order, given Z₃-invariance of the seed (doc 07).
- H_i at generic weight in every sector of any 6-dimensional nearly Kähler cone (other than over S⁶), given discreteness of indicial roots (doc 08).
- Sectors (p,q) with p ≠ q are never reached by the U(2)-invariant expansion; 16n² + 9 = 129m² has no integer solutions (doc 09).
- For every sector: the indicial roots (λ+3)(λ+4) = c of the coclosed primitive (1,1)-forms, the irrational pair c + 7 ± √(4c+25) realised only by pure-gauge modes, and the reduction of the rest of the link spectrum to coclosed 1-forms; hence kλ₁ (k ≥ 2) misses these two branches for every j (doc 09 §4, from note 170).
- Identity (Y): S₋² = c + 4 on the remaining branch of coclosed 1-forms, in every sector. It follows from the operator identity (S+2)² = Cas + 4 − dd* − J dd* J⁻¹ on 1-forms of SU(3)/T², proven exactly by symbolic normal ordering (note 171). Hence non-resonance (check 1) holds for every k ≥ 2, given the cited Karigiannis–Lotay cone-theory steps of note 170.

## Computed (numerical, two ways where stated, with controls)
- The mode list of C(F) below rate 4.33 (complete by a Weitzenböck bound) (doc 02).
- The formal expansion of η₁ is solvable with pure powers of r at orders 2, 3, 4, 5 (doc 05).
- On C(CP³): levels 2–5 of the rate-1 mode, H in 28 sectors (21 + 7), the root formula (λ+3)(λ+4) = Cas, the order-13 resonance predicted in advance and found (with excess 3), and the excess-count rule tested in advance on 10 new sectors (doc 11).
- Checks 2 and 3 of doc 08 (family (c) rank, gauge invertibility) at λ = kλ₁ pass numerically for k = 2, …, 8 in every reached sector (doc 09, notes 169 and 171), so with check 1 the formal expansion is unobstructed through order 8 within the framework tested.
- The tightest gauge sectors, k = 7 (8,8) and k = 8 (9,9), (10,10), were additionally numerically checked with a validated interval-arithmetic bound on the computed operator: σ_min ≥ 0.627, ≥ 0.289 and ≥ 0.297 (note 171 §5). The bound is rigorous for the matrices as computed in floating point, not for the exact operator.
- Identity (Y) also reproduces the full link spectra with multiplicities in 26 sectors (doc 09 §4), and the note-171 operators were realised and checked in 6 sectors.

## Open
1. **All orders on C(F).** Non-resonance is proven for every k. The family (c) rank and gauge invertibility checks are numerical for k ≤ 8 and have not been run for k ≥ 9; a proof for all k (for example a closed form in j, as for check 1) is open.
2. **Convergence** of the formal series near the vertex. **Open [O]** (neither proved nor refuted). See `docs/13_convergence_and_small_divisors.md` for the Phase 3 flag-cone small-divisor scan (`j ≤ 10⁷`, `min dist = 4.8429e-8` at `j = 1,786,683`, `min j·dist = 0.0865`) and the companion `C(S³×S³)` Phase 3–4 study (`sam3-g2-s3s3cone` v1.1.0, DOI `10.5281/zenodo.25254812`), where Route A does not close in the tested model, actual nonlinear recursion to `N = 23` shows no worst-case small-divisor blowup, and Route B (weighted Mellin resolvent / fixed point) is reduced to three open lemmas (A, NB, K). Executing the analogous Route B resolvent and high-order recursion on `C(F)` and proving Lemmas A, NB, K remain open.
3. **Existence of a CS G₂ manifold** with a singular point modelled on C(F) and leading deformation η₁, local or global. Not addressed; no complete G₂ metric is constructed or claimed.
4. The other modes: the τ-odd rate-1 (1,1) mode, the rate-1.772 pair, the second S₃-even (2,2) mode at 3.685, the Z₃-only modes; and several modes switched on together.
5. On C(CP³): a proof of the root formula for all sectors, and a reason for the excess 3.
6. Expert confirmation of the inputs flagged in doc 04 §3 (a normalisation factor in a published formula, read as a convention difference), 08 §8, and 10 §3 (the automorphism group of F).

A negative or unfinished result anywhere in this repository means "not found within the framework tested".
