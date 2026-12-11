# 10 — How the main mode compares with known deformations

*Shawn Dykes. License: CC-BY-4.0. Desk comparison; no new computation except where a check is cited.*

## 1. Summary table
| | rate-0 nearly Kähler deformations of F | Bryant–Salamon metric on Λ²₋CP² | main mode η₁ (this repository) |
|---|---|---|---|
| what it deforms | the link's nearly Kähler structure | the cone at infinity (an asymptotically conical (AC) complete metric) | the cone near its vertex (a candidate conically singular (CS) structure) |
| rate (KL convention) | 0 | negative (AC end) | λ₁ = (−7+√129)/2 ≈ 2.179 > 0 |
| SU(3) irrep | (1,1) = su(3) | (0,0) (SU(3)-invariant) | (2,2) |
| symmetry kept | stabiliser of ξ ∈ su(3) | SU(3), cohomogeneity one | U(2), cohomogeneity ≥ 3 on the cone |
| status | obstructed at second order [R: Foscolo 2017; reproduced in doc 04] | exists, complete [R: Bryant–Salamon 1989] | unobstructed through order 5 in a formal expansion (doc 05); all orders reduced to finite checks (doc 08) |

## 2. Not one of the Moroianu–Nagy–Semmelmann / Foscolo deformations [P]
MNS 2008 identify infinitesimal nearly Kähler deformations with primitive coclosed (1,1)-forms with Δ = 12; on F this space is su(3) [R: Moroianu–Semmelmann 2010], and Foscolo 2017 shows all of them are obstructed at second order. On the cone these are exactly the rate-0 modes in the (1,1) sector (doc 02, P3; doc 04). The main mode lies in a different irrep, (2,2), at a different rate, λ₁ > 0, so it is not in their span. It also does not change the link: its rate is positive, so it decays at the vertex relative to φ_C.

## 3. Not in any cohomogeneity-one family [P, with one standard input]
**Proposition.**
1. The identity component of the stabiliser of η₁ in SU(3) is U(2).
2. Generic U(2)-orbits in F have dimension ≤ 4, so a U(2)-invariant solution of the torsion-free equations on C(F) is a PDE problem in at least 3 variables.
3. Let H be a compact group of automorphisms of (F, ω, Ω) acting transitively on F (equivalently, of C(F) fixing the vertex and acting with cohomogeneity one). Then H contains the left SU(3) action. Consequently η₁ is not the leading term of any H-invariant family, for any such H.

*Proof.*
1. η₁ is U(2)-invariant (doc 03). U(2) = S(U(1)×U(2)) is a maximal connected subgroup of SU(3), so the identity component of the stabiliser is U(2) or SU(3). It is not SU(3), because (2,2) is a non-trivial irreducible representation.
2. dim U(2) = 4 < 6 = dim F.
3. F is connected, so the identity component H₀ also acts transitively, and dim H₀ ≥ 6. The identity component of the automorphism group of the homogeneous nearly Kähler structure on F is SU(3)/Z₃ [R: standard; see the classification of homogeneous nearly Kähler manifolds, Butruille 2005]. Every proper closed connected subgroup of SU(3) has dimension ≤ 4 (the maximal ones are S(U(1)×U(2)) and SO(3), up to conjugacy). So H₀ = SU(3)/Z₃. An H-invariant family has an H-equivariant expansion, so its rate-λ₁ part lies in the trivial sector (0,0). By doc 02 the trivial sector carries no genuine mode at any positive rate below 4.33, and η₁ lies in (2,2). ∎

So the main mode cannot be reached by the ODE methods used for the Bryant–Salamon metrics and for the cohomogeneity-one families of Foscolo–Haskins–Nordström [R: FHN 2021a, FHN 2021b]; the latter are moreover built on other cones (C(S³×S³) and circle bundles over Calabi–Yau cones).

## 4. Relation to the Karigiannis–Lotay deformation theory
Karigiannis–Lotay describe the deformation theory of CS G₂ manifolds with positive rates at the singular points; it is in general obstructed, with obstruction spaces given by the spectrum of the link Laplacian [R: KL 2020, Main Theorem 5.2]. The main mode is a homogeneous kernel element of the linearised operator on the model cone at an irrational positive rate. In KL's framework such kernel elements are the local data of CS deformations; whether a given one is realised on a global CS G₂ manifold is a separate (global) question, not addressed here.

## 5. What a literature search found
A search in late 2026 (arXiv, Google Scholar, Semantic Scholar, and the papers listed in `references.bib`) found the ingredients — the cone, its smoothing, KL's linear theory, the second-order rigidity of the flag's nearly Kähler structure — but did not find this mode or its order-by-order continuation. This is reported as "not found in the sources searched", not as a priority claim.

## 6. Coincidence of a number
The value λ₁ also occurs on the cone over CP³, in a sector there whose Casimir is also 32. Both come from (λ+3)(λ+4) = 32; this is a coincidence of Casimir values, not a relation between the two problems.
