# 13 — Convergence Programme: Flag-Cone Small Divisors and Companion Route B Status

*Shawn Lee Dykes (independent researcher, Booneville, Arkansas, USA). Part of "SAM-3: G₂ Flag-Cone Deformations". License: CC-BY-4.0.*

Status labels: **[P]** proven, **[C]** computed numerically, **[O]** open.

---

## 1. Purpose and Scope

In `docs/01`–`docs/12`, the formal power series of the $\mathrm{U}(2)$-invariant flag-cone deformation mode $\eta_1$ at rate $\lambda_1 = (-7 + \sqrt{129})/2 \approx 2.178908$ is solved directly through order 5, proven non-resonant at every order $k \ge 2$ (via Identity (Y), note 171), and shown numerically unobstructed through order 8.

This document connects that formal expansion to the SAM-3 convergence programme (Phases 1–4, December 2026), recording:
1. The **flag-cone-specific** small-divisor scan to $j \le 10^7$ **[C]** (computed in Phase 3), and
2. The **companion $C(S^3 \times S^3)$** convergence study through Phase 4 **[C / O]** (archived in `mohawksd9sd-maker/sam3-g2-s3s3cone` v1.1.0, Zenodo DOI `10.5281/zenodo.25254812`), showing why term-by-term worst-case bounds (Route A) fail to close, how actual nonlinear coefficients behave through order $N = 23$, and how the weighted Mellin / Lockhart–McOwen approach (Route B) reduces local existence to three explicit open lemmas.

**Bottom line:** Convergence of the formal series remains **[O]** (open — neither proved nor refuted) on both $C(\mathrm{SU}(3)/T^2)$ and $C(S^3 \times S^3)$. No local or global $G_2$ metric is claimed.

*Provenance note:* The Phase 3 and Phase 4 numbers quoted below are taken directly from the verified computation logs (`REPORT_STARK_CONE` and `REPORT_PHASE4_STARK.md`, 12 Dec 2026, and `sam3-g2-s3s3cone/docs/11_phase4_convergence_route_b.md`). The Phase 3/4 scripts are not bundled in this repository and are not re-run by `pytest`.

---

## 2. Flag-Cone Small-Divisor Scan ($j \le 10^7$) [C]

Although Identity (Y) and the Diophantine obstruction $16n^2 + 9 = 129m^2$ guarantee that $j\lambda_1$ never equals an indicial root for any integer $j \ge 2$, the distance

$$
\mathrm{dist}_j = \min_{m \le 2j} \left| j\lambda_1 - r(m) \right|, \qquad r(m) = \frac{-7 + \sqrt{1 + 4c_m}}{2}, \quad c_m = 4m(m+2),
$$

can become arbitrarily small as $j \to \infty$. In Phase 3, $\mathrm{dist}_j$ was scanned over $j = 2, \dots, 10^7$ in vectorised float64, with the 6 worst points recomputed in 50-digit `mpmath` (relative agreement $\approx 3 \times 10^{-3}$ at the $10^{-7}$ cancellation level and $\approx 10^{-8}$ at the $10^{-4}$ level):

| Family | Range of $j$ | $\min \mathrm{dist}_j$ (at $j$) | $\min (j\cdot\mathrm{dist}_j)$ (at $j$) | $\min (j^2\cdot\mathrm{dist}_j)$ (at $j$) | Running-min log-log slope |
|---|---|---|---|---|---|
| **Flag cone $C(\mathrm{SU}(3)/T^2)$, $(m,m)$, $c = 4m(m+2)$** | $2 \dots 10^7$ | **$4.8429 \times 10^{-8}$** ($j = 1{,}786{,}683$) | **$0.0865$** ($j = 1{,}786{,}683$) | **$0.3829$** ($j = 2$) | **$-0.917$** |
| Companion $C(S^3 \times S^3)$ $K$-invariant $(a,a,0)$, $c = 3a(a+2)$ | $2 \dots 10^7$ | $1.0594 \times 10^{-7}$ ($j = 629{,}040$) | $0.0666$ ($j = 629{,}040$) | $1.3018$ ($j = 6$) | $-1.028$ |
| Companion $C(S^3 \times S^3)$ orbit seed | $2 \dots 20{,}000$ | $5.6716 \times 10^{-9}$ ($j = 10{,}814$) | $6.133 \times 10^{-5}$ ($j = 10{,}814$) | $0.1008$ ($j = 3$) | — |

Running minimum of $\mathrm{dist}_j$ over $j \le J$ on the **flag cone**:
- $J = 10$: $0.0957$
- $J = 10^2$: $1.99 \times 10^{-3}$
- $J = 10^3$: $5.55 \times 10^{-4}$
- $J = 10^4$: $1.49 \times 10^{-4}$
- $J = 10^5$: $1.63 \times 10^{-5}$
- $J = 10^6$: $1.15 \times 10^{-6}$
- $J = 10^7$: $4.84 \times 10^{-8}$

Worst flag-cone points by $j \cdot \mathrm{dist}_j$: $(j = 1{,}786{,}683,\; 0.0865)$, $(25,\; 0.1261)$, $(81,\; 0.1614)$, $(2,\; 0.1915)$, $(10{,}388,\; 0.2182)$.

**Interpretation:** The running minimum scales as $J^{-0.92}$ on the flag cone (and $J^{-1.03}$ on $C(S^3 \times S^3)$), matching an $O(1/J)$ equidistribution heuristic. A proven Diophantine lower bound $\mathrm{dist}_j \ge c\, j^{-p}$ (e.g., via Schmidt's subspace theorem) remains **[O]**. Because $\|T_j\|$ in the term-by-term inversion grows inversely with $\mathrm{dist}_j$, a naive Cauchy majorant using worst-case operator norms (Route A) faces small divisors.

---

## 3. Companion Convergence Study on $C(S^3 \times S^3)$ (Phases 2–4)

The full nonlinear recursion and Route B analysis were carried out first on the companion homogeneous cone $C(S^3 \times S^3)$ (where the lowest genuine mode has irrational rate $\lambda_1 = (-7 + \sqrt{97})/2 \approx 1.424429$ and a $K$-invariant reduction $(a,a,0)$ plays the role of the flag cone's $\mathrm{U}(2)$-invariant $(j,j)$ sectors). Full details and PDF write-up are archived in:

- Repository: `https://github.com/mohawksd9sd-maker/sam3-g2-s3s3cone` (v1.1.0, `docs/11_phase4_convergence_route_b.md`)
- Zenodo DOI: `10.5281/zenodo.25254812` (concept DOI `10.5281/zenodo.25108820`)

Key verified findings from Phases 2–4 on $C(S^3 \times S^3)$:

1. **Worst-case linear operator norms $\|T_j\|$ through $j = 60$ [C] (Route A fails to close in the model tested):**
   - Over $j = 2, \dots, 60$ (sectors $a = 0, 2, \dots, 120$), $\|T_j\|_{\max} \cdot \mathrm{dist}_j / j \in [1.474, 2.849]$ (and $[1.474, 1.519]$ for $j = 41, \dots, 60$), i.e. $\|T_j\|_{\max} \approx 1.5\, j / \mathrm{dist}_j$, peaking at $969.65$ ($j = 45$, $a = 38$, $\mathrm{dist} = 0.0697$).
   - Random admissible sources show no suppression along the near-resonant direction (mean share $0.491$). Thus Route A does not close in the linear worst-case framework tested.
2. **Actual nonlinear recursion to $N = 23$ [C] (worst-case amplification does not appear):**
   - At all six near-resonant levels with $\mathrm{dist} < 0.45$ ($N = 6, 11, 13, 16, 18, 23$), the actual nonlinear gain is only **$0.011\%$ to $0.34\%$** of $\|T_N\|$:
     - $N = 6$: $\|T\| = 332.35$, actual gain $= 0.493$.
     - $N = 23$ ($\mathrm{dist} = 0.0734$): $\|T\| = 494.62$, actual gain $= 0.053$ (a **$9300\times$ suppression**).
   - For all $N \ge 4$, the actual gain in every sector is $\le 1.31$.
   - Admissibility holds at every order (mass-weighted residual $\le 2.6 \times 10^{-6}$; $\le 6 \times 10^{-8}$ through $N = 19$); trivial sector $a = 0$ is closed to $\le 5 \times 10^{-14}$ through $N = 19$ ($4 \times 10^{-9}$ at $N = 23$).
   - Series growth ratios $\|\eta_N\|/\|\eta_{N-1}\|$ are $1.6188$ ($N=10$), $1.6746$ ($N=15$), $1.7581$ ($N=23$), still creeping up with shrinking increments ($+0.0135$ down to $+0.0082$ over the last eight steps). The data cannot yet distinguish a finite radius of convergence ($R \approx 1.92$, fit $R + c/N$ with rss $5.1 \times 10^{-6}$) from slow logarithmic growth ($1.157 + 0.192 \ln N$, rss $1.4 \times 10^{-6}$). **Convergence is neither proved nor refuted.**
3. **Route B (weighted Mellin resolvent / Lockhart–McOwen fixed point) [C / O]:**
   - Working on a single non-indicial vertical line $\mathrm{Re}\,\lambda = \mu$ eliminates small divisors completely. For the $K$-invariant problem on $C(S^3 \times S^3)$ at $\mu = 2\lambda_1$, $\sup_{\tau, \, a = 2..60} \|T(\mu + i\tau)\| = 4.0008$ (with per-sector suprema decreasing to $1.0072$ at $a = 60$). Over general even sectors ($a+b+c \le 18$), the supremum is $10.4708$ at $\mu = 1.9726$ and $18.219$ at $\mu = 2.2$ (both attained at $(4,0,0)$).
   - Local existence via Banach fixed point on $H^k_\mu$ ($k \ge 4$) is reduced to **three explicit open lemmas**:
     - **Lemma A [O]:** Uniform large-Casimir bound for the model resolvent $T(\mu + i\tau)$.
     - **Lemma NB [O]:** Nonlinear admissibility with a radial cutoff $\chi$.
     - **Lemma K [O]:** Explicit product (algebra) constant $K_k$ in $H^k_\mu$ (giving conditional contraction threshold $\varepsilon_0 \approx 0.040 / K_k$ at $\mu = 2\lambda_1$ with $C_H \approx 1.56$).

---

## 4. Open Convergence Tasks Specific to $C(\mathrm{SU}(3)/T^2)$

To bring the flag cone $C(\mathrm{SU}(3)/T^2)$ to the same Route B footing as $C(S^3 \times S^3)$ and beyond, the following remain **[O]**:

1. **Indicial-root window scan** in $(\lambda_1, 2\lambda_1) = (2.178908, 4.357816)$ on $C(F)$ for $\mathrm{U}(2)$-invariant $(j,j)$ sectors and general $(p,q)$ sectors, to select a non-indicial Mellin weight $\mu$.
2. **Exact-cone Mellin resolvent bound** $\sup_{\tau, j} \|T(\mu + i\tau)\|$ on $C(F)$.
3. **High-order nonlinear recursion** on $C(F)$ beyond order 5 (matching the $N = 23$ run on $C(S^3 \times S^3)$) to test whether near-resonant gains are similarly suppressed in the $\mathrm{U}(2)$-invariant flag-cone series.
4. **Proof of Lemmas A, NB, and K** on $C(F)$ (and on $C(S^3 \times S^3)$) to establish local existence of a torsion-free $G_2$-structure near the vertex $r = 0$.

---

## 5. Further Open Items of the Route B Programme, and the Full Working Record

*Added 18 Dec 2026 (Shawn Lee Dykes). Additive: nothing above is changed.*

Section 3 lists the three open lemmas A, NB and K to which the Route B existence argument on $C(S^3 \times S^3)$ is reduced. The Phase 4 working record lists further open items, which are also open:

4. **Lemma G (gauge) [O]:** the sector-wise minimum-norm gauge must be equivalent to an elliptic slice, so that Lockhart–McOwen Fredholm theory applies literally. The Phase 4 status table records Fredholmness and the index on the truncated cone as proved *given* Lemma G. Lemma G is needed if the result is phrased in Fredholm language.
5. **Lemma R-completeness [O] in general:** $M(\lambda)$ degenerates only at $\gamma$-roots and $T$-singular rates, for all sectors. This is verified numerically for $a+b+c \le 18$ and for the $K$-family with $a \le 120$, but not proved in general. The Casimir bound (no sector with $a+b+c \ge 11$ has a root in the Route B window) is conditional on it.
6. **Formal series convergence, as an independent check [O]:** more levels of the nonlinear recursion ($N \ge 30$ with an enlarged lean basis), or an analytic majorant that uses the observed suppression of the near-resonant gains.

None of these is proved. **Convergence of the formal series remains [O], neither proved nor refuted**, and no complete $G_2$ metric is claimed.

The full working record of the convergence investigation (Phases 1–4: the Phase 1 and Phase 2 reports, the Phase 3 report with its scripts, results and logs, and the Phase 4 report with its scripts, the per-level results for $N = 2, \dots, 23$ and the Route B results) is collected in [`convergence/`](../convergence/README.md) in this repository.
