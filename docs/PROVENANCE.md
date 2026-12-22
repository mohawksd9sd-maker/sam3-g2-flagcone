# PROVENANCE (internal)

This file maps the notes in `docs/` to the working notes they were rewritten from. The source is Shawn Dykes's earlier working repository (private, not published; HEAD `5bfb7ae`, 8 December 2026). The flag-cone line of work there starts with doc 103/111 (4 December 2026, commits `bdcb9fc`, `049b6d5`); the first note whose mathematics is kept here is doc 115 (`3255918`, 4 December 2026).

**How the notes were rewritten.** Mathematical statements, numbers, and disclosures are carried over unchanged. The notes were reordered, the motivation was rewritten in standard differential-geometry terms, and material outside pure geometry was dropped (list below). Sign conventions were unified (doc 01 §1); two small slips in the old doc 167 (a sign convention mismatch between the stated nearly Kähler equations and φ_C, and the power of r in ι_{r∂_r}φ_C) are corrected in doc 07; neither affects the conclusion.

**Pre-registration files.** The `criteria*.json` files in `code/` are the pass rules committed in the old repository before each stage's code (commit hashes inside each file refer to the old repository). In this copy, descriptive wording in those files was edited for terminology only (physics framing and machine paths removed; one JSON key renamed to `weyl_permutations`); no numerical rule, tolerance, or outcome label was changed. The verbatim originals are at the cited commits of the old repository.

## Mapping
| new | title | old doc(s) | old commits (first → last) |
|---|---|---|---|
| 01 | Setup | 115 §1, 145 (translation section), 116 §0–1 | 3255918; 27c2348; b21102d |
| 02 | Linearised problem and mode list | 145 Stage A (+ P4 correction), 115 §2 | 1290e22, 27c2348; 3255918 |
| 03 | Symmetries and selection | 115 §3–4, 145 Stage A | 3255918; 27c2348 |
| 04 | Rate-0 nearly Kähler deformations (Foscolo reproduced) | 116, 145 control K3 | b21102d; 27c2348 |
| 05 | Order by order through order 5 | 145 Stage B, level-5 addendum, addenda 2–4 (L5a–L5d) | 4246b91 → 27c2348; 86b071b, a489a52, 8e8df90, f6f4c47, 38c60a7, f712e0d |
| 06 | All-orders framework | 146 | 2dbd1c7 (criteria), 3a11497 |
| 07 | (0,0) source closure | 167 + addenda 1–2; note in 145 | 0f24d51, 364eb98, 3cdc67f |
| 08 | Hypothesis H | 168 + addenda 1–4 | 8e1525f, 443c1d7, e469534, 05d09ca, 5bfb7ae |
| 09 | Finite checks at kλ₁, non-resonance | summary of `notes/169…` and `notes/170…`, written in this repository on 11 Dec 2026 by a separate run (those notes are kept verbatim; this doc only summarises; a note 171 on identity (Y) is planned) | this repository: 853c3b0 → 8cf0972 |
| 10 | Comparison with known deformations | 164 (flag parts), 141 (flag parts), 116 | 9c3eeb5; 391cfc0 |
| 11 | Companion case C(CP³) | 137b, 137c, 137d, 137e, 137f, 142, 146 (CP³ numerics), 162 + addendum 1, 163 | c69f93f, 95e876e, 17a73f8→8c0cc95, 2ba245d, c007996, 37de6f1, 3a11497, 0b52ab6→4619303, ff723c3→ab32a92, 6b98502→5053c99 |
| 12 | Status and open problems | (new summary) | — |

## Code mapping (`code/` ← old `experiments/`)
| new folder | old folder |
|---|---|
| `flag_spectrum_and_symmetries` | doc115 |
| `flag_nk_second_order` | doc116 |
| `flag_tip_mode` | doc145 (run-driver shell scripts with machine paths removed) |
| `cp3_mode_scan` | doc137b |
| `cp3_order2` … `cp3_order5` | doc137c … doc137f |
| `cp3_cohomogeneity_one` | doc142 |
| `all_orders` | doc146 |
| `cp3_sectors_pq12` | doc162 (and addendum1) |
| `cp3_excess_rule` | doc163 |
| `lib/sp2_tools.py` | `GEN`, `OM`, `sp2_basis` from doc136/crossing136.py and `centraliser` from doc137/alc137.py (only these helpers; the rest of those files is not included) |

Module file names inside the folders (e.g. `flag145.py`) keep their old names so recorded results and pickled work files stay consistent. Machine-specific scratch/work paths were changed to `/tmp/g2fc-*`. Tests were renamed (`test_doc145.py` → `test_flag_tip_mode_orders2to4.py`, etc.); their assertions are unchanged. `tests/test_exact_identities.py` is new.

The folder `vendor/` was added by the separate run that produced `notes/169…`; it holds verbatim copies of some of the same old code and is not used by `code/` or by the tests listed above.

## Old docs not included, with reasons
| old doc | reason |
|---|---|
| 1–110 (all) | outside this branch (an earlier foundational framework not used here, and particle-physics and number-theory material) |
| 103, 111, 112, 113, 118 | flag cone appears only as part of a multi-cone/compact-model programme (physics-motivated); no stand-alone result about C(F) beyond what is in 115–116 |
| 114 | gluing test for several flag-cone points with extra physical conditions; tied to the multi-cone programme |
| 117, 119–135, 138, 138b, 140, 144, 147–161 | mathematical-physics interpretation or the multi-cone programme |
| 136, 137 | CP³ cone in a physics interpretation; only two small sp(2) helpers are kept (`code/lib/sp2_tools.py`) |
| 143 | low-resolution cohomogeneity-three continuation on C(CP³), UNDETERMINED and resolution-limited; framed by the excluded programme |
| 141 | literature search; its flag-relevant findings are summarised in doc 10 §5 (it is mostly about physics sources) |
| 145, three interpretive sections (a readout, a finite-circle version, a "fourth point") | physics interpretation; dropped |
| 165, 166 | mode scan on C(S³×S³) against cohomogeneity-one families; exploratory, a different cone, not pre-registered; not needed for the flag-cone results |
| FINDINGS_SUMMARY, THREE_CONE_SHAPE_STATUS, SAM3 papers | summaries of the whole old programme, including excluded material |

**Renamed output key.** In `code/flag_spectrum_and_symmetries/` the recorded key for the sum over the three H² classes was renamed `h2_class_sum` (from a physics-flavoured name) in the script, its stored results and its test; the values are unchanged.

**vendor/.** The verbatim code copies that `checks/` imports were trimmed on 11 Dec 2026 to the modules actually imported, with comments, scratch paths and two helper imports cleaned (see `vendor/README.md`); `checks/kcheck.py` at k = 2 gives the same output before and after (timings aside).

## v1.4.0 Additions (December 21, 2026)
- `docs/14_q2_pde_convergence_phases26_to_30.md` and `docs/14_q2_pde_convergence_phases26_to_30.pdf`: Self-contained publication manuscript proving `Q2-PDE` unconditionally `[P]` across Phases 26–30 while preserving honest `[OPEN]` status for `Q2-Pure-Series` and strictly local scope on $C_1 = (0, 1) \times \mathrm{SU}(3)/T^2$.
- `phases26_30/`: Clean-room verification scripts (`verify_flagcone_phase26.py` through `verify_flagcone_phase30.py`), reports, single-threaded verification logs, `README.md`, and `SHA256SUMS.txt` (`30/30` checks passing; pure exact $\mathbb{Z}/\mathbb{Q}/\mathbb{Q}(i)$ arithmetic with zero floats or `numpy` in all `[P]` checks).
