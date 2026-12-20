# SAM-3: G₂ S³×S³-Cone Deformations — the first mode and its formal expansion to all orders

**Shawn Dykes** · notes CC-BY-4.0, code MIT (see `LICENSE`) · cite with `CITATION.cff`

## Abstract
For the G₂ cone over the homogeneous nearly Kähler S³×S³ = SU(2)³/ΔSU(2), we determine the genuine indicial roots of the linearised torsion-free equations at every rate λ > 0 and use them to study the formal expansion at the tip. For every SU(2)³ sector we prove that the genuine indicial roots at λ > 0 are exactly the roots of (λ+3)(λ+4) = Casimir, with multiplicity n₂ − 2n₁; that the identity rows of the all-orders framework of the SAM-3 flag-cone release keep constant rank; and that every root is semisimple. Consequences: within the framework of this release (SU(2)³-isotypic sectors, formal expansion, λ > 0) there is no genuine rate-1 mode on this cone (it would need a sum of integers to equal 40/3); the lowest genuine mode has the irrational rate λ₁ = (−7+√97)/2 ≈ 1.424429, with multiplicity 1 in each sector of the S₃-orbit of (2,2,0); and the formal expansion seeded by this mode is non-resonant at every order, so it continues to all orders without logarithmic terms. The computational inputs are exact operator identities verified by computer algebra with the rate as a free symbol, each with a control that must fail; numerical pencil checks at integer rates, at the predicted roots and at the seed levels agree with the predictions in every sector computed.

**Scope.** All results concern a formal expansion at the tip; convergence is open, rates λ ≤ 0 are not treated, and no complete G₂ metric, conically singular G₂ manifold or gluing is constructed or claimed. A negative or unfinished check means only "not found within the framework tested".

## What is proven, what is computed, what is open
Full table with the test that backs each line: `docs/08_status.md`.

**Proven** [P] (computer-assisted: exact symbolic identities, exact integer arithmetic, written arguments)
- Identity (Y) on 1-forms of S³×S³ and the spectrum of S = Jα∘d on 1-forms: S = 0 on df, −4 on J df, and −2 ± √(c+4) on E± (the remaining coclosed 1-forms), with Casimir c = (3/2)[a(a+2) + b(b+2) + c₃(c₃+2)] on the SU(2)³ irrep (a, b, c₃) (doc 02).
- **Theorem R**: for λ > 0 the genuine indicial roots are exactly the γ-roots (λ+3)(λ+4) = c, multiplicity g = n₂ − 2n₁; no excess at the T-singular rates (doc 03).
- **Theorem H**: the identity-row rank is constant for all λ > 0 in every sector; H_i at every λ > 0 that is not a γ-root follows from Theorems R and H (doc 04).
- **Theorem S**: every genuine root at λ > 0 is semisimple (doc 04 §4).
- Within the framework of this release (SU(2)³-isotypic sectors, formal expansion, λ > 0) there is **no genuine rate-1 mode** on C(S³×S³); the lowest genuine mode has rate λ₁ = (−7+√97)/2 ≈ 1.424429 in the S₃-orbit of (2,2,0), multiplicity 1 (doc 05).
- **Main theorem**: the formal expansion seeded by a λ₁-mode is non-resonant at every order j ≥ 2 and continues to all orders without logarithmic terms (doc 01 §4, doc 05 §3).
- **Open Problem C at fixed κ = 1 (v1.4.0, Phases 19–26, Theorem 5)**: local real-analytic convergence of the c_a ≡ 0 pure-power-law formal series for the full 35-component cohomogeneity-one torsion-free G₂ system on a nontrivial disk |τ| < R_* near the cone tip (doc 14, `phase19_26/`). No complete G₂ metric, compact conically singular G₂ manifold, or gluing is claimed.

**Computed** [C] (numerical, with exact predictions to compare against)
- Integer rates k = 1..6 in 93 sector entries (78 carry forms): excess = kernel jump = prediction; the only non-zero excess is (4,4,0) at k = 5 (doc 07 §1).
- Each sector's own γ-root and T-singular rate in 57 sectors (44 carry forms): 41 γ-root pairs and 41 T-singular pairs, all as predicted (doc 07 §2).
- Seed levels jλ₁, j = 1..6, in all 56 sectors within the size bound that the S₃-orbit seed reaches by level 6 (43 carry forms; 258 sector–rate pairs): the only non-zero excess is the seed itself, (2,2,0) at j = 1; the 12 sectors with dim > 400 are not computed (doc 07 §3).

**Open** [O]
- Convergence of the formal series; existence of any G₂ manifold modelled on C(S³×S³) with this leading term. Phase 4 (doc 11, added in 1.1.0) computes the nonlinear recursion to order 23, where the worst-case small-divisor amplification does not appear, and reduces the Route B existence argument to three open lemmas (A, NB, K); convergence is still open.
- Seeds that mix modes of different rates, integer-rate seeds (e.g. the k = 5 mode in (4,4,0)), rates λ ≤ 0.
- Seed-level numerics in the 12 sectors with dim > 400 (doc 07 §3). Expert review is welcome (doc 10).

## Contents
| path | what |
|---|---|
| `docs/` (01–14) | the write-up, in reading order (doc 11, with `docs/11_phase4_convergence_route_b.pdf`, is the Phase 4 convergence study added in 1.1.0; doc 12 is the comprehensive convergence document added in 1.2.0; doc 13, with `docs/13_open_problem_c_phases12_to_18.pdf`, is the Phases 12–18 investigation of Open Problem C added in 1.3.0; doc 14 is the Phases 19–26 resolution of Open Problem C at fixed κ = 1 added in 1.4.0); `docs/PROVENANCE.md` maps each doc to the working notes, code and results |
| `docs/09_audit.md` | audit by the author (not an external referee report): re-runs, controls, code-hygiene review |
| `notes/` | working notes S3S3_01–S3S3_04 (historical record; the docs are the checked version) |
| `checks/`, `results/` | check code with JSON outputs and logs |
| `docs/13_open_problem_c_phases12_to_18.md` | Phases 12–18 investigation of Open Problem C (with typeset PDF) |
| `phase12_18/` | Phases 12–18 verification package (`verify_phase18_standalone.py`, data, reports, `SHA256SUMS.txt`) |
| `docs/14_open_problem_c_phases19_to_26.md` | Phases 19–26 resolution of Open Problem C at fixed κ = 1 (Theorem 5 `[P]`, added in 1.4.0) |
| `phase19_26/` | Phases 19–26 verification package (`verify_phase26_standalone.py`, data, C sources, reports, `SHA256SUMS.txt`) |
| `phase11/` | Phase 11 proof package for doc 12 (report, certification and verification scripts, logs, certified constants, SHA-256 checksums), added in 1.2.0 |
| `vendor/` | the earlier SAM-3 modules that `checks/` imports, byte-identical to the flag release (see `vendor/README.md`) |
| `tests/` | pytest suite reproducing the stated results |
| `references.bib` | references |
| `CHANGELOG.md` | release history |
| `RELEASE_CHECKLIST.md` | item-by-item comparison with the CP³ release |

## How to run the checks
Python 3.13 was used.
```
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
OMP_NUM_THREADS=2 .venv/bin/python -m pytest -q          # full test suite (31 tests)
.venv/bin/python checks/s3s3_identity_Y.py               # identities (I0)-(I3), exact
.venv/bin/python checks/s3s3_exact_lemmaR.py             # identities E0-E6 for Theorems R, H, S, exact
.venv/bin/python checks/s3s3_reptheory.py                # Casimir, branching, n_k, gamma-roots, integer resonances, exact
.venv/bin/python checks/s3s3_symmetry.py                 # factor permutations, exact
.venv/bin/python checks/s3s3_pencil_check.py int "4,4,0;2,2,0"    # numerical pencil checks in chosen sectors
.venv/bin/python checks/s3s3_counts.py                   # every count quoted in docs 07, 08 computed from results/
```
Scripts write to `results/` (a sector subset writes `*_rerun.json` instead). The test suite runs every re-run in a scratch copy, so it never changes `results/`.

## Relation to the flag-cone and CP³ releases
This package uses, and does not re-prove, the all-orders framework of [FlagRelease] (github.com/mohawksd9sd-maker/sam3-g2-flagcone, v1.0.0, DOI 10.5281/zenodo.25094187; docs 06 and 08): Lemma A (Kronecker log lemma, [Gantmacher1959, Ch. XII]), Lemma B (identity rows; Bryant's identity [Bryant2005]) and the framework theorem. The proofs of Theorems R, H, S follow the C(CP³) release [CP3Release] (github.com/mohawksd9sd-maker/sam3-g2-cp3cone, v1.0.0, DOI 10.5281/zenodo.25108131) word for word; what is new here is that every exact identity they use is re-verified on S³×S³, and the sector data are those of SU(2)³.
