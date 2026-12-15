# 08 — Status of every claim: proven [P], numerically checked [C], open [O]

*Shawn Dykes (originator, SAM-3). License: CC-BY-4.0.* [P] = written proof whose computational inputs are exact symbolic identities (λ a free symbol) or exact integer arithmetic; [C] = numerical (floating point) or a finite check of a statement claimed for all cases elsewhere; [O] = open. A negative or unfinished check means only "not found within the framework tested".

| # | claim | status | where | backed by (test) |
|---|---|---|---|---|
| 1 | Identities (I0)–(I3) on S³×S³; spectrum of S: S = 0 on df, −4 on J df, and −2 ± √(c+4) on E± (the remaining coclosed 1-forms) | P | doc 02 §2 | `checks/s3s3_identity_Y.py`; `tests/test_exact_rerun.py` |
| 2 | Casimir formula, m = 2 × adjoint, n_k by branching, odd sectors carry no forms | P | doc 02 §3 | `checks/s3s3_reptheory.py`; `tests/test_exact_rerun.py` |
| 3 | Symmetry SU(2)³ ⋊ S₃ (transpositions act by φ ↦ −φ) | P | doc 02 §4 | `checks/s3s3_symmetry.py`; `tests/test_exact_rerun.py` |
| 4 | Exact identities E0–E6 (λ symbolic): 18 records hold, 18 controls fail | P | docs 03, 04 | `checks/s3s3_exact_lemmaR.py`; `tests/test_exact_rerun.py` |
| 5 | Theorem R: genuine roots at λ > 0 are exactly the γ-roots, multiplicity n₂ − 2n₁ | P | doc 03 | 4; [C] doc 07 §1–2 |
| 6 | T-singular rates carry no genuine excess | P | doc 03 §3 | 4; [C] 41 pairs, doc 07 §2 |
| 7 | Theorem H: rank Y(λ) constant for all λ > 0 | P | doc 04 §2 | 4; [C] doc 07 |
| 8 | Corollary 4.3: H_i for λ > 0 off the γ-roots, without input (K) | P | doc 04 §3 | 5 + 7 |
| 9 | Theorem S: every genuine root at λ > 0 is semisimple | P | doc 04 §4 | 4 |
| 10 | Within the framework of this release (SU(2)³-isotypic sectors, formal expansion, λ > 0) there is no genuine rate-1 mode (it needs a sum of integers to equal 40/3) | P | doc 05 §1 | `tests/test_arithmetic.py` |
| 11 | First genuine mode λ₁ = (−7+√97)/2 ≈ 1.424429 in the S₃-orbit of (2,2,0), g = 1 | P | doc 05 §2 | `tests/test_arithmetic.py`; [C] doc 07 §2 |
| 12 | jλ₁ is not a genuine root in any sector for j ≥ 2 | P | doc 05 §3 | `tests/test_arithmetic.py` (exact, with control j = 1) |
| 13 | Main theorem: the λ₁-seeded formal expansion continues to all orders without logarithms | P (computer-assisted; uses [FlagRelease] Lemmas A, B) | doc 01 §4 | 5–12 |
| 14 | Integer rates k = 1..6, 93 sector entries | C | doc 07 §1 | `tests/test_stored_results.py` |
| 15 | γ-root and T-singular rates, 57 sectors | C | doc 07 §2 | `tests/test_stored_results.py` |
| 16 | Seed levels j = 1..6 in all 56 sectors of the seed set within the size bound (43 computed, 13 with no equivariant forms) | C | doc 07 §3 | `tests/test_stored_results.py`, `tests/test_pencil_rerun.py` |
| 17 | Seed levels in the 12 sectors of the seed set with dim > 400 | O (not computed; covered by row 12) | doc 07 §3 | — |
| 18 | Seeds mixing different rates; integer seeds (e.g. k = 5 in (4,4,0)) | O | doc 05 §4 | — |
| 19 | Convergence of the formal series | **O** (Phase 4 numerics to order 23 and Route B reduction to Lemmas A, NB, K: doc 11) | docs 10, 11 | — |
| 20 | Rates λ ≤ 0 | **O** (not needed) | doc 10 | — |
| 21 | Existence of a complete or conically singular G₂ manifold with this leading term; gluing | **O** (not claimed) | doc 10 | — |
