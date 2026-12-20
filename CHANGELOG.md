# Changelog

## 1.3.0 — 19 Dec 2026
Comprehensive Phases 12–18 investigation of Open Problem C (Shawn Dykes, SAM-3). No change to the results of 1.0.0–1.2.0.
- New doc 13 (docs/13_open_problem_c_phases12_to_18.md and typeset PDF): full account of Phases 12–18 with strict [P]/[V]/[OPEN] ledger.
- Closed six convergence-proof routes for c_a ≡ 0: exact all-a residue law & bounded-step majorant obstruction [P], gauge/Hitchin-potential non-removal [P], O(ε⁻²) shrinking-strip obstruction & exact proof of β ∉ ℚα + ℚ [P], zero quadratic D²Θ algebraic cancellation [V], finite-distance singularities on both sides of c_a = 0 (τ₀ = +0.49154 curvature blow-up |Riem|² ~ ρ⁻⁴; τ_* ≈ -1.75 complementary B₁₁→0 collapse, retracting earlier unconverged τ < 0 claims) [V], and local Cartan–Kähler / infinite-codimension Lockhart–McOwen obstruction at r = 0 [P].
- 64-digit quad-double recursion through N = 145 confirms zero Gevrey divergence (|s| < 0.0025) and survival of (79, 66), with first < 10⁻⁴ super-resonance at (4009, 3298) [V].
- Positive geometric finding: turning on c₄, c₆ ≠ 0 via Zero-APS outer data eliminates the τ_* ≈ -1.75 collapse and opens a smooth, 7D Ricci-flat asymptotically conical G₂ end to τ = -100 (r = 25.36, |Riem|² ~ r⁻⁴) [V].
- Phase 12–18 reproducible artifacts and master standalone verification script added under phase12_18/ with SHA256SUMS.txt.
- Open Problem C remains [OPEN]. README, CHANGELOG, CITATION.cff, and .zenodo.json updated.

## 1.2.0 — 18 Dec 2026
Convergence document (Shawn Dykes, SAM-3). No change to the results of 1.0.0 and 1.1.0.
- New doc 12 (docs/12_convergence_comprehensive_proof.md): comprehensive convergence document with the Phases 1–5 numerical evidence (nonlinear recursion to order N = 60) and the Phase 11 truncated-cone existence proof.
- Theorem A: for |t| < t_* (certified radii 1.692848×10⁻²³ sharp, 7.570645×10⁻²⁴ conservative) the truncated cone (0, 1] × (S³×S³) carries a unique K-invariant torsion-free G₂ structure with ω₇ = 0 at r = 1, real-analytic in t.
- Theorem B: exact symbolic all-sectors indicial completeness, in exact rational arithmetic.
- Phase 11 proof package added under phase11/ (report, certification and verification scripts, logs, certified constants, checksums).
- Convergence of the original pure-power-law formal series remains open. The box-covering bounds use IEEE-754 float64 with wide margins, not interval arithmetic or a formal proof assistant. README, CHANGELOG, CITATION.cff and .zenodo.json updated.

## 1.1.0 — 15 Dec 2026
Convergence follow-up (Shawn Dykes, SAM-3). No change to the results of 1.0.0.
- New doc 11 (with a typeset PDF copy): Phase 4 numerical study of the K-invariant nonlinear recursion of the λ₁-seeded expansion, computed to order N = 23. The worst-case small-divisor amplification does not appear in the actual coefficients; the formal series is not shown to converge or to diverge.
- Route B (weighted Mellin resolvent and fixed point) is reduced to three open lemmas: A (uniform large-Casimir resolvent bound), NB (nonlinear admissibility with a cutoff) and K (explicit product constant). Convergence remains open.
- The Phase 4 numbers are quoted from the computation logs; the Phase 4 scripts are not included and are not re-run by the tests. README, docs 08, 10, PROVENANCE, CITATION.cff and .zenodo.json updated.

## 1.0.0 — 11 Dec 2026
First release (Shawn Dykes, SAM-3).
- Theorems R, H, S on C(S³×S³) for every SU(2)³ sector and every λ > 0 (docs 03, 04); H_i off the γ-roots without input (K) (doc 04 §3).
- Within the framework of this release (SU(2)³-isotypic sectors, formal expansion, λ > 0) there is no genuine rate-1 mode; first genuine mode λ₁ = (−7+√97)/2 in the S₃-orbit of (2,2,0); non-resonance of every level j ≥ 2; formal expansion of the λ₁-mode to all orders without logarithms (docs 01, 05).
- Numerical pencil checks at integer rates, at each sector's γ-root and T-singular rate, and at the seed levels jλ₁ (doc 07); the seed-level run covers all 56 sectors within the size bound (43 computed, 13 with no equivariant forms, 258 sector–rate pairs); the 12 sectors with dim > 400 are listed as not computed.
- Controls added to the two identity records that had none (E3d, E5d); `all_ok` now requires every control to fail. A test of the rate-1 arithmetic that compared two constants was replaced by an exact search with a control (doc 09 §2).
- The counts of sectors, pairs and records quoted in the README, CHANGELOG and docs 02, 03, 05, 07–10 are computed from results/ by the tests; individual rates and measured values are not tested against the text. A mutation check confirms the tests catch a changed count; paths, bibliography keys and metadata are tested (doc 09 §2).
