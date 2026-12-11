# SAM-3 S3S3-04 — Step 4: H at every rate, semisimplicity, and the numerical checks on C(S³×S³)

*Historical working note (11 Dec 2026), kept as the record. The checked statements and every final count are in `docs/`; where this note and a doc differ, the doc is the checked version. References: CP3-nn are notes of the CP³ release [CP3Release]; doc 06 and doc 08 are docs of the flag-cone release [FlagRelease]; docs 165 and 166 are earlier exploratory SAM-3 notes that are not part of this package.*

Originator: **Shawn Dykes** (SAM-3). Date: Friday, Dec 11, 2026. No complete G₂ metric or gluing is claimed.

## 1. H_ii at every λ > 0 [P]
The CP3-09 proof transfers verbatim. Families (a) and (b) have constant rank for λ ≠ −3, −4 (closed forms are ((λ+k)σ, dσ)). For family (c), E6a–c hold on S³×S³ (`results/s3s3_exact_lemmaR.json`).
- D4(λ)ᵀ(v∧ψ) = 0 forces (S + 2λ + 12)θ = 0. For λ > 0 this needs θ ∈ E₋ with c = 4(λ+4)(λ+6).
- Then P₀dJθ = 0 with Jθ ∈ E₊, but L = ½c − 2 + √(c+4) > 0 on E₊. So θ = 0, then f = 0.
- Hence rank Y(λ) is constant for λ > 0 in every SU(2)³ sector, and H_ii holds at every k (and at every real λ > 0, including the non-integer level rates jλ₁).
- [superseded: docs/04 §3] Gauge-fixing invertibility is not used. H_i at generic λ is doc 08's result for any 6-dimensional NK link, with the literature input (K).

## 2. Semisimplicity [P]
The CP3-10 proof transfers verbatim. At every genuine root λ₀ > 0 (a γ-root with g > 0), the root is not T-singular, the slice pencil is block-triangular, and the scalar factor (λ+3)(λ+4) − c has a simple zero. So every root function has order 1 modulo the gauge, and **m = 1 at every resonance** (one log power at most), for integer and non-integer roots alike.

## 3. Numerical checks [C] (`checks/s3s3_pencil_check.py`)
All runs: exact n_k = numerical Hom dims in every sector built (`homs_match`). Excess = kernel jump = exact prediction everywhere. H_ii true, no grey zone.
1. **Integer rates k = 1..6** (`results/s3s3_pencil_int.json`, log `results/log_s3s3_pencil_int.txt`): 93 sectors (a+b+c even, ≤ 12, sorted, plus all orderings for a+b+c ≤ 6); 78 carry forms. `all_as_predicted: true`. The only nonzero excess is (4,4,0) at k = 5: excess 1, jump 1 (= g). The adjoint sectors (c = 12) show no jump at k = 1.
2. **Each sector's own γ-root and T-singular rate** (`results/s3s3_pencil_gamma.json`, log `results/log_s3s3_pencil_gamma.txt`): 57 sectors, `all_as_predicted: true`.
   - At the γ-root: 41 sector–rate pairs. In the 34 with g > 0, excess = jump = g, including g = 2 in (4,2,2), (4,3,3), (5,3,2), (5,4,3), (6,3,3), (6,4,2) and g = 3 in (4,4,4) at 6.904326. In the 7 with g = 0, excess 0.
   - At the T-singular rate c = 4(λ+1)(λ+3): 41 pairs (e.g. (2,1,1) at 0.5, (2,2,0) at 0.645751, (3,1,0) at 0.783882), all with excess 0 and H_ii true. This is a direct numerical test of Case 2 of Lemma R. On CP³ the first such reached case was only at k = 17; here these rates are non-integers in small sectors, so they can be tested directly.
3. **Seed levels jλ₁, j = 1..6** (rates 1.424429, 2.848858, 4.273287, 5.697716, 7.122145, 8.546573) in the sectors reached from the (2,2,0) S₃-orbit (labels even, each ≤ 2j, sum ≤ 24) with dim ≤ 400 (`results/s3s3_pencil_seed.json`, log `results/log_s3s3_pencil_seed.txt`).
   - Written while the run was in progress; the recorded sectors and final counts are in docs/07 §3.
   - The only nonzero excess is (2,2,0) at j = 1 (the seed mode itself): excess 1, jump 1. No level j = 2..6 is resonant in any recorded sector, as §3 of S3S3-03 proves.
   - Skipped for size (dim > 400, a size bound chosen for this release): (8,6,6), (8,8,4), (8,8,6), (10,6,6), (10,8,4), (12,6,4), (8,8,8), (10,8,6), (10,10,4), (12,6,6), (12,8,4), (12,10,2).
