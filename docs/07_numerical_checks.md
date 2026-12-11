# 07 — Numerical checks [C]

*Shawn Dykes (originator, SAM-3). License: CC-BY-4.0.* Code: `checks/s3s3_pencil_check.py` (numerical S³×S³ geometry `checks/s3s3_165.py`; pencil and identity-row machinery from `vendor/`). Counts: `checks/s3s3_counts.py`, checked against this text by `tests/test_prose_counts.py`.

For each sector the check builds the H-equivariant link operators, the pencil M(λ) and the identity rows Y(λ), and records the kernel dimension, the kernel jump over the generic value (at λ = 3.1416), the genuine excess dim(left null M) − rank Y, whether rank Y keeps its generic value (`H_ii`), and whether any singular value fell in the undecided band (`grey`). It compares with the exact prediction: excess = jump = g at a γ-root, 0 otherwise (none is made in the exceptional sectors). It also compares the numerical Hom dimensions with the exact n_k (`homs_match`). The sector sets are defined exactly in doc 06. Rounding rule: measured values are given with "≈"; quoted upper bounds are the stored maximum rounded up to two significant digits.

## 1. Integer rates k = 1..6
`results/s3s3_pencil_int.json`: 93 sector entries, of which 78 carry forms and 15 have no equivariant forms; 468 sector–rate pairs computed. `all_as_predicted` is true, `homs_match` is true in every computed sector, H_ii holds and no pair is grey. The only non-zero excess is (4,4,0) at k = 5: excess 1, jump 1 (= g). The adjoint sector (2,0,0) has no jump at k = 1. The largest computed sector is (4,4,4) (dim 125).

## 2. Each sector's own γ-root and T-singular rate
`results/s3s3_pencil_gamma.json`: 57 sectors, of which 44 carry forms and 13 have no equivariant forms; 82 sector–rate pairs computed, `all_as_predicted` true.
- At the γ-root: 41 pairs. In the 34 with g > 0, excess = jump = g (27 with g = 1, 6 with g = 2, 1 with g = 3: (4,4,4) at ≈ 6.904326). In the 7 with g = 0, excess 0. Of these 41 γ-roots, two are integers: k = 5 in (4,4,0) and k = 9 in (8,4,0); the other 39 are non-integer.
- At the T-singular rate c = 4(λ+1)(λ+3): 41 pairs, all with excess 0 and jump 0, H_ii true (a direct check of Case 2 of Theorem R).
- The lowest pair is (2,2,0) at λ₁ ≈ 1.424429: excess 1, jump 1.

## 3. Seed levels jλ₁, j = 1..6
`results/s3s3_pencil_seed.json` (log `results/log_s3s3_pencil_seed.txt`). Rates jλ₁ ≈ 1.424429, 2.848858, 4.273287, 5.697716, 7.122145, 8.546573. The seed set (doc 06) has 68 sorted sectors; 12 have dim > 400 and are not computed (a size bound chosen for this release); 56 are within the bound.
- **Computed: all 56 sectors within the bound** (43 carry forms and were computed, 13 have no equivariant forms), 258 sector–rate pairs, `all_as_predicted` true, `homs_match` true, H_ii true, no grey pair. The largest computed sector is (10,6,4) (dim 385).
- The only non-zero excess is (2,2,0) at j = 1 (the seed itself): excess 1, jump 1. No level j = 2..6 shows an excess in any computed sector, as doc 05 §3 proves for every sector.
- **Not computed in this release [O]:** the 12 sectors with dim > 400, (8,6,6), (8,8,4), (8,8,6), (10,6,6), (10,8,4), (12,6,4), (8,8,8), (10,8,6), (10,10,4), (12,6,6), (12,8,4), (12,10,2). These are covered by the proof (doc 05 §3), not by numerics.
- The per-sector times in the log are wall-clock times on a shared machine; the run was paused once, during (10,8,2), so that sector's recorded time includes the pause.

## 4. Accuracy
Over all computed sectors in the three files, the relative residual of the fit of the identity rows (`N2_residual`) is ≤ 6.0e-13. The two step differences recorded with the vendored finite-difference derivative of the G₂ structure (`C1_theta_step_differences`, the same in the three files) are ≈ 1.5e-6 and ≈ 2.7e-6.

## 5. Re-runs in the test suite
`tests/test_pencil_rerun.py` re-runs (2,2,0), (2,2,2), (4,2,0), (4,4,0) in the seed mode and (4,4,0) in the integer mode from this package, and requires the same kernels, jumps, excesses and ranks as the stored files.
