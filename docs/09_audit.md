# 09 — Audit (by the author; not an external referee report)

*Shawn Dykes (originator, SAM-3). License: CC-BY-4.0.*

## 1. What was re-done for this release
- The exact checks (`checks/s3s3_identity_Y.py`, `checks/s3s3_exact_lemmaR.py`, `checks/s3s3_reptheory.py`, `checks/s3s3_symmetry.py`) are re-run in full by `tests/test_exact_rerun.py` in a scratch copy, and their outputs must equal the stored JSON files.
- Small sectors of the numerical pencil checks are re-run from this package's layout and must reproduce the stored kernels, jumps, excesses and ranks (doc 07 §5).
- The arithmetic of doc 05 (rate 1, irrationality of λ₁, non-resonance for j ≥ 2) is checked exactly in `tests/test_arithmetic.py`, each with a control that must fail.

## 2. Controls and code hygiene
- Every one of the 18 identity records E0–E6 now has a control that must fail. Two records (E3d, a vanishing block; E5d, vanishing 7- and ω-parts) had none in the working version; their controls are the same block applied to ι_uΨ (which is (λ+3)u, not 0) and the non-vanishing 6-part, and the overall flag `all_ok` now requires every control to fail.
- The tests were reviewed for checks that can never fail. The working-version test of the rate-1 arithmetic compared two constants; it is replaced by an exhaustive exact search over sectors with a control (`tests/test_arithmetic.py`).
- The counts of sectors, pairs and records quoted in the README, CHANGELOG and docs 02, 03, 05, 07–10 are computed from results/ by the tests; individual rates and measured values are not tested against the text. `tests/test_prose_counts.py` also rejects the off-by-one variants of each count; a deliberate change of a quoted number makes it fail (`tests/test_prose_counts.py::test_mutation_is_caught`).
- Every path named in the prose exists, every cited bibliography key resolves and every entry is cited, and the CITATION abstract equals the .zenodo.json description (tests in `tests/test_prose_counts.py`).

## 3. Discrepancies found and corrected
- A working status note quoted seed counts that did not match the stored file; all counts are now generated from the result files and tested.
- The working note on the seed run listed 39 recorded sectors; the final stored file records all 56 sectors within the size bound (doc 07 §3).
- The working note stated memory per sector of about 0.2–0.5 GB; in the largest sectors the process used more. No memory figure is claimed here.
- The working notes said the formal expansion relies on the cone-theory input (K); as on CP³, H_i for λ > 0 off the γ-roots follows from Theorems R and H (doc 04 §3), so (K) is not needed.

## 4. Vendored code
Every file under `vendor/` except its README is byte-identical to the file of the same relative path under code/ in the flag release at tag v1.0.0; `tests/test_vendor.py` checks the SHA-256 sums recorded in `vendor/SHA256SUMS`. `checks/s3s3_165.py` (numerical S³×S³ geometry from an earlier SAM-3 exploration) is not part of the flag release; its only change is the import path of the two vendored modules it uses.
