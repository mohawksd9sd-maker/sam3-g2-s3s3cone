# Provenance: docs ↔ working notes, code and results

| doc | working notes (`notes/`) | code | results |
|---|---|---|---|
| 01 setting, main result | S3S3_01, S3S3_03 | — | — |
| 02 identities, spectrum, representation theory | S3S3_01, S3S3_02 | `checks/s3s3_identity_Y.py`, `checks/s3s3_reptheory.py`, `checks/s3s3_symmetry.py` | `results/s3s3_identity_Y.json`, `results/s3s3_reptheory.json`, `results/s3s3_symmetry.json` |
| 03 Theorem R | S3S3_02 | `checks/s3s3_engine.py`, `checks/s3s3_exact_lemmaR.py` | `results/s3s3_exact_lemmaR.json` |
| 04 Theorems H, S | S3S3_04 | as 03 | as 03 |
| 05 rate 1, first mode, non-resonance, reach | S3S3_03 | `checks/s3s3_reptheory.py`; `tests/test_arithmetic.py` | `results/s3s3_reptheory.json` |
| 06 sector conventions | S3S3_04 | `checks/s3s3_pencil_check.py` | — |
| 07 numerical checks | S3S3_04 | `checks/s3s3_pencil_check.py`, `checks/s3s3_165.py`, `checks/s3s3_counts.py` | `results/s3s3_pencil_int.json`, `results/s3s3_pencil_gamma.json`, `results/s3s3_pencil_seed.json`, logs |
| 08 status | all | — | — |
| 09 audit | — | `tests/` | — |
| 10 limitations | — | — | — |
| 11 Phase 4: nonlinear recursion, Route B (1.1.0) | — (working record of 12 Dec 2026) | not included (numbers quoted from logs) | — |
| 12 Comprehensive convergence & Phase 11 proof (1.2.0) | — | `phase11/` | `phase11/` |
| 13 Open Problem C: Phases 12–18 (1.3.0) | — | `phase12_18/verify_phase18_standalone.py`, `phase12_18/scripts/` | `phase12_18/verify_phase18_standalone.log`, `phase12_18/SHA256SUMS.txt` |
| 14 Open Problem C resolved at κ = 1: Phases 19–26 (1.4.0) | — | `phase19_26/verify_phase26_standalone.py`, `phase19_26/scripts/` | `phase19_26/verify_phase26_standalone.log`, `phase19_26/SHA256SUMS.txt` |

The notes are the working record (dated 11 Dec 2026) and keep their own numbering; `docs/` rewrites them. Where a note and a doc differ, the doc is the checked version.
