# Release checklist: parity with the CP³ release

| item | CP³ release | this package | done |
|---|---|---|---|
| README: title, author, licence line, abstract, scope | yes | yes | ✔ |
| README: proven / computed / open lists, contents, how to run | yes | yes | ✔ |
| Docs in reading order + PROVENANCE map | docs 01–10 + PROVENANCE | docs 01–10 + PROVENANCE | ✔ |
| Theorem statements with written proofs | docs 03–06, 01 §4 | docs 03 (R), 04 (H, S), 05 (rate 1, λ₁, non-resonance), 01 §4 (main) | ✔ |
| [P]/[C]/[O] labels, each row with its test | doc 08 | doc 08 | ✔ |
| Limitations and open problems | doc 10 | doc 10 + README Open list | ✔ |
| Working notes | CP3_00–CP3_12 | S3S3_01–S3S3_04 (historical headers) | ✔ |
| Check code + JSON results + logs | yes | yes | ✔ |
| Controls that must fail | 16 of 18 identity records | 18 of 18 identity records, 2 for (I0)–(I3), arithmetic controls | ✔ |
| Prose counts tested against the data, with mutation check | yes | yes (`tests/test_prose_counts.py`) | ✔ |
| Paths, bibliography keys, CITATION = .zenodo.json tested | yes | yes | ✔ |
| Vendored code byte-identical to the flag release | yes | yes (SHA-256 test) | ✔ |
| Pinned environment | requirements.txt | requirements.txt | ✔ |
| Licence, CITATION.cff, .zenodo.json, CHANGELOG | yes | yes | ✔ |
| Clean-checkout test run | 89 passed | 31 passed, 0 skipped, 0 failed (fresh clone, fresh venv) | ✔ |
| Content rules: standard language, no complete metric claimed, convergence open | yes | yes (README Scope, doc 01 §4, docs 10, 11) | ✔ |
