# 06 — Sector conventions used in the checks

*Shawn Dykes (originator, SAM-3). License: CC-BY-4.0.*

- Labels (a, b, c₃) are doubled spins of the three SU(2) factors; "sorted" means a ≥ b ≥ c₃. By the S₃ symmetry (doc 02 §4) a sorted label stands for its whole orbit.
- **Integer-rate set** (`results/s3s3_pencil_int.json`): all sorted labels with a + b + c₃ even and a + b + c₃ ≤ 12, plus every other ordering of the labels with a + b + c₃ ≤ 6; rates k = 1, …, 6.
- **γ-root set** (`results/s3s3_pencil_gamma.json`): all sorted labels with a + b + c₃ even and a + b + c₃ ≤ 12; at each the sector's own positive γ-root (λ+3)(λ+4) = c and T-singular rate c = 4(λ+1)(λ+3), when positive. γ-roots in this set are irrational except k = 5 in (4,4,0) and k = 9 in (8,4,0).
- **Seed set** (`results/s3s3_pencil_seed.json`): all sorted labels with a, b, c₃ even, each ≤ 12 and a + b + c₃ ≤ 24 (the sectors reached by the S₃-orbit seed by level 6), computed when dim = (a+1)(b+1)(c₃+1) ≤ 400; rates jλ₁, j = 1..6.
- A sector "carries forms" when some n_k (k = 0..5) is non-zero; the others are recorded as "no equivariant forms" and need no computation.
