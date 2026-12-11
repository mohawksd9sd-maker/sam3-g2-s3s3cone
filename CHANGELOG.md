# Changelog

## 1.0.0 — 11 Dec 2026
First release (Shawn Dykes, SAM-3).
- Theorems R, H, S on C(S³×S³) for every SU(2)³ sector and every λ > 0 (docs 03, 04); H_i off the γ-roots without input (K) (doc 04 §3).
- Within the framework of this release (SU(2)³-isotypic sectors, formal expansion, λ > 0) there is no genuine rate-1 mode; first genuine mode λ₁ = (−7+√97)/2 in the S₃-orbit of (2,2,0); non-resonance of every level j ≥ 2; formal expansion of the λ₁-mode to all orders without logarithms (docs 01, 05).
- Numerical pencil checks at integer rates, at each sector's γ-root and T-singular rate, and at the seed levels jλ₁ (doc 07); the seed-level run covers all 56 sectors within the size bound (43 computed, 13 with no equivariant forms, 258 sector–rate pairs); the 12 sectors with dim > 400 are listed as not computed.
- Controls added to the two identity records that had none (E3d, E5d); `all_ok` now requires every control to fail. A test of the rate-1 arithmetic that compared two constants was replaced by an exact search with a control (doc 09 §2).
- The counts of sectors, pairs and records quoted in the README, CHANGELOG and docs 02, 03, 05, 07–10 are computed from results/ by the tests; individual rates and measured values are not tested against the text. A mutation check confirms the tests catch a changed count; paths, bibliography keys and metadata are tested (doc 09 §2).
