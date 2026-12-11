# SAM-3 S3S3-01 — Step 1: exact engine, identities (I0)–(I3)/(Y), the cone identities, representation theory and symmetry on nearly Kähler S³×S³

*Historical working note (11 Dec 2026), kept as the record. The checked statements and every final count are in `docs/`; where this note and a doc differ, the doc is the checked version. References: CP3-nn are notes of the CP³ release [CP3Release]; doc 06 and doc 08 are docs of the flag-cone release [FlagRelease]; docs 165 and 166 are earlier exploratory SAM-3 notes that are not part of this package.*

Originator: **Shawn Dykes** (SAM-3). Date: Friday, Dec 11, 2026. No complete G₂ metric or gluing is claimed. Numbers are copied from the listed result files.

## 0. Earlier work (reused)
The earlier SAM-3 exploration of S³×S³ (docs 165 and 166, not included) supplied the numerical S³×S³ geometry (now `checks/s3s3_165.py`: same m, h bases, metric scale 1/3, J from the Z₃ shift), which `checks/s3s3_pencil_check.py` drives together with the vendored pencil machinery (`vendor/README.md`).
- Corrected reading: doc 165's table lists **closed-and-coclosed candidates**, not genuine modes. Doc 166 found that the rate-1 triplet in (2,0,0), (0,2,0), (0,0,2) is **not** a first-order mode, with no pencil kernel jump at integer rates 1–6 in even sectors with a+b+c ≤ 8 except (4,4,0) at rate 5. S3S3-02/03 explain both facts exactly.

## 1. Engine (`checks/s3s3_identity_Y.py`, `checks/s3s3_engine.py`)
A port of the CP³ engine (CP3-03, CP3-07) in which only the Lie data change:
- g = su(2)³ as exact 6×6 block matrices; h = diagonal su(2); m = {(X,Y,Z) : X+Y+Z = 0}, orthonormal for g = κ·(−Re tr) with κ = 1/3.
- NK structure J = −(2σ + 1)/√3, with σ the cyclic shift of the factors. σ is an outer automorphism fixing h. The sign −1 makes φ = e0∧ω + Ψ positive with vol_φ = −e0∧…∧e6, the CP³ convention; doc 166 also uses −1. (I0)–(I3) were also re-run with +1 and hold there too.
- Asserted exactly: orthonormality, reductivity, closure of brackets, h a subalgebra, σ fixes h, J² = −1, J orthogonal and H-invariant, |Ψ|² = 4 with Ψ = dω/3, Ψ of type (3,0)+(0,3), α(X⌟Ψ) = 2X, α|₍₁,₁₎ = 0.
- G₂ checks: |ι_aφ|² = 3, (ι_aφ)²∧φ = 6·vol_φ, ψ_C closed, dω = 3Ψ, dΨ = 0, ∗∗ = 1.
- Normal ordering is the same as on CP³ (sorted m-words, ∂_h f = −ρ(h)f). An identity holds on all sections, hence in every SU(2)³ sector, iff its normal form is empty.

## 2. Identities [P]
`results/s3s3_identity_Y.json`: (I0) d∘d = 0, (I1) Δ = Cas − S (S = Jα∘d), (I2) S − JSJ = −4, (I3) **(S+2)² = Cas + 4 − dd* − J dd* J⁻¹ (identity (Y))**: all **true**. Both controls fail, as they should: a wrong constant, and dropping J dd* J⁻¹.
`results/s3s3_exact_lemmaR.json` (log `results/log_s3s3_exact_lemmaR.txt`): all 18 cone identities E0–E6 of CP3-07/09/10 hold **verbatim** on S³×S³, with λ symbolic: `ALL IDENTITIES HOLD, ALL CONTROLS (where defined) FAIL: True`. This covers gauge ⊂ ker M, the slice equations, the gauge slice map T, L = d*P₀d, N on Λ²₆, and the family-(c) operator.
So (Y) and the whole operator algebra behind Lemma R are the same on the flag, on CP³ and on S³×S³.

## 3. Representation theory (`checks/s3s3_reptheory.py` → `results/s3s3_reptheory.json`)
- Irreps W = (a,b,c) (doubled spins). **Casimir c(a,b,c) = (3/2)[a(a+2) + b(b+2) + c(c+2)]**, checked exactly against −Σρ(X)² over the orthonormal basis of g in (1,0,0), (2,0,0), (1,1,0), (1,1,2), (2,2,0), (3,1,0) (all true). Examples: (1,1,0) c = 9 (the lowest function eigenvalue, as in doc 165), (2,0,0) c = 12, (2,2,0) c = 24.
- Isotropy: the Cartan element of h has weights (doubled) −2, −2, 0, 0, 2, 2 on m, so **m = 2 × adjoint**. Λᵏm in doubled spins:
  - Λ¹: {2: 2}
  - Λ²: {4: 1, 2: 3, 0: 1}
  - Λ³: {4: 2, 2: 2, 0: 4}
  - Λ⁴ ≅ Λ², Λ⁵ ≅ Λ¹, Λ⁶ trivial
  - dimensions [1, 6, 15, 20, 15, 6, 1]
- Branching to the diagonal by Clebsch–Gordan; n_k = dim Hom_H(W, Λᵏm ⊗ ℂ). Sectors with a+b+c odd carry no forms (`odd_total_has_no_forms: true`).
- The exact n_k agree with the numerical Hom dimensions in **every** sector built in S3S3-04 (`homs_match` true throughout).

## 4. Symmetry (`checks/s3s3_symmetry.py` → `results/s3s3_symmetry.json`) [P]
Every permutation of the three factors fixes h and acts orthogonally on m.
- The cyclic shifts preserve (J, ω, Ψ).
- The three transpositions send J ↦ −J, ω ↦ −ω, Ψ ↦ −Ψ, with det −1 on m (`claim holds: True`). So they send φ ↦ −φ, an orientation-reversing isometry of the cone.
- The torsion-free equations are invariant under φ ↦ −φ, so the linearised problem has symmetry SU(2)³ ⋊ S₃. All orderings of (a,b,c) behave identically, which explains doc 165's "all orderings give the same rates". The checks therefore use sorted labels a ≥ b ≥ c, plus all orderings for a+b+c ≤ 6 as a test.
