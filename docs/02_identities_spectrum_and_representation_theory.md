# 02 — Identity (Y), the link spectrum and the representation theory of S³×S³

*Shawn Dykes (originator, SAM-3). License: CC-BY-4.0.* Code: `checks/s3s3_identity_Y.py`, `checks/s3s3_reptheory.py`, `checks/s3s3_symmetry.py`.

## 1. Exact engine
`checks/s3s3_identity_Y.py` is a port of the CP³ engine of [CP3Release] in which only the Lie data change (doc 01 §1). It asserts exactly: orthonormality, reductivity, h a subalgebra fixed by σ, J² = −1, J orthogonal and H-invariant, |Ψ|² = 4, Ψ of type (3,0)+(0,3), α(ι_XΨ) = 2X and α = 0 on (1,1)-forms. `checks/s3s3_engine.py` extends it to all degrees and to the cone, and asserts exactly that φ_C is a positive G₂ form (|ι_aφ|² = 3, (ι_aφ)²∧φ = 6·vol_φ), dω = 3Ψ, dΨ = 0 and ∗∗ = 1. Operators are normal-ordered on all H-equivariant sections, so an identity that holds there holds in every SU(2)³ sector.

## 2. Identities (I0)–(I3) [P]
`results/s3s3_identity_Y.json`: (I0) d∘d = 0; (I1) Δ = Cas − S with S = Jα∘d; (I2) S − JSJ = −4; (I3) (S+2)² = Cas + 4 − dd* − J dd* J⁻¹ (identity (Y)). All 4 hold; both controls (a wrong constant; dropping J dd* J⁻¹) fail. As on CP³, (I1)–(I3) give on each sector the spectrum of S: S = 0 on df, −4 on J df, and −2 ± √(c+4) on E± (the remaining coclosed 1-forms), with S diagonalisable. Here 1-forms = df ⊕ J df ⊕ E₊ ⊕ E₋, where E = E₊ ⊕ E₋ is the orthogonal complement of df ⊕ J df and E± are the eigenspaces of S in E; J df ⊕ E₊ ⊕ E₋ are the coclosed 1-forms, and J : E₊ → E₋ is an isomorphism (from SJ = −J(S+4)), as in [CP3Release, doc 02 §2].

## 3. Representation theory [P]
`results/s3s3_reptheory.json`:
- c(a, b, c₃) = (3/2)[a(a+2) + b(b+2) + c₃(c₃+2)], checked exactly against −Σρ(X)² in (1,0,0), (2,0,0), (1,1,0), (1,1,2), (2,2,0), (3,1,0).
- The Cartan element of h has doubled weights −2, −2, 0, 0, 2, 2 on m, so m = 2 × adjoint; dim Λᵏm = 1, 6, 15, 20, 15, 6, 1.
- Sectors with a + b + c₃ odd carry no forms. c = 6 never occurs; c = 12 exactly in the adjoint orbit (2,0,0), (0,2,0), (0,0,2).
- In the 204 sorted sectors a ≥ b ≥ c₃ with a + b + c₃ ≤ 16, g = n₂ − 2n₁ is not defined in (0,0,0) and (2,0,0), nor in the 127 sectors with n₀ = n₁ = n₂ = 0 (all 93 sectors with a + b + c₃ odd and 34 with a + b + c₃ even); on every other sector it takes the values 0, 1, 2, 3. It is defined in 75 sectors and is positive in 65 of them.

## 4. Symmetry [P]
`results/s3s3_symmetry.json`: every permutation of the factors fixes h and acts orthogonally on m; the cyclic shifts preserve (J, ω, Ψ); the three transpositions send (J, ω, Ψ) to (−J, −ω, −Ψ), with determinant −1 on m. So they send φ_C to −φ_C, an orientation-reversing isometry that preserves the torsion-free equations, and the linearised problem has symmetry SU(2)³ ⋊ S₃: sectors related by a permutation behave identically. The numerical checks use sorted labels, plus all orderings for a + b + c₃ ≤ 6 as a test (doc 06).
