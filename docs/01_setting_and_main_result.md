# 01 — Setting, conventions and the main result

*Shawn Dykes (originator, SAM-3). License: CC-BY-4.0.*

## 1. The cone
Let L = S³×S³ = SU(2)³/ΔSU(2) with its homogeneous nearly Kähler structure (ω, Ψ = dω/3, J) [Butruille2005]; its cone is the asymptotic cone of the Bryant–Salamon metric on the spinor bundle of S³ [BryantSalamon1989]. Lie data: g = su(2)³, h = diagonal su(2), m = {(X, Y, Z) : X + Y + Z = 0}, orthonormal for κ·(−Re tr) with κ = 1/3 (the scale with |Ψ|² = 4). J = −(2σ + 1)/√3, where σ is the cyclic shift of the three factors (an outer automorphism fixing h); the sign −1 makes φ_C positive with the orientation convention of [CP3Release]. The G₂ cone is C = (ℝ₊ × L, dr² + r²g) with

  φ_C = e⁰∧ω + Ψ,  e⁰ = dr,  ψ_C = ∗φ_C,

and the cone differential at weight λ is d_λ(a, b) = (−da + (λ + k)b, db) [KarigiannisLotay2020, eq. (40)]. The linearised torsion-free equations dη = 0, d(Θ′η) = 0 with Θ′ = ∗((4/3)π₁ + π₇ − π₂₇) give, in each SU(2)³-isotypic sector W, the pencil M(λ) = [D₃(λ); D₄(λ)Θ′].

**Sectors.** SU(2)³ irreps W = (a, b, c₃) in doubled spins. Casimir (doc 02 §3)

  c = (3/2)[a(a+2) + b(b+2) + c₃(c₃+2)],

n_m = dim Hom_H(W, Λᵐm ⊗ ℂ) (H = ΔSU(2)), computed exactly by Clebsch–Gordan branching. Sectors with a + b + c₃ odd carry no forms.

## 2. The mode
The lowest genuine positive indicial root is λ₁ = (−7 + √97)/2 ≈ 1.424429, a root of (λ+3)(λ+4) = 24 = c(2,2,0), with multiplicity 1 in each of (2,2,0), (2,0,2), (0,2,2) (doc 05 §2). Within the framework of this release (SU(2)³-isotypic sectors, formal expansion, λ > 0) there is no genuine rate-1 mode, i.e. no genuine root at λ = 1 (doc 05 §1), so the rate-1 seed of [CP3Release] has no counterpart here. Since 97 is not a square, λ₁ is irrational, as is the rate of the flag-cone tip mode [FlagRelease], whose γ-equation (λ+3)(λ+4) = 32 has the same form.

## 3. Framework (from the published flag-cone release)
We use the all-orders framework of [FlagRelease, doc 06], proven there for a cone over any 6-dimensional nearly Kähler link: Lemma A (Kronecker log lemma [Gantmacher1959, Ch. XII]: P(δ)u = f is solvable in r^μ·(polynomials in log r) iff every polynomial left-null vector annihilates f, with log degree ≤ d + m(μ)); Lemma B (identity rows (a) left-null rows of D₃, (b) left-null rows of D₄, (c) the G₂ rows from Bryant's identity [Bryant2005]); Hypothesis H at rate μ: (H_i) at generic λ the rows span the left null space of M(λ), (H_ii) their rank does not drop at λ = μ; and the framework theorem: if H holds at the rate of each order in every sector reached, every order is solvable.

## 4. Main result
**Theorem (SAM-3, Shawn Dykes).** Let η₁ be any genuine λ₁-mode (any vector in the λ₁-eigenspace of the (2,2,0) S₃-orbit, for example a single sector or the Z₃- or S₃-symmetric sum). The formal expansion φ = φ_C + tη₁ + Σ_{j≥2} t^j η_j, with η_j of rate jλ₁, can be continued to **every order j ≥ 2**, and no order needs a logarithmic term.

*Proof.* At order j the source has rate jλ₁. For j ≥ 2, jλ₁ is not a γ-root in any sector (doc 05 §3, exact arithmetic), so by Theorem R (doc 03) M(jλ₁) has no genuine excess and m(jλ₁) = 0. H_ii at jλ₁ holds by Theorem H (doc 04 §2) and H_i by Corollary 4.3 (doc 04 §3). The framework theorem then solves order j with log degree D_j ≤ d_S(j) + 0, where d_S(j) = log degree of the level-j source, [FlagRelease, doc 06 §4]; inductively D_j = 0 for all j. ∎

**Status: [P]**, as a computer-assisted proof. Its inputs are exact symbolic operator identities verified by computer algebra with λ a free symbol (docs 02–04), exact integer arithmetic (doc 05), Lemmas A and B with their citations, and standard representation theory. It is a statement about the **formal** expansion at the tip. **Convergence of the series is open. Rates λ ≤ 0 are not treated (not needed). No complete G₂ metric and no gluing are constructed or claimed.**
