# 04 — Theorem H (identity-row rank) and Theorem S (semisimplicity) on S³×S³

*Shawn Dykes (originator, SAM-3). License: CC-BY-4.0.* Exact identities E6a–c: `results/s3s3_exact_lemmaR.json`. Numbering follows the CP³ release [CP3Release, doc 04], which has no 4.2; so there is no 4.2 here.

## 1. The rows
Y(λ) consists of (a) a basis of the left null space of D₃(λ), (b) a basis of the left null space of D₄(λ), and (c) the G₂ rows indexed by W-equivariant cone 1-forms v = f e⁰ + θ (n₀ + n₁ of them), whose bottom block is pairing with v∧ψ_C (Lemma B).

## 2. Theorem H [P]
**Theorem 4.1.** For every SU(2)³ sector and every real λ > 0, rank Y(λ) = rank(a) + rank(b) + (n₀ + n₁), independent of λ. In particular H_ii holds at every λ > 0, including every level rate jλ₁.

*Proof.* As in [CP3Release, doc 04, Theorem 4.1]. By E6a–c the Λ⁴ components of D₄(λ)ᵀ(v∧ψ) are −(λ+4)f − ⅓d*θ, −½(S + 2λ + 12)θ and P₀dJθ. For λ > 0, S + 2λ + 12 has a kernel only on E₋ with c = 4(λ+4)(λ+6); then Jθ ∈ E₊ and P₀dJθ = 0 gives L(Jθ) = 0, impossible since L > 0 on E₊ (doc 03 §2). So θ = 0, f = 0. ∎

## 3. H_i without the cone-theory input (K)
[FlagRelease, doc 08] proves H_i at generic λ from input (K) ("at generic λ, ker M(λ) is exactly the pure gauge"), attributed there to Karigiannis–Lotay [KarigiannisLotay2020, §4]; [CP3Release, doc 09 §4] records that (K) is not found verbatim there. On S³×S³, as on CP³, it is not needed for λ > 0:

**Corollary 4.3 [P].** For every sector and every λ > 0 that is not a γ-root, the rows (a) ∪ (b) ∪ (c) span the left null space of M(λ).

*Proof.* Write d_k = dim Hom_H(W, Λᵏm) = n_k. For λ > 0 the cone complex is exact at 3- and 4-forms, so rank D₃ + rank D₄ = d₃ + d₄ and hence rank(a) + rank(b) = d₅ + d₄. By Theorem R, dim ker M(λ) = n₀ + n₁, so dim ker M(λ)ᵀ = (d₅ + 2d₄ + d₃) − (d₃ + d₂) + (n₀ + n₁) = d₅ + d₄ + n₀ + n₁ (d₄ = d₂ by Hodge duality on the link), which is rank Y(λ) by Theorem 4.1. ∎

## 4. Theorem S [P]
**Theorem 4.4.** At every genuine root λ₀ > 0 (a γ-root in a sector with g > 0), every Jordan block of the regular part of M(λ) has size 1; so m(λ₀) = 1, and m(λ) = 0 at every other λ > 0.

*Proof.* As in [CP3Release, doc 05, Theorem 5.1]: D₃ has constant rank, λ₀ is not T-singular (doc 03 §3), the slice pencil is block-triangular with the scalar factor (λ+3)(λ+4) − c, which has a simple zero (derivative 2λ₀ + 7 ≠ 0), so every root function of order ≥ 2 has pure-gauge value, and the gauge family fills the right singular Kronecker blocks. ∎

The main theorem (doc 01 §4) needs only m = 0 at the level rates jλ₁, j ≥ 2; Theorem S matters for integer or mixed seeds (doc 05 §4).

## 5. Checks [C]
In every sector–rate pair computed (doc 07), rank Y(λ) equals its value at the generic rate 3.1416 (`H_ii` true) and no singular value fell in the undecided band (`grey` false).
